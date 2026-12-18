"""SeqCode Registry (https://registry.seqco.de, API https://api.seqco.de/v1/, CC BY 4.0) -> records.
No account needed. Records have the same fields as the LPSN records, so that lpsn_core.fetch / select /
export work for both; the columns and status categories are in the profile SEQCODE."""
import json
import os
import re
import urllib.parse

from .common import db_dir, Fetcher, bare_name, strip_quotes, clean, log, write_json, read_json
from . import lpsn_core as core

API = "https://api.seqco.de/v1/"
REGISTRY = "https://registry.seqco.de/"


def sc_key(i):
    return "sc:%s" % i


def _flags(html_text):
    f = {}
    for k in ("validated", "correct", "candidatus"):
        m = re.search(r"data-%s=(\d)" % k, html_text or "")
        f[k] = (m.group(1) == "1") if m else None
    return f


GENOME_FIELDS = ["assembly_length", "gc_content", "contigs", "n50", "largest_contig", "number_of_16s",
                 "most_complete_16s", "number_of_23s", "most_complete_23s", "number_of_trnas",
                 "coding_density", "seq_depth", "ambiguous_fraction", "codon_table"]


class SeqCodeBackend:
    name = "seqcode"

    def __init__(self, cache_dir, delay=0.5, refresh=False, offline=False, genomes=True):
        self.f = Fetcher(os.path.join(cache_dir, "seqcode"), delay=delay, refresh=refresh, offline=offline)
        self.genomes = genomes
        self.recs = {}

    # ---- raw JSON
    def json(self, kind, i, use_cache=True):
        txt = self.f.get(API + "%s/%s.json" % (kind, i), key="%s_%s" % (kind, i), use_cache=use_cache)
        return json.loads(txt)

    def page(self, url):
        return json.loads(self.f.get(url, use_cache=False))

    def listing(self, endpoint, progress=None, **params):
        """All entries of a list endpoint (follows 'next')."""
        url = API + endpoint + ".json" + ("?" + urllib.parse.urlencode(params) if params else "")
        out = []
        while url:
            r = self.page(url)
            out += r.get("values", [])
            resp = r.get("response", {})
            if progress:
                progress("  list %s: page %s of %s" % (endpoint, resp.get("current_page"), resp.get("total_pages")))
            url = resp.get("next")
        return out

    # ---- records
    def get(self, key, parent=None):
        if key in self.recs:
            return self.recs[key]
        i = key.split(":", 1)[1]
        e = self.json("names", i)
        rec = self.record(e)
        self.recs[key] = rec
        return rec

    def record(self, e):
        i = str(e["id"])
        name = e.get("name", "")
        styl = e.get("formal_styling") or {}
        raw = clean(styl.get("raw", "")) if isinstance(styl, dict) else ""
        flags = _flags(styl.get("html", "") if isinstance(styl, dict) else "")
        rec = {"key": sc_key(i), "record_no": i, "source": "seqcode", "rank": e.get("rank") or "",
               "name": name, "url": REGISTRY + "names/" + i, "doi_link": e.get("uri") or "https://seqco.de/i:" + i,
               "nomenclatural_status": e.get("status_name") or "",
               "taxonomic_status": ("correct name" if flags["correct"] else
                                    "not correct name" if flags["correct"] is False else ""),
               "candidatus": "yes" if flags["candidatus"] else "",
               "priority_date": (e.get("priority_date") or "")[:10],
               "children": [], "synonyms": []}
        # authority: 'Tangaroaea hikurangi(Ts) Sun et al., 2025 (priority 2026)'
        # the name itself may be quoted ('“Abiotrophia massiliensis”') and prefixed with Candidatus
        q = "[\"'\u201c\u201d\u2018\u2019]?"
        bare = re.sub(r"^Candidatus\s+", "", name)
        a = re.sub(r"^%s(?:Candidatus\s+|Ca\.\s+)?%s%s" % (q, re.escape(bare), q), "", raw).strip()
        a = re.sub(r"^\s*\(T\w*\)", "", a).strip()
        a = re.sub(r"\s*\(priority \d{4}\)", "", a).strip()
        rec["authority"] = a
        m = re.search(r",?\s*(\d{4})\s*$", a)
        rec["authors"], rec["year"] = (a[: m.start()].strip(), m.group(1)) if m else (a, "")
        # nomenclatural type
        nt = e.get("nomenclatural_type") or {}
        cls = nt.get("class")
        if cls == "Name" and nt.get("id"):
            rec["type_key"] = sc_key(nt["id"])
            rec["type_name"] = nt.get("display", "")
        elif cls == "Strain":
            d = re.sub(r"^Strain:\s*", "", nt.get("display") or "")
            rec["type_strains"] = [x.strip() for x in d.split("=") if x.strip()]
            rec["type_name"] = nt.get("display", "")
        elif cls == "Genome" and nt.get("id"):
            rec["type_name"] = nt.get("display", "")
            g = {"id": nt["id"], "display": nt.get("display", "")}
            m = re.search(r":\s*(\S+)\s*$", nt.get("display") or "")
            if m:
                g["accession"] = m.group(1)
            if self.genomes:
                try:
                    gj = self.json("genomes", nt["id"])
                    g.update(accession=gj.get("accession", g.get("accession", "")),
                             database=gj.get("database", ""), kind=gj.get("kind", ""))
                    feats = gj.get("genomic_features") or {}
                    for k in GENOME_FIELDS:
                        if feats.get(k) is not None:
                            g[k] = feats[k]
                    smp = gj.get("sample") or {}
                    if smp.get("source_accessions"):
                        g["sample"] = "%s: %s" % (smp.get("source_database", ""), ", ".join(smp["source_accessions"]))
                except Exception as ex:
                    rec["error"] = "genome %s: %s" % (nt["id"], ex)
            rec["genome"] = g
        # publications
        p = e.get("proposed_in") or e.get("not_validly_proposed_in")
        if isinstance(p, list):
            p = p[0] if p else None
        if p:
            rec["publication"] = p.get("citation", "")
            rec["pub_doi"] = "https://doi.org/" + p["doi"] if p.get("doi") else ""
            rec["pub_kind"] = "Proposed in" if e.get("proposed_in") else "Not validly proposed in"
            rec["pub_title"] = ""
            if p.get("id"):
                try:
                    pj = self.json("publications", p["id"])
                    rec["pub_title"] = clean(pj.get("title", ""))
                    if not rec["year"] and pj.get("journal_date"):
                        rec["year"] = str(pj["journal_date"])[:4]
                except Exception:
                    pass
        em = e.get("emended_in") or []
        if isinstance(em, dict):
            em = [em]
        rec["emended_in"] = "; ".join(x.get("citation", "") for x in em if isinstance(x, dict))
        reg = e.get("register") or {}
        if reg:
            rec["register"] = reg.get("acc_url", "")
            rec["register_link"] = reg.get("uri", "")
        # lineage and children
        lin, keys = {}, {}
        for c in e.get("classification") or []:
            if c.get("rank"):
                lin[c["rank"]] = c.get("name", "")
                keys[c["rank"]] = sc_key(c["id"])
        cl = e.get("classification") or []
        if cl:
            rec["parent"], rec["parent_key"] = cl[-1].get("name", ""), sc_key(cl[-1]["id"])
        if rec["rank"]:
            lin[rec["rank"]] = name
            keys[rec["rank"]] = rec["key"]
        rec["lineage"], rec["lineage_keys"] = lin, keys
        rec["children"] = [{"key": sc_key(c["id"]), "name": c.get("name", "")} for c in e.get("children") or []]
        return rec

    def children(self, rec):
        out = []
        for c in rec.get("children", []):
            try:
                out.append((c["key"], self.get(c["key"]).get("rank", "")))
            except Exception:
                out.append((c["key"], ""))
        out.sort(key=lambda x: bare_name(self.recs[x[0]]["name"]) if x[0] in self.recs else x[0])
        return out

    def resolve(self, text, rank_hint=None):
        t = text.strip()
        m = (re.search(r"seqco\.de/i:(\d+)", t) or re.search(r"seqco\.de/names/(\d+)", t) or
             re.search(r"api\.seqco\.de/v1/names/(\d+)", t) or re.fullmatch(r"(?:sc:)?(\d+)", t))
        if m:
            return sc_key(m.group(1))
        q = strip_quotes(re.sub(r"^(Candidatus|Ca\.)\s+", "", t))
        hits = json.loads(self.f.get(REGISTRY + "names/autocomplete.json?q=" + urllib.parse.quote(q),
                                     use_cache=False))
        b = bare_name(t)
        hits = [h for h in hits if bare_name(h.get("value", "")) == b]
        if rank_hint:
            hits = [h for h in hits if h.get("rank") == rank_hint] or hits
        if len(hits) > 1:
            correct = [h for h in hits if _flags(h.get("display", "")).get("correct")]
            hits = correct if len(correct) == 1 else hits
        if not hits:
            raise ValueError("'%s' not found in the SeqCode Registry" % text)
        if len(hits) > 1:
            raise ValueError("'%s' is ambiguous in the SeqCode Registry: %s. Use the registry link "
                             "(https://seqco.de/i:<number>)." % (text, ", ".join(
                                 "%s %s (i:%s)" % (h.get("rank"), h.get("value"), h.get("id")) for h in hits)))
        return sc_key(hits[0]["id"])

    def resolve_fuzzy(self, text, rank):
        """Taxa of the rank whose name contains the text (from the registry's name completion)."""
        q = strip_quotes(re.sub(r"^(Candidatus|Ca\.)\s+", "", text.strip()))
        hits = json.loads(self.f.get(REGISTRY + "names/autocomplete.json?q=" + urllib.parse.quote(q),
                                     use_cache=False))
        t = bare_name(q)
        return [sc_key(h["id"]) for h in sorted(hits, key=lambda h: bare_name(h.get("value", "")))
                if h.get("rank") == rank and t in bare_name(h.get("value", ""))]

    def ancestor(self, rec, rank):
        return rec.get("lineage_keys", {}).get(rank)

    def finish(self, nodes):
        pass

    def stats(self):
        return "%d registry requests, %d from local cache" % (self.f.requests, self.f.cache_hits)


# ====================================================================== local copy of the SeqCode names
def mirror(backend, datadir, statuses=("SeqCode",), progress=log):
    """Download all names of the given statuses (and their type genomes and publications) into the local
    cache. Names already in the cache are not downloaded again (use refresh for that)."""
    ids = []
    for st in statuses:
        progress("Listing names with status %s ..." % st)
        ids += [v["id"] for v in backend.listing("names", progress=progress, status=st)]
    ids = sorted(set(ids))
    progress("%d names" % len(ids))
    failed = []
    for n, i in enumerate(ids, 1):
        try:
            backend.get(sc_key(i))
        except Exception as e:
            failed.append((i, str(e)))
        if n % 50 == 0 or n == len(ids):
            progress("  %d / %d names (%s)" % (n, len(ids), backend.stats()))
    info = {"statuses": list(statuses), "names": len(ids), "failed": len(failed),
            "date": __import__("datetime").datetime.now().strftime("%Y-%m-%d %H:%M")}
    folder = db_dir(datadir, "SeqCode")
    os.makedirs(folder, exist_ok=True)
    write_json(os.path.join(folder, "local_copy.json"), info)
    _describe("describe_seqcode", datadir)
    if failed:
        with open(os.path.join(folder, "local_copy_failures.txt"), "w", encoding="utf-8") as f:
            for i, e in failed:
                f.write("%s\t%s\n" % (i, e))
    return info


def mirror_info(datadir):
    p = os.path.join(db_dir(datadir, "SeqCode"), "local_copy.json")
    try:
        return read_json(p)
    except Exception:
        return None


# ====================================================================== columns and status categories
def _g(n, k):
    g = n.get("genome") or n.get("rep_genome") or {}
    v = g.get(k, "")
    if isinstance(v, float):
        v = round(v, 2)
    return v


def _type_species(n):
    return n.get("rep_species", "") if core.above(n.get("rank", ""), "species") else ""


def _strains(n):
    if n.get("type_strains") and not core.above(n.get("rank", ""), "species"):
        return "; ".join(n["type_strains"])
    return "; ".join(n.get("rep_type_strains", []))


COLUMNS = [
    ("nomenclatural_status", "Status", lambda n: n.get("nomenclatural_status", ""), True),
    ("taxonomic_status", "Taxonomic status", lambda n: n.get("taxonomic_status", ""), True),
    ("candidatus", "Candidatus", lambda n: n.get("candidatus", ""), True),
    ("type_species", "Type species (representative)", _type_species, True),
    ("genome_accession", "Type genome", lambda n: _g(n, "accession"), True),
    ("genome_database", "Genome database", lambda n: _g(n, "database"), False),
    ("genome_kind", "Genome kind", lambda n: _g(n, "kind"), True),
    ("assembly_length", "Genome size (bp)", lambda n: _g(n, "assembly_length"), True),
    ("gc_content", "GC (%)", lambda n: _g(n, "gc_content"), True),
    ("contigs", "Contigs", lambda n: _g(n, "contigs"), True),
    ("n50", "N50", lambda n: _g(n, "n50"), True),
    ("number_of_16s", "16S rRNA genes", lambda n: _g(n, "number_of_16s"), False),
    ("most_complete_16s", "Longest 16S (bp)", lambda n: _g(n, "most_complete_16s"), False),
    ("number_of_23s", "23S rRNA genes", lambda n: _g(n, "number_of_23s"), False),
    ("number_of_trnas", "tRNAs", lambda n: _g(n, "number_of_trnas"), False),
    ("coding_density", "Coding density (%)", lambda n: _g(n, "coding_density"), False),
    ("seq_depth", "Sequencing depth", lambda n: _g(n, "seq_depth"), False),
    ("sample", "Raw data", lambda n: _g(n, "sample"), False),
    ("type_strains", "Type strains", _strains, True),
    ("authors", "Authors", lambda n: n.get("authors", ""), True),
    ("year", "Year", lambda n: n.get("year", ""), True),
    ("priority_date", "Priority date", lambda n: n.get("priority_date", ""), False),
    ("pub_title", "Publication title", lambda n: n.get("pub_title", ""), True),
    ("pub_link", "Publication link", lambda n: n.get("pub_doi", ""), True),
    ("publication", "Publication (citation)", lambda n: n.get("publication", ""), False),
    ("emended_in", "Emended in", lambda n: n.get("emended_in", ""), False),
    ("register", "Register list", lambda n: n.get("register_link", ""), True),
    ("seqcode_link", "SeqCode link", lambda n: n.get("doi_link", ""), True),
    ("type_name", "Nomenclatural type", lambda n: n.get("type_name", ""), False),
    ("record_no", "Registry number", lambda n: n.get("record_no", ""), False),
    ("note", "Note", lambda n: n.get("error", ""), False),
]

NOM_CATS = ["seqcode", "icnp", "icnafp", "automated", "other"]
TAX_CATS = ["correct", "not_correct"]


def nom_category(s, node=None):
    s = (s or "").lower()
    if "seqcode" in s:
        return "seqcode"
    if "icnafp" in s or "icn)" in s:
        return "icnafp"
    if "icnp" in s:
        return "icnp"
    if "automated" in s:
        return "automated"
    return "other"


def tax_category(s, node=None):
    return "correct" if (s or "").startswith("correct") else "not_correct"


SEQCODE = core.Profile("SeqCode", COLUMNS, NOM_CATS, TAX_CATS, nom_category, tax_category)


def _describe(fn, *args):
    """Write DESCRIPTION.md (never fails the main task)."""
    try:
        from . import describe
        getattr(describe, fn)(*args)
    except Exception as e:  # pragma: no cover
        log("  (description not written: %s)" % e)
