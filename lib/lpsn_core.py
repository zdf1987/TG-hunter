"""TG-hunter LPSN module: Task 1 (fetch the complete information of a taxon) and
Task 2 (filter and export).  Three data sources: LPSN web pages (no account),
LPSN API (free account) and the LPSN download file (CSV, used to save requests)."""
import datetime
import os
import re

from .common import (res_dir, RANKS, SORT_RANKS, RANK_INDEX, PASS_THROUGH, guess_rank, above, bare_name, log, Fetcher,
                     write_tsv, write_xlsx, read_json, write_json, VERSION)
from . import lpsn_web as web
from .lpsn_api import LpsnApi, api_record, api_key


# ====================================================================== backends
class WebBackend:
    name = "web"

    def __init__(self, cache_dir, delay=1.0, refresh=False, offline=False, csv=None, bottom="species"):
        self.f = Fetcher(os.path.join(cache_dir, "web"), delay=delay, refresh=refresh, offline=offline)
        self.recs = {}
        self.csv = csv
        self.bottom = bottom
        self.csv_used = 0

    def get(self, key, parent=None):
        if key in self.recs:
            return self.recs[key]
        rank = web.rank_of_path(key)
        rec = None
        if self.csv is not None and (rank == "subspecies" or (rank == "species" and self.bottom == "species")):
            rec = self.csv.record(key)
            if rec is not None:
                self.csv_used += 1
                if parent is not None:
                    rec["parent"], rec["parent_key"] = parent["name"], parent["key"]
                    rec["lineage"] = dict(parent.get("lineage", {}))
                    rec["lineage_keys"] = dict(parent.get("lineage_keys", {}))
                rec["lineage"][rec["rank"]] = rec["name"]
                rec.setdefault("lineage_keys", {})[rec["rank"]] = key
        if rec is None:
            page = self.f.get(web.BASE + key, key=key)
            rec = web.parse_taxon_page(page, key)
            if key.startswith("/taxon/"):
                # numeric link: store under its canonical path as well
                canon = rec.get("lineage_keys", {}).get(rec["rank"])
                if canon:
                    rec["key"] = canon
                    self.recs[canon] = rec
        self.recs[key] = rec
        return rec

    def children(self, rec):
        return [(c["key"], web.rank_of_path(c["key"])) for c in rec.get("children", [])]

    def resolve(self, text, rank_hint=None):
        p = web.normalize_path(text)
        if p:
            return p
        page = self.f.get(web.search_url(text), key="search_" + text, use_cache=False)
        if 'class="title color-' in page:
            # a unique name: LPSN shows the taxon page directly
            rec = web.parse_taxon_page(page, "/search")
            path = rec.get("lineage_keys", {}).get(rec["rank"])
            if path and web.bare_name(rec["name"]) == web.bare_name(text):
                return path
        hits = web.find_name(web.parse_search_page(page), text)
        if rank_hint:
            hits = [h for h in hits if h[0] == rank_hint] or hits
        if not hits:
            raise ValueError("'%s' not found in LPSN" % text)
        if len(hits) > 1:
            raise ValueError("'%s' is ambiguous in LPSN: %s. Give the LPSN URL or the rank."
                             % (text, ", ".join(h[1] for h in hits)))
        return hits[0][1]

    def ancestor(self, rec, rank):
        return rec.get("lineage_keys", {}).get(rank)

    def resolve_fuzzy(self, text, rank):
        """Keys of all taxa of the rank whose name contains the text."""
        page = self.f.get(web.search_url(text), key="search_" + text, use_cache=False)
        t = bare_name(text)
        if 'class="title color-' in page:
            rec = web.parse_taxon_page(page, "/search")
            path = rec.get("lineage_keys", {}).get(rec["rank"])
            return [path] if path and rec["rank"] == rank and t in bare_name(rec["name"]) else []
        return [p for r, p, n, _ in web.parse_search_page(page) if r == rank and t in bare_name(n)]

    def finish(self, nodes):
        pass

    def stats(self):
        return "%d pages downloaded, %d from local cache, %d names from the LPSN CSV file" % (
            self.f.requests, self.f.cache_hits, self.csv_used)


class ApiBackend:
    name = "api"

    def __init__(self, cache_dir, user, password, refresh=False, web_supplement=False, delay=1.0, offline=False,
                 csv=None):
        self.api = LpsnApi(user, password)
        # the API holds only validly published names: species and subspecies with other names come from the LPSN
        # download file (csv); the web pages only when asked for (automated web access needs LPSN's permission)
        self.csv = csv
        self.csv_added = 0
        self.web = WebBackend(cache_dir, delay=delay, refresh=refresh, offline=offline) if web_supplement else None
        self.web_added = 0
        self.cache_file = os.path.join(cache_dir, "api", "records.json")
        self.entries = {}
        if os.path.exists(self.cache_file) and not refresh:
            try:
                self.entries = read_json(self.cache_file)
            except Exception:
                self.entries = {}
        self.recs = {}
        self.kids = {}

    def _entries(self, ids):
        need = [str(i) for i in ids if str(i) not in self.entries]
        if need:
            self.entries.update(self.api.fetch(need))

    def get(self, key, parent=None):
        if key in self.recs:
            return self.recs[key]
        if key.startswith("/"):                       # a name not in the API: download file, else web page
            rec = self.csv.record(key) if self.csv is not None else None
            if rec is not None:
                if parent is not None:
                    rec["lineage"] = dict(parent.get("lineage", {}))
                    rec["lineage_keys"] = dict(parent.get("lineage_keys", {}))
                rec["lineage"][rec["rank"]] = rec["name"]
                rec.setdefault("lineage_keys", {})[rec["rank"]] = key
            elif self.web is not None:
                rec = self.web.get(key, parent)
            else:
                raise IOError("%s is not in the LPSN API nor in the download file" % key)
            self.recs[key] = rec
            return rec
        rid = key.split(":", 1)[1]
        self._entries([rid])
        if rid not in self.entries:
            raise IOError("record %s not found in the LPSN API" % rid)
        rec = api_record(self.entries[rid])
        if parent is not None:
            rec["lineage"] = dict(parent.get("lineage", {}))
            rec["lineage_keys"] = dict(parent.get("lineage_keys", {}))
        rec["lineage"][rec["rank"]] = rec["name"]
        rec.setdefault("lineage_keys", {})[rec["rank"]] = key
        self.recs[key] = rec
        return rec

    def children(self, rec):
        if rec.get("source") == "web":
            return self.web.children(rec)
        if rec.get("source") == "csv":
            return [(k, r) for _, k, r in sorted(self.csv.children_of(rec["name"]), key=lambda x: bare_name(x[0]))]
        rid = int(rec["record_no"])
        ids = self.api.flexible_search({"lpsn_parent_id": rid})
        self._entries(ids)
        out = []
        for i in ids:
            e = self.entries.get(str(i))
            if e:
                out.append((e.get("full_name", ""), api_key(i), e.get("category", "")))
        if self.csv is not None and rec.get("rank") in ("genus", "species"):
            have = {bare_name(n) for n, _, _ in out}
            for name, path, rank in self.csv.children_of(rec["name"]):
                if bare_name(name) not in have:
                    out.append((name, path, rank))
                    have.add(bare_name(name))
                    self.csv_added += 1
        if self.web is not None:
            try:
                page_rec = self.web.get("/taxon/%s" % rid)
                have = {bare_name(n) for n, _, _ in out}
                for c in page_rec.get("children", []):
                    if bare_name(c["name"]) not in have:
                        out.append((c["name"], c["key"], web.rank_of_path(c["key"])))
                        self.web_added += 1
            except Exception as e:
                log("  note: web child list of %s not available (%s); names not validly published "
                    "may be missing" % (rec["name"], e))
        out.sort(key=lambda x: bare_name(x[0]))
        return [(k, r) for _, k, r in out]

    def resolve(self, text, rank_hint=None):
        t = text.strip()
        m = re.search(r"(?:/taxon/|rn\.|^rn:)(\d+)", t)
        if m or t.isdigit():
            return api_key(m.group(1) if m else t)
        p = web.normalize_path(t)
        if p:  # web URL -> name from the slug
            rank_hint = rank_hint or web.rank_of_path(p)
            slug = p.split("/")[-1].split("-")
            t = " ".join([slug[0].capitalize()] + slug[1:3] if len(slug) < 3 else
                         [slug[0].capitalize(), slug[1], "subsp.", slug[2]])
        ids = self.api.advanced_search(taxon_name=re.sub(r"^Candidatus\s+", "", t.replace('"', "")))
        self._entries(ids)
        b = bare_name(t)
        hits = [i for i in ids if bare_name(self.entries.get(str(i), {}).get("full_name", "")) == b]
        if rank_hint:
            hits = [i for i in hits if self.entries[str(i)].get("category") == rank_hint] or hits
        if not hits:
            raise ValueError("'%s' not found with the LPSN API" % text)
        if len(hits) > 1:
            raise ValueError("'%s' is ambiguous: record numbers %s. Use one of them as input."
                             % (text, ", ".join(map(str, hits))))
        return api_key(hits[0])

    def resolve_fuzzy(self, text, rank):
        ids = self.api.advanced_search(taxon_name=re.sub(r"^Candidatus\s+", "", text.replace('"', "")))
        self._entries(ids)
        t = bare_name(text)
        out = []
        for i in ids:
            e = self.entries.get(str(i), {})
            if e.get("category") == rank and t in bare_name(e.get("full_name", "")):
                out.append((bare_name(e.get("full_name", "")), api_key(i)))
        return [k for _, k in sorted(out)]

    def ancestor(self, rec, rank):
        e = self.entries.get(rec["record_no"])
        chain = []
        while e and e.get("lpsn_parent_id"):
            pid = str(e["lpsn_parent_id"])
            self._entries([pid])
            e = self.entries.get(pid)
            if not e:
                break
            chain.append(e)
            if e.get("category") == rank:
                return api_key(e["id"])
        return None

    def lineage_above(self, rec):
        """Fill the lineage of the top taxon by following the parents."""
        e = self.entries.get(rec["record_no"])
        lin, keys = {}, {}
        while e and e.get("lpsn_parent_id"):
            pid = str(e["lpsn_parent_id"])
            self._entries([pid])
            e = self.entries.get(pid)
            if not e:
                break
            lin[e["category"]] = e["full_name"]
            keys[e["category"]] = api_key(e["id"])
        lin.update(rec["lineage"])
        keys.update(rec.get("lineage_keys", {}))
        rec["lineage"], rec["lineage_keys"] = lin, keys

    def finish(self, nodes):
        """Names of linked records (correct name, type, parent, basonym)."""
        need = set()
        for r in nodes:
            for k in ("correct_name_key", "type_key", "parent_key", "basonym_key"):
                if str(r.get(k, "")).startswith("rn:"):
                    need.add(r[k].split(":", 1)[1])
        self._entries(need)
        for r in nodes:
            for k, nk in (("correct_name_key", "correct_name"), ("type_key", "type_name"),
                          ("parent_key", "parent"), ("basonym_key", "basonym")):
                if str(r.get(k, "")).startswith("rn:"):
                    e = self.entries.get(r[k].split(":", 1)[1])
                    if e:
                        r[nk] = e.get("full_name", "")
        os.makedirs(os.path.dirname(self.cache_file), exist_ok=True)
        write_json(self.cache_file, self.entries)

    def stats(self):
        s = "%d LPSN API requests" % self.api.requests
        if self.csv is not None:
            s += "; %d names (not validly published) from the LPSN download file" % self.csv_added
        if self.web is not None:
            s += "; web pages: %d downloaded, %d from local cache; %d names only on the web pages" % (
                self.web.f.requests, self.web.f.cache_hits, self.web_added)
        return s


# ====================================================================== Task 1
def fetch(backend, query, top_rank=None, bottom_rank="species", rank_hint=None, rep_fetch=True,
          progress=log):
    """Collect all taxa from top_rank down to bottom_rank. Returns (nodes, failures)."""
    if not rank_hint:
        g = guess_rank(query)
        rank_hint = g if g in RANKS else None
    key = backend.resolve(query, rank_hint)
    rec = backend.get(key)
    if top_rank and top_rank != rec["rank"]:
        if above(rec["rank"], top_rank):
            raise ValueError("%s is a %s; the highest rank cannot be %s" % (rec["name"], rec["rank"], top_rank))
        akey = backend.ancestor(rec, top_rank)
        if not akey:
            raise ValueError("no %s found above %s" % (top_rank, rec["name"]))
        rec = backend.get(akey)
    if above(bottom_rank, rec["rank"]):
        raise ValueError("lowest rank (%s) is above the rank of %s (%s)" % (bottom_rank, rec["name"], rec["rank"]))
    if hasattr(backend, "lineage_above"):
        backend.lineage_above(rec)
    progress("Top taxon: %s %s (%s)" % (rec["rank"], rec["name"], rec.get("url", "")))

    nodes, failures, seen = [], [], set()
    skipped_lower = [0]

    def expand(rec, level=0):
        """Child taxa; taxa of the pass-through ranks (suborder ...) are replaced by their own children."""
        out = []
        for ckey, crank in backend.children(rec):
            if crank in PASS_THROUGH and level < 4:
                if ckey in seen:
                    continue
                seen.add(ckey)
                try:
                    sub = backend.get(ckey, parent=rec)
                    progress("  (%s %s: its child taxa are attached to %s)" % (crank, sub["name"], rec["name"]))
                    out += expand(sub, level + 1)
                except Exception as e:
                    failures.append((ckey, str(e)))
            else:
                out.append((ckey, crank))
        return out

    def visit(rec, code, depth, parent_code):
        node = dict(rec)
        node.update(code=code, depth=depth, parent_code=parent_code)
        nodes.append(node)
        if rec["rank"] != "genome":
            progress("  [%d] %s %s %s" % (len(nodes), code, rec["rank"], rec["name"]))
        if not above(rec["rank"], bottom_rank):
            return
        try:
            kids = expand(rec)
        except Exception as e:
            failures.append((rec["name"], "child taxa: %s" % e))
            node["error"] = "child taxa not retrieved: %s" % e
            return
        n = 0
        for ckey, crank in kids:
            if ckey in seen:
                continue
            if crank and above(bottom_rank, crank):
                skipped_lower[0] += 1
                continue
            seen.add(ckey)
            n += 1
            ccode = str(n) if depth == 0 else "%s.%d" % (code, n)
            try:
                crec = backend.get(ckey, parent=rec)
            except Exception as e:
                info = next((c for c in rec.get("children", []) if c["key"] == ckey), {})
                failures.append((info.get("name", ckey), str(e)))
                nodes.append({"key": ckey, "rank": crank, "name": info.get("name", ckey),
                              "nomenclatural_status": info.get("nomenclatural_status", ""),
                              "taxonomic_status": info.get("taxonomic_status", ""),
                              "url": web.BASE + ckey if ckey.startswith("/") else "",
                              "code": ccode, "depth": depth + 1, "parent_code": code,
                              "lineage": dict(rec.get("lineage", {})), "error": str(e)})
                progress("  FAILED %s: %s" % (info.get("name", ckey), e))
                continue
            if above(bottom_rank, crec.get("rank", "")) or crec.get("rank") not in RANK_INDEX:
                n -= 1                     # below the lowest rank or without a usable rank (known only now)
                skipped_lower[0] += 1
                continue
            visit(crec, ccode, depth + 1, code)

    seen.add(rec["key"])
    visit(rec, "0", 0, "")

    # representative type species (and its type strains) for taxa above species
    bykey = {n["key"]: n for n in nodes}
    for n in nodes:
        if n.get("error") or not above(n["rank"], "species"):
            continue
        at_bottom = n["rank"] == bottom_rank
        cur, steps = n, 0
        while cur and cur.get("type_key") and steps < 8:
            steps += 1
            tk = cur["type_key"]
            nxt = bykey.get(tk) or backend.recs.get(tk)
            if nxt is None and at_bottom and rep_fetch:
                try:
                    nxt = backend.get(tk)
                except Exception as e:
                    failures.append((n["name"], "type taxon %s: %s" % (tk, e)))
                    nxt = None
            if nxt is None:
                break
            if not above(nxt["rank"], "species"):
                n["rep_species"] = nxt["name"]
                n["rep_species_key"] = nxt["key"]
                n["rep_type_strains"] = nxt.get("type_strains", [])
                if nxt.get("genome"):
                    n["rep_genome"] = nxt["genome"]
                break
            cur = nxt
    backend.finish(nodes)
    if skipped_lower[0]:
        progress("Note: %d child taxa below the lowest rank (%s) were not collected." % (skipped_lower[0], bottom_rank))
    return nodes, failures


def split_prefix(text):
    """'g__Bacillus' -> ('genus', 'Bacillus'); other text -> (None, text)."""
    m = re.match(r"^\s*([dpcofgs])__(.+)$", text or "")
    if m:
        return {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus",
                "s": "species"}[m.group(1)], m.group(2).strip()
    return None, (text or "").strip()


def fetch_many(backend, query, top_rank=None, bottom_rank="species", fuzzy=False, rank_hint=None,
               rep_fetch=True, progress=log):
    """Like fetch(), for an input that may match several taxa (fuzzy search: every taxon of the rank whose
    name contains the text; GTDB: all variants Bacillus, Bacillus_A ...). Several taxa go into one table
    numbered 1, 2, 3 ... Returns (nodes, failures, number of top taxa)."""
    prank, name = split_prefix(query)
    rank = prank or rank_hint
    if fuzzy:
        if not rank:
            g = guess_rank(name)
            rank = g if g in RANKS else "genus"
        keys = backend.resolve_fuzzy(name, rank)
        if not keys:
            raise ValueError("no %s name contains '%s'" % (rank, name))
    elif hasattr(backend, "resolve_all"):
        keys = backend.resolve_all(query)
    else:
        keys = [backend.resolve(name, rank)]
    if top_rank:                       # climb to the highest rank; the same ancestor only once
        tops = []
        for k in keys:
            rec = backend.get(k)
            if rec["rank"] == top_rank:
                a = k
            elif above(rec["rank"], top_rank):
                raise ValueError("%s is a %s; the highest rank cannot be %s" % (rec["name"], rec["rank"], top_rank))
            else:
                a = backend.ancestor(rec, top_rank)
                if not a:
                    raise ValueError("no %s found above %s" % (top_rank, rec["name"]))
            if a not in tops:
                tops.append(a)
        keys = tops
    if len(keys) > 1:
        progress("%d taxa match %s" % (len(keys), query))
    parts, failures = [], []
    for k in keys:
        nodes, fails = fetch(backend, k, bottom_rank=bottom_rank, rep_fetch=rep_fetch, progress=progress)
        parts.append(nodes)
        failures += fails
    return combine(parts), failures, len(parts)


def combine(parts):
    """Several fetched trees in one table: the k-th top taxon gets number k, its children k.1, k.2 ..."""
    if len(parts) == 1:
        return parts[0]
    out = []
    for k, nodes in enumerate(parts, 1):
        for n in nodes:
            n = dict(n)
            n["code"] = str(k) if n["code"] == "0" else "%d.%s" % (k, n["code"])
            pc = n.get("parent_code", "")
            n["parent_code"] = "" if not pc else (str(k) if pc == "0" else "%d.%s" % (k, pc))
            out.append(n)
    return out


def result_dir_many(datadir, query, nodes, n_tops, bottom_rank, module="LPSN", fuzzy=False):
    if n_tops == 1 and not fuzzy:
        return result_dir(datadir, nodes, bottom_rank, module)
    _, name = split_prefix(query)
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_") or "taxa"
    if fuzzy or "*" in name or "?" in name:
        safe = "match-" + safe
    return os.path.join(res_dir(datadir, module), "%s_%s-%s" % (safe, nodes[0]["rank"], bottom_rank))


# ====================================================================== columns
def _join(x):
    return "; ".join(x) if isinstance(x, list) else (x or "")


def _pub_link(n):
    if n.get("pub_doi"):
        return n["pub_doi"]
    if n.get("pub_pmid"):
        return "https://pubmed.ncbi.nlm.nih.gov/%s/" % n["pub_pmid"]
    return ""


def _strains(n):
    if n.get("type_strains") and not above(n.get("rank", ""), "species"):
        return _join(n["type_strains"])
    return _join(n.get("rep_type_strains", []))


def _type_species(n):
    if not above(n.get("rank", ""), "species"):
        return ""
    return n.get("rep_species", "")


# key: (header, function, part of the default export)
COLUMNS = [
    ("nomenclatural_status", "Nomenclatural status", lambda n: n.get("nomenclatural_status", ""), True),
    ("taxonomic_status", "Taxonomic status", lambda n: n.get("taxonomic_status", ""), True),
    ("correct_name", "Correct name", lambda n: n.get("correct_name", ""), True),
    ("proposed_as", "Proposed as", lambda n: n.get("proposed_as", ""), True),
    ("type_species", "Type species (representative)", _type_species, True),
    ("type_strains", "Type strains", _strains, True),
    ("authors", "Authors", lambda n: n.get("authors", ""), True),
    ("year", "Year", lambda n: n.get("year", ""), True),
    ("pub_title", "Original publication title", lambda n: n.get("pub_title", ""), True),
    ("pub_link", "Publication link", _pub_link, True),
    ("ijsem_list_link", "Validation/IJSEM list link", lambda n: n.get("ijsem_list_doi", ""), True),
    ("lpsn_link", "LPSN link", lambda n: n.get("url", "") if n.get("url", "").startswith("https://lpsn") else n.get("doi_link", ""), True),
    # further columns, available but not exported by default
    ("type_name", "Nomenclatural type", lambda n: n.get("type_name", ""), False),
    ("pub_kind", "Publication kind", lambda n: n.get("pub_kind", ""), False),
    ("publication", "Publication", lambda n: n.get("publication", ""), False),
    ("ijsem_list_kind", "IJSEM list kind", lambda n: n.get("ijsem_list_kind", ""), False),
    ("ijsem_list", "IJSEM list", lambda n: n.get("ijsem_list", ""), False),
    ("basonym", "Basonym", lambda n: n.get("basonym", ""), False),
    ("risk_group", "Risk group", lambda n: n.get("risk_group", ""), False),
    ("ssu_accession", "16S rRNA gene", lambda n: n.get("ssu_accession", ""), False),
    ("record_no", "LPSN record number", lambda n: n.get("record_no", ""), False),
    ("doi_link", "LPSN permanent link", lambda n: n.get("doi_link", ""), False),
    ("group", "Name group", lambda n: n.get("group", ""), False),
    ("note", "Note", lambda n: n.get("error", ""), False),
]
COLUMN_KEYS = [c[0] for c in COLUMNS]
DEFAULT_COLUMNS = [c[0] for c in COLUMNS if c[3]]


def ranks_in(nodes):
    present = {n["rank"] for n in nodes}
    return [r for r in SORT_RANKS if r in present]


class Profile:
    """What differs between the modules (LPSN, SeqCode ...): columns and status categories."""

    def __init__(self, name, columns, nom_cats, tax_cats, nom_category, tax_category):
        self.name, self.columns = name, columns
        self.column_keys = [c[0] for c in columns]
        self.default_columns = [c[0] for c in columns if c[3]]
        self.nom_cats, self.tax_cats = nom_cats, tax_cats
        self.nom_category, self.tax_category = nom_category, tax_category


def table(nodes, columns=None, ranks=None, code_key="code", profile=None):
    profile = profile or LPSN
    columns = columns or profile.default_columns
    ranks = ranks or ranks_in(nodes)
    cols = [c for c in profile.columns if c[0] in columns]
    cols.sort(key=lambda c: columns.index(c[0]))
    header = ["No."] + [r.capitalize() for r in ranks] + [c[1] for c in cols]
    rows = []
    for n in nodes:
        row = [n.get(code_key, "")]
        row += [(n["name"] if n["rank"] == r else "") for r in ranks]
        row += [c[2](n) for c in cols]
        rows.append(row)
    return header, rows


# ====================================================================== status categories
NOM_CATS = ["valid", "not_valid", "pro_valid", "not_pro_valid", "other"]
TAX_CATS = ["correct", "synonym", "preferred", "other"]


def nom_category(s, node=None):
    s = (s or "").lower()
    if s.startswith("not pro-validly"):
        return "not_pro_valid"
    if s.startswith("pro-validly"):
        return "pro_valid"
    if s.startswith("not validly"):
        return "not_valid"
    if s.startswith("validly published"):
        return "valid"
    return "other"


def tax_category(s, node=None):
    s = (s or "").lower()
    if s.startswith("correct name"):
        return "correct"
    if s.startswith("synonym"):
        return "synonym"
    if s.startswith("preferred name"):
        return "preferred"
    return "other"


# ====================================================================== result folders
def result_dir(datadir, nodes, bottom_rank, module="LPSN"):
    top = nodes[0]
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", top["name"]).strip("_")
    return os.path.join(res_dir(datadir, module), "%s_%s-%s" % (safe, top["rank"], bottom_rank))


def save_result(outdir, nodes, failures, meta, profile=None):
    profile = profile or LPSN
    os.makedirs(outdir, exist_ok=True)
    write_json(os.path.join(outdir, "lpsn_records.json"), {"meta": meta, "nodes": nodes})
    h, rows = table(nodes, profile.column_keys, profile=profile)
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", nodes[0]["name"])
    write_tsv(os.path.join(outdir, "%s_%s_complete.tsv" % (profile.name, name)), h, rows)
    with open(os.path.join(outdir, "failures.txt"), "w", encoding="utf-8") as f:
        for n, e in failures:
            f.write("%s\t%s\n" % (n, e))


def load_result(path):
    if os.path.isdir(path):
        path = os.path.join(path, "lpsn_records.json")
    d = read_json(path)
    return d["meta"], d["nodes"]


def list_results(datadir, module="LPSN"):
    base = res_dir(datadir, module)
    out = []
    if os.path.isdir(base):
        for d in sorted(os.listdir(base)):
            p = os.path.join(base, d, "lpsn_records.json")
            if os.path.exists(p):
                out.append(os.path.join(base, d))
    return out


# ====================================================================== Task 2
def name_groups(nodes, profile=None):
    """Group every name that is not the correct name (synonym, misspelling ...) with its correct name,
    if the correct name is in the list. Sets n['group'] (1, 2 ...) and n['group_head'] (the correct name)
    and returns the number of groups."""
    from .common import bare_name
    by_key = {n.get("key"): n for n in nodes if n.get("key")}
    by_name = {}
    for n in nodes:
        by_name.setdefault((n["rank"], bare_name(n["name"])), n)
    groups = {}
    for n in nodes:
        n.pop("group", None)
        n.pop("group_head", None)
    for n in nodes:
        if "correct" in _cats((profile or LPSN).tax_category(n.get("taxonomic_status"), n)) or not n.get("correct_name"):
            continue
        head = by_key.get(n.get("correct_name_key")) or by_name.get((n["rank"], bare_name(n["correct_name"])))
        if head is None or head is n:
            continue
        groups.setdefault(id(head), (head, []))[1].append(n)
    g = 0
    for n in nodes:                      # number the groups in table order
        if id(n) in groups:
            g += 1
            head, members = groups[id(n)]
            head["group"], head["group_head"] = g, True
            for m in members:
                m["group"], m["group_head"] = g, False
    return g


def _cats(c):
    return set(c) if isinstance(c, (set, list, tuple)) else {c}


def select(nodes, nom=None, tax=None, top_rank=None, bottom_rank=None, exclude=None, renumber=True,
           dedup=False, profile=None, keep=None, hide_empty=False):
    """Filter nodes and renumber them.
    - nom / tax: status categories to keep (NOM_CATS / TAX_CATS); a removed taxon takes its child taxa with it;
    - exclude: codes ('1.2'), names or LPSN keys to delete, together with their child taxa;
    - top_rank / bottom_rank: rank range to show (taxa above top_rank are hidden, their children kept);
    - dedup: remove synonyms / misspellings whose correct name is also in the list;
    - keep: optional function(node) -> bool, further filter (e.g. genome quality); False removes the
      taxon with its child taxa;
    - hide_empty: taxa without any genome row left are not shown (data with genome rows only)."""
    profile = profile or LPSN
    nom = set(nom or profile.nom_cats)
    tax = set(tax or profile.tax_cats)
    exclude = set(exclude or [])
    cut, out = set(), []
    for n in nodes:
        if n.get("parent_code") in cut:
            cut.add(n["code"])
            continue
        if n["code"] in exclude or n["name"] in exclude or n.get("key") in exclude:
            cut.add(n["code"])
            continue
        if top_rank and above(n["rank"], top_rank):
            continue                                     # hidden, children kept
        if bottom_rank and above(bottom_rank, n["rank"]):
            continue
        if not (_cats(profile.nom_category(n.get("nomenclatural_status"), n)) & nom and
                _cats(profile.tax_category(n.get("taxonomic_status"), n)) & tax):
            cut.add(n["code"])
            continue
        if keep is not None and not keep(n):
            cut.add(n["code"])
            continue
        out.append(dict(n))
    has_genomes = any(n["rank"] == "genome" for n in nodes)
    if keep is not None and has_genomes:
        flag_empty(nodes, out, profile, tax, keep)
    if hide_empty and has_genomes:
        # taxa without any genome row left are not shown
        parent = {n["code"]: n.get("parent_code", "") for n in nodes}
        full = set()
        for n in out:
            if n["rank"] == "genome":
                c = n.get("parent_code", "")
                while c and c not in full:
                    full.add(c)
                    c = parent.get(c, "")
        out = [n for n in out if n["rank"] == "genome" or n["code"] in full]
    name_groups(out, profile)
    if dedup:
        # drop names whose correct name is in the list; their child taxa stay (attached higher up)
        out = [n for n in out if not (n.get("group") and not n.get("group_head"))]
        name_groups(out, profile)
    parent = {n["code"]: n.get("parent_code", "") for n in nodes}
    if renumber:
        renumber_codes(out, parent)
    else:
        for n in out:
            n["new_code"] = n["code"]
    return out


NO_GENOME = "no genome meets the quality criteria"


def flag_empty(nodes, out, profile, tax, keep):
    """Mark the shown taxa that have genomes of the selected kinds, none of which passes keep()."""
    parent = {n["code"]: n.get("parent_code", "") for n in nodes}
    cand, ok = {}, {}
    for n in nodes:
        if n["rank"] != "genome" or not (_cats(profile.tax_category(n.get("taxonomic_status"), n)) & tax):
            continue
        good = keep(n)
        c = n.get("parent_code", "")
        while c:
            cand[c] = cand.get(c, 0) + 1
            if good:
                ok[c] = ok.get(c, 0) + 1
            c = parent.get(c, "")
    for n in out:
        n.pop("flag", None)
        if n["rank"] != "genome" and cand.get(n["code"]) and not ok.get(n["code"]):
            n["flag"] = NO_GENOME


def renumber_codes(nodes, parent):
    """Codes 0 / 1, 2 / 1.1, 1.2 ... for the shown rows (tree order kept).
    A row whose parent is hidden is attached to its nearest shown ancestor."""
    shown = {n["code"] for n in nodes}

    def up(code):
        pc = parent.get(code, "")
        while pc and pc not in shown:
            pc = parent.get(pc, "")
        return pc

    roots = [n for n in nodes if not up(n["code"])]
    single = len(roots) == 1
    new, count, nroot = {}, {}, 0
    for n in nodes:
        pc = up(n["code"])
        if not pc:
            nroot += 1
            code = "0" if single else str(nroot)
        else:
            p = new[pc]
            count[pc] = count.get(pc, 0) + 1
            code = str(count[pc]) if p == "0" else "%s.%d" % (p, count[pc])
        new[n["code"]] = code
        n["new_code"] = code


FLAG_COLOR = "F4B6B6"
GROUP_COLORS = ["FFF2CC", "DDEBF7", "E2EFDA", "FCE4D6", "EDE1F5", "D9F2F2", "F8D7DA", "E7E6E6"]


def export(nodes, outfile, columns=None, fmt="tsv", profile=None):
    h, rows = table(nodes, columns, code_key="new_code", profile=profile)
    if fmt == "xlsx":
        style = [(FLAG_COLOR if n.get("flag") else
                  GROUP_COLORS[(n["group"] - 1) % len(GROUP_COLORS)] if n.get("group") else None,
                  bool(n.get("group_head")) or bool(n.get("flag"))) for n in nodes]
        write_xlsx(outfile, h, rows, row_style=style)
    else:
        write_tsv(outfile, h, rows)
    return len(rows)


def make_meta(backend, query, nodes, failures, top_rank, bottom_rank, module="LPSN"):
    return {"program": "TG-hunter %s" % VERSION, "module": module, "query": query,
            "source": backend.name, "top": nodes[0]["name"], "top_rank": nodes[0]["rank"],
            "bottom_rank": bottom_rank, "taxa": len(nodes), "failures": len(failures),
            "date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "stats": backend.stats()}


LPSN = Profile("LPSN", COLUMNS, NOM_CATS, TAX_CATS, nom_category, tax_category)
