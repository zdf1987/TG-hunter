"""NCBI module: NCBI is used as a genome repository (not as a taxonomy).

Local database (data/databases/NCBI/ncbi.sqlite), two modes chosen by the user:
  type    all genomes from type material + reference genomes of Bacteria and Archaea, from the NCBI Datasets
          API (about 85,000 records, all fields incl. CheckM and the ANI taxonomy check; ~2 minutes)
  refseq  the RefSeq assembly summaries of Bacteria and Archaea (all RefSeq genomes, ~250 MB download, no
          CheckM) + the GenBank genomes from type material (API). CheckM etc. are added for matched genomes.
GenBank genomes that are neither type material nor reference are fetched on demand, by name, and cached.

Matching of taxa (names from the LPSN / SeqCode / GTDB results or a list) to genomes, in three layers:
  accession  genome accessions given by SeqCode / GTDB
  name       the name or one of its synonyms (NCBI resolves unknown names to its current name online)
  strain     type-strain numbers from LPSN (DSM 9849 = ATCC 49176 ...) against strain / culture collection
Data: NCBI Datasets (https://www.ncbi.nlm.nih.gov/datasets), public domain."""
import datetime
import io
import json
import os
import re
import sqlite3
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile

from .common import db_dir, res_dir, USER_AGENT, log, write_json, read_json, write_tsv

API = os.environ.get("TGH_NCBI_API", "https://api.ncbi.nlm.nih.gov/datasets/v2")
FTP = os.environ.get("TGH_NCBI_FTP", "https://ftp.ncbi.nlm.nih.gov")
DOMAINS = (("2", "bacteria"), ("2157", "archaea"))
MODES = ("type", "refseq")
CONFIRM_LIMIT = 500              # ask before fetching more genomes than this by name

FIELDS = ["accession", "paired", "source", "organism", "name_key", "taxid", "strain", "culture_collection",
          "type_material", "refseq_category", "assembly_level", "status", "release_date", "submitter",
          "biosample", "bioproject", "genome_size", "gc", "contigs", "n50", "completeness", "contamination",
          "ani_status", "ani_best", "ani_value", "atypical", "mag", "full", "origin"]
NUMERIC = {"genome_size", "gc", "contigs", "n50", "completeness", "contamination", "ani_value", "full"}
ASSEMBLY_LEVELS = ["Complete Genome", "Chromosome", "Scaffold", "Contig"]


def pct(p, what):
    return "[%3d%%] %s" % (max(0, min(100, int(p))), what)


def ncbi_dir(datadir):
    return db_dir(datadir, "NCBI")


def db_path(datadir):
    return os.path.join(ncbi_dir(datadir), "ncbi.sqlite")


# ====================================================================== names and strain numbers
def name_key(name):
    """'Candidatus Foo bar subsp. baz' -> 'foo bar subsp. baz'; 'Abiotrophia defectiva ATCC 49176' ->
    'abiotrophia defectiva'; GTDB 'Bacillus_A cereus' -> 'bacillus cereus'."""
    t = re.sub(r"[\"'\[\]]", "", name or "").strip()
    t = re.sub(r"^(Candidatus|Ca\.)\s+", "", t)
    t = re.sub(r"^[a-z]__", "", t)
    w = t.split()
    if not w:
        return ""
    w[0] = re.sub(r"_[A-Z]+$", "", w[0])
    if len(w) >= 4 and w[2] in ("subsp.", "subsp", "pv.", "bv."):
        return " ".join([w[0], w[1], "subsp.", w[3]]).lower()
    return " ".join(w[:2]).lower()


def short_name(organism):
    """NCBI organism name without strain: 'Aerococcus urinae NBRC 15544' -> 'Aerococcus urinae'."""
    w = re.sub(r"^Candidatus\s+", "", (organism or "").strip()).split()
    if len(w) >= 4 and w[2] in ("subsp.", "pv.", "bv."):
        return " ".join(w[:4])
    return " ".join(w[:2])


def is_type(type_material):
    """NCBI type-material text that means type material ('not used as type' does not)."""
    t = (type_material or "").lower()
    return bool(t) and "not used" not in t


def species_key(name):
    return " ".join(name_key(name).split()[:2])


_STRAIN = re.compile(r"^([A-Z]{2,9})(\d[\dA-Z]*)$")


STRAIN_PREFIX = re.compile(r"^\s*(?:type\s+strain|strain|isolate|str\.|culture\s+collection)\s*[:=]?\s*", re.I)


def strain_prefix(part):
    """'strain XHP0211', 'Type strain: DSM 1234' -> the designation alone."""
    return STRAIN_PREFIX.sub("", (part or "").strip()).replace("\u1d40", "T")


def designations(*values):
    """Strain designations of a genome, joined with '; ' (no repeats, spaces / case / punctuation ignored)."""
    out, seen = [], set()
    for v in values:
        for part in re.split(r"\s*;\s*", str(v or "")):
            part = part.strip()
            k = re.sub(r"[^A-Za-z0-9]", "", strain_prefix(part)).upper()
            if part and k and k not in seen and part.lower() not in ("missing", "not applicable", "na", "none"):
                seen.add(k)
                out.append(part)
    return "; ".join(out)


def strain_tokens(text):
    """Culture-collection numbers in a strain text: 'ATCC 49176; DSM 9849', 'CCUG:28094', 'CIP 103.243T'
    -> {'ATCC49176', 'DSM9849', 'CCUG28094', 'CIP103243'}. Plain strain names (LT2, GaD) are ignored."""
    out = set()
    for part in re.split(r"[;,=/|()]|\band\b", text or ""):
        t = strain_prefix(part)
        t = re.sub(r"[\s:._-]+", "", t.upper())
        t = re.sub(r"(\d)[TᵀT]$", r"\1", t)
        if _STRAIN.match(t) and len(t) >= 5:
            out.add(t)
    return out


# ====================================================================== NCBI Datasets API
class Api:
    def __init__(self, api_key=None, progress=log):
        self.key = api_key or os.environ.get("NCBI_API_KEY") or saved_api_key()
        self.delay = 0.12 if self.key else 0.36          # 10 / 3 requests per second
        self.progress = progress
        self._last = 0.0

    def get(self, path, params=None, raw=False, timeout=300):
        params = dict(params or {})
        url = API + path + ("?" + urllib.parse.urlencode(params, doseq=True) if params else "")
        headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
        if self.key:
            headers["api-key"] = self.key
        err = None
        for attempt in range(5):
            wait = self.delay - (time.time() - self._last)
            if wait > 0:
                time.sleep(wait)
            self._last = time.time()
            try:
                with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=timeout) as r:
                    data = r.read()
                return data if raw else json.loads(data.decode("utf-8"))
            except urllib.error.HTTPError as e:
                err = e
                if e.code in (400, 404):
                    raise IOError("NCBI: %s (%s)" % (e, url))
                time.sleep(2 * (attempt + 1))
            except Exception as e:  # network errors
                err = e
                time.sleep(2 * (attempt + 1))
        raise IOError("NCBI request failed: %s (%s)" % (err, url))

    def count(self, taxons, filters):
        p = dict(filters, page_size=1, returned_content="ASSM_ACC")
        return int(self.get("/genome/taxon/%s/dataset_report" % quote_list(taxons), p).get("total_count") or 0)

    def reports(self, path, filters, label="", page_size=1000):
        """All reports of a query, page by page, with progress lines."""
        token, done, total = None, 0, None
        while True:
            p = dict(filters, page_size=page_size)
            if token:
                p["page_token"] = token
            d = self.get(path, p)
            total = total or int(d.get("total_count") or 0)
            for r in d.get("reports", []):
                done += 1
                yield r
            if label and total:
                self.progress(pct(100.0 * done / total, "%s: %d of %d" % (label, done, total)))
            token = d.get("next_page_token")
            if not token:
                break

    def taxon_reports(self, taxons, filters, label=""):
        return self.reports("/genome/taxon/%s/dataset_report" % quote_list(taxons), filters, label)

    def accession_reports(self, accessions, label=""):
        accessions = list(accessions)
        for i in range(0, len(accessions), 100):
            part = accessions[i:i + 100]
            for r in self.reports("/genome/accession/%s/dataset_report" % quote_list(part), {}):
                yield r
            if label:
                self.progress(pct(100.0 * min(i + 100, len(accessions)) / len(accessions), label))

    def resolve_names(self, names):
        """NCBI's current scientific name for each name (synonyms are resolved): {query: (name, taxid)}."""
        out = {}
        names = list(names)
        for i in range(0, len(names), 20):
            try:
                d = self.get("/taxonomy/taxon/%s" % quote_list(names[i:i + 20]))
            except IOError:
                continue
            for node in d.get("taxonomy_nodes", []):
                t = node.get("taxonomy") or {}
                if t.get("organism_name"):
                    for q in node.get("query", []):
                        out[q] = (t["organism_name"], str(t.get("tax_id", "")))
        return out


def quote_list(items):
    return ",".join(urllib.parse.quote(str(x), safe="") for x in items)


def api_key_file():
    return os.path.join(os.path.expanduser("~"), ".config", "TG-hunter", "ncbi_api_key")


def saved_api_key():
    try:
        with open(api_key_file(), encoding="utf-8") as f:
            return f.read().strip() or None
    except OSError:
        return None


def save_api_key(key):
    p = api_key_file()
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w", encoding="utf-8") as f:
        f.write((key or "").strip())
    try:
        os.chmod(p, 0o600)
    except OSError:
        pass


def from_report(r, origin=""):
    """Datasets genome report -> flat record."""
    org = r.get("organism") or {}
    ai = r.get("assembly_info") or {}
    st = r.get("assembly_stats") or {}
    bs = ai.get("biosample") or {}
    attrs = {a.get("name"): a.get("value", "") for a in bs.get("attributes", []) if a.get("name")}
    inf = org.get("infraspecific_names") or {}
    cm = r.get("checkm_info") or {}
    ani = r.get("average_nucleotide_identity") or {}
    best = ani.get("best_ani_match") or {}
    aty = ai.get("atypical") or {}
    tm = (r.get("type_material") or {}).get("type_display_text", "")

    def num(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None
    return {"accession": r.get("current_accession") or r.get("accession"),
            "paired": r.get("paired_accession") or (ai.get("paired_assembly") or {}).get("accession", ""),
            "source": "RefSeq" if (r.get("accession") or "").startswith("GCF_") else "GenBank",
            "organism": org.get("organism_name", ""), "name_key": name_key(org.get("organism_name", "")),
            "taxid": str(org.get("tax_id", "")),
            # every designation the submitter gave: assembly strain / isolate and BioSample strain / isolate
            "strain": designations(inf.get("strain"), inf.get("isolate"), bs.get("strain"), attrs.get("strain"),
                                   bs.get("isolate"), attrs.get("isolate")),
            "culture_collection": attrs.get("culture_collection", ""),
            "type_material": tm, "refseq_category": ai.get("refseq_category", ""),
            "assembly_level": ai.get("assembly_level", ""), "status": ai.get("assembly_status", ""),
            "release_date": ai.get("release_date", ""), "submitter": ai.get("submitter", ""),
            "biosample": bs.get("accession", ""), "bioproject": ai.get("bioproject_accession", ""),
            "genome_size": num(st.get("total_sequence_length")), "gc": num(st.get("gc_percent")),
            "contigs": num(st.get("number_of_contigs")), "n50": num(st.get("contig_n50")),
            "completeness": num(cm.get("completeness")), "contamination": num(cm.get("contamination")),
            "ani_status": ani.get("taxonomy_check_status", ""),
            "ani_best": best.get("organism_name", ""), "ani_value": num(best.get("ani")),
            "atypical": "; ".join(aty.get("warnings", [])) if aty.get("is_atypical") else "",
            "mag": "yes" if any("metagenome" in x for x in ai.get("genome_notes", [])) else "",
            "full": 1, "origin": origin}


def from_summary(cols, head):
    """Row of an assembly_summary.txt file -> flat record (no CheckM / ANI)."""
    d = dict(zip(head, cols))

    def num(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None
    strain = designations(re.sub(r"^(strain|isolate)=", "", d.get("infraspecific_name", "")), d.get("isolate", ""))
    rel = d.get("relation_to_type_material", "")
    paired = d.get("gbrs_paired_asm", "")
    return {"accession": d.get("#assembly_accession") or d.get("assembly_accession"),
            "paired": "" if paired == "na" else paired, "source": "RefSeq",
            "organism": d.get("organism_name", ""), "name_key": name_key(d.get("organism_name", "")),
            "taxid": d.get("taxid", ""), "strain": strain, "culture_collection": "",
            "type_material": "" if rel in ("", "na") else rel,
            "refseq_category": "" if d.get("refseq_category") == "na" else d.get("refseq_category", ""),
            "assembly_level": d.get("assembly_level", ""), "status": d.get("version_status", ""),
            "release_date": d.get("seq_rel_date", "").replace("/", "-"), "submitter": d.get("asm_submitter", ""),
            "biosample": d.get("biosample", ""), "bioproject": d.get("bioproject", ""),
            "genome_size": num(d.get("genome_size")), "gc": num(d.get("gc_percent")),
            "contigs": num(d.get("contig_count")), "n50": None, "completeness": None, "contamination": None,
            "ani_status": "", "ani_best": "", "ani_value": None,
            "atypical": "" if d.get("excluded_from_refseq", "na") == "na" else d.get("excluded_from_refseq"),
            "mag": "", "full": 0, "origin": "refseq"}


# ====================================================================== local database
SCHEMA = """
CREATE TABLE IF NOT EXISTS genomes (%s, PRIMARY KEY (accession));
CREATE TABLE IF NOT EXISTS strains (token TEXT, accession TEXT);
CREATE TABLE IF NOT EXISTS names (name TEXT PRIMARY KEY, date TEXT, n INTEGER);
CREATE TABLE IF NOT EXISTS info (key TEXT PRIMARY KEY, value TEXT);
CREATE INDEX IF NOT EXISTS g_name ON genomes(name_key);
CREATE INDEX IF NOT EXISTS g_paired ON genomes(paired);
CREATE INDEX IF NOT EXISTS s_token ON strains(token);
CREATE INDEX IF NOT EXISTS s_acc ON strains(accession);
""" % ", ".join('"%s" %s' % (c, "REAL" if c in NUMERIC else "TEXT") for c in FIELDS)


class Db:
    def __init__(self, path):
        self.path = path
        self.con = sqlite3.connect(path)
        self.con.row_factory = sqlite3.Row
        self.con.executescript(SCHEMA)

    def info(self, key, value=None):
        if value is None:
            r = self.con.execute("SELECT value FROM info WHERE key=?", (key,)).fetchone()
            return r[0] if r else None
        self.con.execute("INSERT OR REPLACE INTO info VALUES (?, ?)", (key, str(value)))

    def put(self, recs, keep_origin=True):
        """Insert or replace records; a full record (API) is not replaced by a summary record."""
        n = 0
        for rec in recs:
            acc = rec.get("accession")
            if not acc:
                continue
            old = self.con.execute("SELECT full, origin FROM genomes WHERE accession=?", (acc,)).fetchone()
            if old is not None:
                if old["full"] and not rec.get("full"):
                    continue
                if keep_origin and old["origin"] and rec.get("origin") not in (None, "", old["origin"]):
                    origins = set(old["origin"].split(",")) | {rec["origin"]}
                    rec = dict(rec, origin=",".join(sorted(origins)))
            self.con.execute("INSERT OR REPLACE INTO genomes VALUES (%s)" % ",".join("?" * len(FIELDS)),
                             [rec.get(c) for c in FIELDS])
            self.con.execute("DELETE FROM strains WHERE accession=?", (acc,))
            for t in strain_tokens(rec.get("strain", "")) | strain_tokens(rec.get("culture_collection", "")):
                self.con.execute("INSERT INTO strains VALUES (?, ?)", (t, acc))
            n += 1
        return n

    def count(self):
        return self.con.execute("SELECT COUNT(*) FROM genomes").fetchone()[0]

    def by_accession(self, acc):
        base = acc.split(".")[0]
        rows = self.con.execute("SELECT * FROM genomes WHERE accession LIKE ? OR paired LIKE ?",
                                (base + ".%", base + ".%")).fetchall()
        return [dict(r) for r in rows]

    def by_name(self, keys):
        out = []
        for k in keys:
            if not k:
                continue
            # the species and its subspecies
            out += [dict(r) for r in self.con.execute(
                "SELECT * FROM genomes WHERE name_key=? OR name_key LIKE ?", (k, k + " subsp. %"))]
        return out

    def by_strain(self, tokens):
        out = []
        for t in tokens:
            out += [dict(r) for r in self.con.execute(
                "SELECT g.* FROM genomes g JOIN strains s ON s.accession=g.accession WHERE s.token=?", (t,))]
        return out

    def commit(self):
        self.con.commit()

    def close(self):
        self.con.commit()
        self.con.close()


def local_info(datadir):
    try:
        return read_json(os.path.join(ncbi_dir(datadir), "local_ncbi.json"))
    except Exception:
        return None


def open_db(datadir):
    if not os.path.exists(db_path(datadir)):
        raise RuntimeError("no local NCBI database (run: TGH_NCBI.py local)")
    return Db(db_path(datadir))


def _summary_records(url, path, progress):
    from .gtdb import download
    download(url, path, progress)
    with open(path, encoding="utf-8", errors="replace") as f:
        head = None
        for line in f:
            if line.startswith("#"):
                if "assembly_accession" in line:
                    head = line.lstrip("# ").rstrip("\n").split("\t")
                    head[0] = "assembly_accession"
                continue
            cols = line.rstrip("\n").split("\t")
            if head:
                yield from_summary(cols, head)


def update(datadir, mode=None, full=False, api_key=None, keep_files=False, progress=log):
    """Build (full) or update (incremental: genomes released since the last update) the local database."""
    os.makedirs(ncbi_dir(datadir), exist_ok=True)
    info = local_info(datadir) or {}
    mode = mode or info.get("mode") or "type"
    if mode not in MODES:
        raise ValueError("mode must be one of %s" % ", ".join(MODES))
    if info.get("mode") and info["mode"] != mode:
        full = True
    if not os.path.exists(db_path(datadir)):
        full = True
    api = Api(api_key, progress)
    today = datetime.date.today().isoformat()
    if full:
        tmp = db_path(datadir) + ".part"
        if os.path.exists(tmp):
            os.remove(tmp)
        db = Db(tmp)
        since = None
        progress("Building the local NCBI database (mode: %s) ..." % mode)
    else:
        db = Db(db_path(datadir))
        last = info.get("updated") or info.get("built")
        since = (datetime.date.fromisoformat(last[:10]) - datetime.timedelta(days=7)).isoformat()
        progress("Updating the local NCBI database (mode: %s): genomes released since %s ..." % (mode, since))
    extra = {"filters.first_release_date": since} if since else {}
    n = 0
    for taxid, dom in DOMAINS:
        if mode == "type":
            jobs = [("type", {"filters.is_type_material": "true"}),
                    ("reference", {"filters.reference_only": "true"})]
        else:
            jobs = [("type", {"filters.is_type_material": "true", "filters.assembly_source": "genbank"})]
            if since:
                jobs.append(("refseq", {"filters.assembly_source": "refseq"}))
            else:
                path = os.path.join(ncbi_dir(datadir), "assembly_summary_refseq_%s.txt" % dom)
                progress("  RefSeq assembly summary (%s)" % dom)
                recs = _summary_records("%s/genomes/refseq/%s/assembly_summary.txt" % (FTP, dom), path, progress)
                batch = []
                for rec in recs:
                    batch.append(rec)
                    if len(batch) >= 20000:
                        n += db.put(batch)
                        db.commit()
                        batch = []
                        progress("    %d RefSeq genomes loaded" % n)
                n += db.put(batch)
                db.commit()
                if not keep_files:
                    os.remove(path)
        for origin, filt in jobs:
            filt = dict(filt, **extra)
            label = "%s %s genomes" % (dom, origin)
            progress("  %s ..." % label)
            batch = []
            for r in api.taxon_reports([taxid], filt, label):
                batch.append(from_report(r, origin))
                if len(batch) >= 2000:
                    n += db.put(batch)
                    batch = []
            n += db.put(batch)
            db.commit()
    db.info("mode", mode)
    total = db.count()
    db.close()
    if full:
        os.replace(db_path(datadir) + ".part", db_path(datadir))
        info = {"mode": mode, "built": today}
    info.update(mode=mode, updated=today, genomes=total)
    write_json(os.path.join(ncbi_dir(datadir), "local_ncbi.json"), info)
    _describe("describe_ncbi", datadir)
    progress("Local NCBI database: %d genomes (mode %s; %d records %s)."
             % (total, mode, n, "loaded" if full else "added or updated"))
    return info


def fill_details(db, api, accessions, progress=log):
    """Add CheckM, ANI check etc. (API records) for genomes known only from the assembly summary."""
    todo = [a for a in accessions
            if (db.con.execute("SELECT full FROM genomes WHERE accession=?", (a,)).fetchone() or [1])[0] != 1]
    if not todo:
        return 0
    progress("Adding CheckM and ANI check for %d genomes ..." % len(todo))
    n = db.put(from_report(r, "refseq") for r in api.accession_reports(todo, "details"))
    db.commit()
    return n


def fetch_by_names(db, api, names, confirm=None, progress=log, max_age=30):
    """All genomes (any category) of these names from NCBI, cached. confirm(count) -> bool is asked when more
    than CONFIRM_LIMIT genomes would be fetched. Names fetched less than max_age days ago are skipped."""
    today = datetime.date.today()
    todo = []
    for nm in sorted(set(x for x in names if x)):
        r = db.con.execute("SELECT date FROM names WHERE name=?", (nm,)).fetchone()
        if r and (today - datetime.date.fromisoformat(r[0])).days < max_age:
            continue
        todo.append(nm)
    if not todo:
        return 0
    total = 0
    for i in range(0, len(todo), 20):
        total += api.count(todo[i:i + 20], {})
    if total > CONFIRM_LIMIT and confirm is not None and not confirm(total):
        progress("Fetching all genomes cancelled (%d genomes)." % total)
        return -1
    progress("Fetching %d genomes of %d names from NCBI ..." % (total, len(todo)))
    n = 0
    for i in range(0, len(todo), 20):
        part = todo[i:i + 20]
        n += db.put(from_report(r, "name") for r in api.taxon_reports(part, {}, "genomes by name"))
        for nm in part:
            db.con.execute("INSERT OR REPLACE INTO names VALUES (?, ?, ?)", (nm, today.isoformat(), 0))
        db.commit()
    return n


def search_strain(db, api, token, progress=log):
    """Online: genomes whose strain contains the number of this culture-collection token (DSM9849 -> 9849),
    kept if a strain / culture-collection token is identical."""
    m = _STRAIN.match(token)
    if not m:
        return []
    found = []
    for taxid, _ in DOMAINS:
        try:
            for r in api.taxon_reports([taxid], {"filters.search_text": m.group(2)}):
                rec = from_report(r, "strain")
                if token in strain_tokens(rec["strain"]) | strain_tokens(rec["culture_collection"]):
                    found.append(rec)
        except IOError as e:
            progress("  (strain search %s: %s)" % (token, e))
    db.put(found)
    db.commit()
    return found


# ====================================================================== targets from the other modules
def targets_from_results(paths):
    """Species / subspecies of LPSN, SeqCode and GTDB results -> targets (merged by correct name)."""
    from . import lpsn_core as core
    targets = {}

    def target(name, rank):
        k = name_key(name)
        t = targets.get(k)
        if t is None:
            t = targets[k] = {"name": name, "rank": rank, "sources": [], "synonyms": [], "strains": [],
                              "accessions": [], "info": {}}
        return t

    def add(lst, items):
        for x in items:
            if x and x not in lst:
                lst.append(x)
    for p in paths:
        meta, nodes = core.load_result(p)
        mod = meta.get("module", "LPSN")
        by_key = {n.get("key"): n for n in nodes}
        for n in nodes:
            if n["rank"] not in ("species", "subspecies"):
                continue
            correct = n.get("correct_name") or n["name"]
            t = target(correct, n["rank"])
            add(t["sources"], [mod])
            if correct != n["name"]:
                add(t["synonyms"], [n["name"]])
            add(t["synonyms"], [s.get("name") for s in n.get("synonyms", []) if isinstance(s, dict)])
            add(t["synonyms"], [s for s in n.get("synonyms", []) if isinstance(s, str)])
            add(t["strains"], n.get("type_strains", []))
            if mod == "SeqCode" and (n.get("genome") or {}).get("accession"):
                add(t["accessions"], [n["genome"]["accession"]])
                t["info"]["SeqCode type genome"] = n["genome"]["accession"]
            if mod == "GTDB":
                for c in n.get("children", []):
                    g = (by_key.get(c.get("key")) or {}).get("genome") or {}
                    if g.get("accession") and ("type strain" in (g.get("type_material") or "")
                                               or g.get("is_rep") == "yes"):
                        add(t["accessions"], [g["accession"]])
                rg = n.get("rep_genome") or {}
                if rg.get("accession"):
                    add(t["accessions"], [rg["accession"]])
            for k, v in (("LPSN status", n.get("nomenclatural_status")) if mod == "LPSN" else (None, None),
                         ("SeqCode status", n.get("nomenclatural_status")) if mod == "SeqCode" else (None, None)):
                if k and v:
                    t["info"][k] = v
    for t in targets.values():
        t["synonyms"] = [s for s in t["synonyms"] if name_key(s) != name_key(t["name"])]
    return list(targets.values())


def targets_from_names(names):
    return [{"name": nm, "rank": "species", "sources": ["list"], "synonyms": [], "strains": [],
             "accessions": [], "info": {}} for nm in names]


# ====================================================================== matching
def match(datadir, targets, genomes="type", online=True, api_key=None, confirm=None, progress=log):
    """Find the NCBI genomes of each target. genomes: type | type+ref | all (which genomes to collect).
    Returns the targets with t['genomes'] = [record + 'methods'] and t['ncbi_names']."""
    db = open_db(datadir)
    api = Api(api_key, progress) if online else None

    def local(t):
        hits = {}

        def hit(rec, how):
            h = hits.setdefault(rec["accession"], dict(rec, methods=[]))
            if how not in h["methods"]:
                h["methods"].append(how)
        for a in t["accessions"]:
            for rec in db.by_accession(a):
                hit(rec, "accession")
        keys = {name_key(t["name"])} | {name_key(s) for s in t["synonyms"]} | \
               {name_key(s) for s in t.get("ncbi_names", [])}
        for rec in db.by_name(keys):
            hit(rec, "name")
        tokens = set()
        for s in t["strains"]:
            tokens |= strain_tokens(s)
        for rec in db.by_strain(tokens):
            hit(rec, "type-strain number")
        return hits

    if online:
        unknown = sorted({a for t in targets for a in t["accessions"] if not db.by_accession(a)})
        if unknown:
            progress("Fetching %d genome accessions not in the local database ..." % len(unknown))
            try:
                db.put(from_report(r, "accession") for r in api.accession_reports(unknown))
                db.commit()
            except IOError as e:
                progress("  (%s)" % e)
    progress("Matching %d taxa with the local NCBI database ..." % len(targets))
    for t in targets:
        t.setdefault("ncbi_names", [])
        t["_hits"] = local(t)
    if online:
        missing = [t for t in targets if not t["_hits"]]
        if missing:
            progress("Resolving %d names without genome online (NCBI synonyms) ..." % len(missing))
            qs = set()
            for t in missing:
                qs |= {t["name"]} | set(t["synonyms"])
            res = api.resolve_names(sorted(qs))
            for t in missing:
                for q in [t["name"]] + t["synonyms"]:
                    if q in res and name_key(res[q][0]) != name_key(t["name"]):
                        if res[q][0] not in t["ncbi_names"]:
                            t["ncbi_names"].append(res[q][0])
                t["_hits"] = local(t)
        missing = [t for t in targets if not t["_hits"] and t["strains"]]
        if missing:
            progress("Searching type-strain numbers of %d taxa online ..." % len(missing))
            for t in missing:
                for tok in sorted({x for s in t["strains"] for x in strain_tokens(s)})[:6]:
                    if search_strain(db, api, tok, progress):
                        break
                t["_hits"] = local(t)
        if genomes == "all":
            names = set()
            for t in targets:
                names |= {t["name"]} | set(t["ncbi_names"]) | {short_name(r["organism"]) for r in t["_hits"].values()
                                                                 if "name" in r["methods"]}
            r = fetch_by_names(db, api, [n for n in names if n and not re.search(r"\bsp\d", n)],
                               confirm, progress)
            if r != -1:
                for t in targets:
                    t["_hits"] = local(t)
        accs = [a for t in targets for a in t["_hits"]]
        if accs:
            fill_details(db, api, accs, progress)
            for t in targets:
                t["_hits"] = local(t)
    for t in targets:
        recs = list(t.pop("_hits").values())
        if genomes != "all":
            recs = [r for r in recs if is_type(r["type_material"]) or "accession" in r["methods"]
                    or "type-strain number" in r["methods"]
                    or (genomes == "type+ref" and r["refseq_category"])]
        t["genomes"] = sorted(recs, key=genome_rank)
        t["ncbi_names"] = sorted(set(t["ncbi_names"]) | {short_name(r["organism"]) for r in recs
                                                          if name_key(r["organism"]) != name_key(t["name"])})
    db.close()
    progress("%d of %d taxa have genomes in NCBI." % (sum(1 for t in targets if t["genomes"]), len(targets)))
    return targets


LEVEL_ORDER = {lv: i for i, lv in enumerate(ASSEMBLY_LEVELS)}


def genome_rank(r):
    """Sort key: type material, RefSeq, completeness, assembly level."""
    return (0 if is_type(r.get("type_material")) else 1, 0 if r.get("source") == "RefSeq" else 1,
            -(r.get("completeness") or 0) + 5 * (r.get("contamination") or 0),
            LEVEL_ORDER.get(r.get("assembly_level"), 9), r.get("accession"))


# ====================================================================== task 1 results
def result_dir(datadir, label):
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", label)[:80] or "ncbi"
    return os.path.join(res_dir(datadir, "NCBI"), safe)


def save_result(outdir, targets, meta):
    os.makedirs(outdir, exist_ok=True)
    write_json(os.path.join(outdir, "ncbi_match.json"), {"meta": meta, "targets": targets})
    h, rows, _ = table(targets, select_genomes={"pairs": "keep"})
    write_tsv(os.path.join(outdir, "NCBI_%s_complete.tsv" % os.path.basename(outdir)), h, rows)


def load_result(path):
    if os.path.isdir(path):
        path = os.path.join(path, "ncbi_match.json")
    d = read_json(path)
    return d["meta"], d["targets"]


def list_results(datadir):
    base = res_dir(datadir, "NCBI")
    if not os.path.isdir(base):
        return []
    return [os.path.join(base, d) for d in sorted(os.listdir(base))
            if os.path.exists(os.path.join(base, d, "ncbi_match.json"))]


# ====================================================================== task 2: filter and table
COLUMNS = [("no", "No."), ("taxon", "Taxon"), ("rank", "Rank"), ("sources", "Sources"),
           ("synonyms", "Synonyms"), ("type_strains", "Type strains"), ("ncbi_name", "NCBI name"),
           ("methods", "Match method"), ("representative", "Representative"),
           ("accession", "Accession"), ("paired", "Paired accession"), ("source", "Database"),
           ("organism", "NCBI organism"), ("strain", "Strain"), ("culture_collection", "Culture collection"),
           ("type_material", "Type material"), ("refseq_category", "RefSeq category"),
           ("assembly_level", "Assembly level"), ("status", "Status"), ("release_date", "Release date"),
           ("submitter", "Submitter"), ("biosample", "BioSample"), ("genome_size", "Genome size (bp)"),
           ("gc", "GC (%)"), ("contigs", "Contigs"), ("n50", "Contig N50"),
           ("completeness", "CheckM completeness"), ("contamination", "CheckM contamination"),
           ("ani_status", "ANI taxonomy check"), ("ani_best", "Best ANI match"), ("ani_value", "Best ANI (%)"),
           ("atypical", "Atypical"), ("mag", "MAG"), ("url", "NCBI link")]
COLUMN_KEYS = [c[0] for c in COLUMNS]
DEFAULT_COLUMNS = ["no", "taxon", "rank", "sources", "ncbi_name", "methods", "representative", "accession",
                   "organism", "strain", "type_material", "assembly_level", "genome_size", "gc", "contigs",
                   "completeness", "contamination", "ani_status", "atypical", "mag"]
TYPE_KINDS = {"type": "assembly from type material", "synonym": "synonym type material",
              "pathotype": "pathotype", "neotype": "neotype", "reftype": "reftype",
              "exemplar": "clade exemplar"}
EMPTY_TEXT = "no genome meets the criteria"
EMPTY_COLOR = "F4B6B6"


def keep_genome(r, opts):
    g = opts.get("genomes", "all")
    tm = (r.get("type_material") or "").lower()
    if g in ("type", "type+ref"):
        ok = is_type(tm) or "accession" in r["methods"] or "type-strain number" in r["methods"]
        if g == "type+ref" and r.get("refseq_category"):
            ok = True
        if not ok:
            return False
    kinds = opts.get("type_kinds")
    if kinds and tm and not any(TYPE_KINDS[k] in tm for k in kinds):
        return False
    if opts.get("levels") and r.get("assembly_level") not in opts["levels"]:
        return False
    if opts.get("min_completeness") is not None and (r.get("completeness") or 0) < opts["min_completeness"]:
        return False
    if opts.get("max_contamination") is not None and \
            (r.get("contamination") is None or r["contamination"] > opts["max_contamination"]):
        return False
    if opts.get("exclude_atypical") and r.get("atypical"):
        return False
    if opts.get("exclude_mag") and r.get("mag"):
        return False
    if opts.get("ani_ok") and r.get("ani_status") not in ("OK", ""):
        return False
    return True


def dedup_pairs(recs):
    """GCA / GCF of the same assembly: keep one (RefSeq)."""
    out, seen = [], set()
    for r in sorted(recs, key=lambda x: 0 if x.get("source") == "RefSeq" else 1):
        base = r["accession"].split("_")[1].split(".")[0]
        if base in seen:
            continue
        seen.add(base)
        out.append(r)
    return sorted(out, key=genome_rank)


def table(targets, columns=None, select_genomes=None, hide_empty=False):
    """Rows: one per genome (taxon columns repeated), a flagged row for a taxon without genome."""
    opts = select_genomes or {}
    columns = columns or COLUMN_KEYS
    head = [dict(COLUMNS)[c] for c in columns]
    rows, styles = [], []
    for i, t in enumerate(targets, 1):
        recs = [r for r in t.get("genomes", []) if keep_genome(r, opts)]
        if opts.get("pairs", "dedup") == "dedup":
            recs = dedup_pairs(recs)
        if opts.get("rep_only") and recs:
            recs = recs[:1]
        base = {"taxon": t["name"], "rank": t["rank"], "sources": ", ".join(t["sources"]),
                "synonyms": "; ".join(t["synonyms"]), "type_strains": "; ".join(t["strains"]),
                "ncbi_name": "; ".join(t.get("ncbi_names", []))}
        if not recs:
            if hide_empty:
                continue
            d = dict(base, no=str(i), accession=EMPTY_TEXT)
            rows.append([fmt(d.get(c)) for c in columns])
            styles.append((EMPTY_COLOR, False))
            continue
        for j, r in enumerate(recs, 1):
            d = dict(base, **r)
            d.update(no="%d.%d" % (i, j), methods="; ".join(r.get("methods", [])),
                     representative="yes" if j == 1 else "",
                     url="https://www.ncbi.nlm.nih.gov/datasets/genome/%s/" % r["accession"])
            rows.append([fmt(d.get(c)) for c in columns])
            styles.append((None, j == 1))
    return head, rows, styles


def fmt(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return ("%d" % v) if v == int(v) and abs(v) > 100 else ("%.2f" % v).rstrip("0").rstrip(".")
    return str(v)


# ====================================================================== download genomes
DOWNLOAD_TYPES = {"genome": ("GENOME_FASTA", ".fna"), "protein": ("PROT_FASTA", ".faa"),
                  "gff": ("GENOME_GFF", ".gff"), "cds": ("CDS_FASTA", "_cds.fna"),
                  "gbff": ("GENOME_GBFF", ".gbff")}


def _member_type(member):
    base = member.rsplit("/", 1)[-1]
    if base == "protein.faa":
        return "protein"
    if base.startswith("cds_from_genomic"):
        return "cds"
    if base.endswith(".gff"):
        return "gff"
    if base.endswith(".gbff"):
        return "gbff"
    if re.search(r"\.(fna|fa|fasta)$", base):
        return "genome"
    return None


def download_genomes(accessions, outdir, api_key=None, names=None, progress=log, batch=20, types=("genome",),
                     subdirs=False):
    """Files from NCBI Datasets, one per accession and type: <accession>[_<name>]<suffix>
    (types genome .fna, protein .faa, gff .gff, cds _cds.fna, gbff .gbff); with subdirs one folder per type.
    Returns (number of accessions with all requested files, failed accessions)."""
    api = Api(api_key, progress)
    os.makedirs(outdir, exist_ok=True)
    accessions = [a for a in dict.fromkeys(accessions) if a]
    types = [t for t in types if t in DOWNLOAD_TYPES] or ["genome"]
    done, failed = 0, []
    for i in range(0, len(accessions), batch):
        part = accessions[i:i + batch]
        try:
            data = api.get("/genome/accession/%s/download" % quote_list(part),
                           {"include_annotation_type": [DOWNLOAD_TYPES[t][0] for t in types]}, raw=True,
                           timeout=1800)
            got = {}
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                for member in z.namelist():
                    m = re.match(r"ncbi_dataset/data/(GC[AF]_\d+\.\d+)/", member)
                    t = _member_type(member) if m else None
                    if t not in types:
                        continue
                    acc = m.group(1)
                    nm = (names or {}).get(acc, "")
                    fn = acc + ("_" + re.sub(r"[^A-Za-z0-9.-]+", "_", nm).strip("_") if nm else "") + \
                        DOWNLOAD_TYPES[t][1]
                    d = os.path.join(outdir, t) if subdirs else outdir
                    os.makedirs(d, exist_ok=True)
                    with z.open(member) as src, open(os.path.join(d, fn), "wb") as dst:
                        dst.write(src.read())
                    got.setdefault(acc, set()).add(t)
            ok = [a for a in part if a in got]
            done += len(ok)
            failed += [a for a in part if a not in got]
            missing = ["%s (%s)" % (a, ", ".join(sorted(set(types) - got[a]))) for a in ok if set(types) - got[a]]
            if missing:
                progress("  not available: " + "; ".join(missing))
        except Exception as e:
            progress("  download failed for %s: %s" % (", ".join(part), e))
            failed += part
        progress(pct(100.0 * min(i + batch, len(accessions)) / len(accessions),
                     "download: %d of %d genomes" % (done, len(accessions))))
    return done, failed


def _describe(fn, *args):
    """Write DESCRIPTION.md (never fails the main task)."""
    try:
        from . import describe
        getattr(describe, fn)(*args)
    except Exception as e:  # pragma: no cover
        log("  (description not written: %s)" % e)
