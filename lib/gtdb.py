"""GTDB module: the release files (metadata of all genomes, species clusters, synonyms) are downloaded once
per release and indexed in a local SQLite database; all queries are local.
Records have the same fields as the LPSN records, so lpsn_core.fetch / select / export work for GTDB too.
Data: https://gtdb.ecogenomic.org (CC BY-SA 4.0)."""
import csv
import datetime
import gzip
import io
import os
import re
import sqlite3
import sys
import urllib.request

from .common import db_dir, USER_AGENT, log, write_json, read_json, above
from . import lpsn_core as core

MIRRORS = {"au": os.environ.get("TGH_GTDB_MIRROR", "https://data.gtdb.ecogenomic.org/releases/latest/"),
           "dk": "https://data.gtdb.aau.ecogenomic.org/releases/latest/"}
PREFIX = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus", "s": "species"}
TAX_RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
CODE = {v: k for k, v in PREFIX.items()}

# metadata columns kept in the local index (name in the GTDB file -> name in the index)
META = [("accession", "accession"), ("gtdb_taxonomy", "gtdb_taxonomy"),
        ("gtdb_representative", "is_rep"), ("gtdb_genome_representative", "rep_accession"),
        ("gtdb_type_designation_ncbi_taxa", "type_designation"),
        ("gtdb_type_designation_ncbi_taxa_sources", "type_sources"),
        ("gtdb_type_species_of_genus", "type_species_of_genus"),
        ("ncbi_organism_name", "ncbi_organism_name"), ("ncbi_taxonomy", "ncbi_taxonomy"),
        ("ncbi_strain_identifiers", "strain"), ("ncbi_type_material_designation", "ncbi_type_material"),
        ("checkm2_completeness", "completeness"), ("checkm2_contamination", "contamination"),
        ("genome_size", "genome_size"), ("gc_percentage", "gc"), ("contig_count", "contigs"),
        ("n50_contigs", "n50"), ("ncbi_assembly_level", "assembly_level"),
        ("ncbi_genome_category", "genome_category"), ("ncbi_refseq_category", "refseq_category"),
        ("ncbi_biosample", "biosample"), ("ncbi_bioproject", "bioproject"), ("ncbi_taxid", "ncbi_taxid"),
        ("ssu_count", "ssu_count"), ("trna_count", "trna_count"), ("ncbi_seq_rel_date", "release_date"),
        ("mimag_high_quality", "mimag_high")]
COLS = [c[1] for c in META]
NUMERIC = {"completeness", "contamination", "genome_size", "gc", "contigs", "n50", "ssu_count", "trna_count"}


# ====================================================================== download and index
def _open(url, timeout=120):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": USER_AGENT}), timeout=timeout)


def latest_version(mirror="au"):
    """'232.0' from releases/latest/VERSION.txt."""
    with _open(MIRRORS[mirror] + "VERSION.txt") as r:
        txt = r.read().decode("utf-8", "replace")
    m = re.search(r"v?(\d+(?:\.\d+)?)", txt)
    if not m:
        raise RuntimeError("cannot read the GTDB version: " + txt[:100])
    return m.group(1)


def release_files(version):
    """Candidate names of each file in releases/latest/ (without the release number there; with it in the
    numbered release folders)."""
    r = "r" + version.split(".")[0]
    return {"bac_meta": ["bac120_metadata.tsv.gz", "bac120_metadata_%s.tsv.gz" % r],
            "arc_meta": ["ar53_metadata.tsv.gz", "ar53_metadata_%s.tsv.gz" % r],
            "sp_clusters": ["auxillary_files/sp_clusters.tsv", "auxillary_files/sp_clusters_%s.tsv" % r],
            "syn_bac": ["auxillary_files/synonyms.bac120.tsv", "auxillary_files/synonyms.bac120_%s.tsv" % r],
            "syn_arc": ["auxillary_files/synonyms.ar53.tsv", "auxillary_files/synonyms.ar53_%s.tsv" % r]}


# GTDB's own documentation of the release (optional; downloaded into the release folder)
DOC_FILES = ["VERSION.txt", "FILE_DESCRIPTIONS.txt", "RELEASE_NOTES.txt", "METHODS.txt"]


def fetch_docs(datadir, version, mirror="au", progress=log):
    """Download GTDB's description files of the release (missing ones are skipped silently)."""
    folder = os.path.join(gtdb_dir(datadir), "release_" + version)
    os.makedirs(folder, exist_ok=True)
    got = []
    for name in DOC_FILES:
        p = os.path.join(folder, name)
        if os.path.exists(p):
            got.append(name)
            continue
        try:
            with _open(MIRRORS[mirror] + name, timeout=60) as r:
                data = r.read()
            if data.lstrip()[:15].lower().startswith((b"<!doctype", b"<html")):
                continue
            with open(p, "wb") as f:
                f.write(data)
            got.append(name)
        except Exception:
            pass
    if got:
        progress("  GTDB documentation: %s" % ", ".join(got))
    return got


def pct(p, what):
    """Progress line read by the GUI: '[ 37%] what'."""
    return "[%3d%%] %s" % (max(0, min(100, int(p))), what)


def download(url, path, progress=log):
    tmp = path + ".part"
    name = os.path.basename(path)
    with _open(url, timeout=600) as r, open(tmp, "wb") as f:
        total = int(r.headers.get("Content-Length") or 0)
        done, last = 0, -1
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
            done += len(chunk)
            if total > 5e6:
                p = int(100 * done / total)
                if p != last and p % 2 == 0:
                    last = p
                    progress(pct(p, "download %s: %.0f of %.0f MB" % (name, done / 1e6, total / 1e6)))
            elif not total and done // (25 << 20) != last:
                last = done // (25 << 20)
                progress("    %s: %.0f MB" % (name, done / 1e6))
    progress(pct(100, "download %s: done" % name))
    os.replace(tmp, path)


def gtdb_dir(datadir):
    return db_dir(datadir, "GTDB")


def local_info(datadir):
    try:
        return read_json(os.path.join(gtdb_dir(datadir), "local_release.json"))
    except Exception:
        return None


def update(datadir, mirror="au", force=False, keep_files=False, progress=log):
    """Download the latest release (if newer than the local one) and build the index."""
    version = latest_version(mirror)
    info = local_info(datadir)
    if info and info.get("version") == version and not force and os.path.exists(db_path(datadir)):
        con = sqlite3.connect(db_path(datadir))
        row = con.execute("SELECT value FROM info WHERE key='synonyms'").fetchone()
        if not row or row[0] != SYN_VERSION:          # index of an older TG-hunter: read the synonyms again
            folder = os.path.join(gtdb_dir(datadir), "release_" + version)
            paths = {k: os.path.join(folder, os.path.basename(v[0])) for k, v in release_files(version).items()}
            load_synonyms(con, paths)
            con.execute("DELETE FROM info WHERE key='synonyms'")
            con.execute("INSERT INTO info VALUES ('synonyms', ?)", (SYN_VERSION,))
            con.commit()
            progress("GTDB synonyms read again.")
        con.close()
        progress("The local GTDB index is up to date (release %s)." % version)
        if not os.path.exists(os.path.join(gtdb_dir(datadir), "DESCRIPTION.md")):
            _describe("describe_gtdb", datadir)
        return info
    progress("Downloading GTDB release %s from %s ..." % (version, MIRRORS[mirror]))
    folder = os.path.join(gtdb_dir(datadir), "release_" + version)
    os.makedirs(folder, exist_ok=True)
    paths = {}
    for k, names in release_files(version).items():
        p = os.path.join(folder, os.path.basename(names[0]))
        paths[k] = p
        if os.path.exists(p) and not force:
            progress("  %s (already downloaded)" % names[0])
            continue
        err = None
        for name in names:
            progress("  %s" % name)
            try:
                download(MIRRORS[mirror] + name, p, progress)
                err = None
                break
            except Exception as e:
                err = e
                progress("    (%s)" % e)
        if err is not None:
            if k.startswith("syn"):
                progress("  (synonyms not available)")
                paths[k] = None
            else:
                raise RuntimeError("cannot download %s from %s: %s" % (names[0], MIRRORS[mirror], err))
    fetch_docs(datadir, version, mirror, progress)
    n = build_index(datadir, paths, version, progress)
    info = {"version": version, "genomes": n, "mirror": mirror,
            "date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M")}
    write_json(os.path.join(gtdb_dir(datadir), "local_release.json"), info)
    _describe("describe_gtdb", datadir)
    if not keep_files:
        for k in ("bac_meta", "arc_meta"):
            try:
                os.remove(paths[k])
            except OSError:
                pass
    progress("GTDB release %s indexed: %d genomes." % (version, n))
    return info


def db_path(datadir):
    return os.path.join(gtdb_dir(datadir), "gtdb.sqlite")


def build_index(datadir, paths, version, progress=log):
    csv.field_size_limit(min(sys.maxsize, 2 ** 31 - 1))
    tmp = db_path(datadir) + ".part"
    if os.path.exists(tmp):
        os.remove(tmp)
    con = sqlite3.connect(tmp)
    rank_cols = ", ".join('"%s" TEXT' % r for r in TAX_RANKS)
    cols = ", ".join('"%s" %s' % (c, "REAL" if c in NUMERIC else "TEXT") for c in COLS)
    con.execute("CREATE TABLE genomes (%s, %s)" % (cols, rank_cols))
    n = 0
    sizes = {k: os.path.getsize(paths[k]) for k in ("bac_meta", "arc_meta")}
    total, before, last = sum(sizes.values()) or 1, 0, -1
    for k in ("arc_meta", "bac_meta"):
        progress("  indexing %s ..." % os.path.basename(paths[k]))
        raw = open(paths[k], "rb")
        with io.TextIOWrapper(gzip.GzipFile(fileobj=raw), encoding="utf-8", newline="") as f:
            rd = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
            head = next(rd)
            idx = [head.index(src) if src in head else None for src, _ in META]
            batch = []
            for row in rd:
                vals = []
                for i, (_, dst) in zip(idx, META):
                    v = row[i] if i is not None and i < len(row) else ""
                    if dst in NUMERIC:
                        try:
                            v = float(v)
                        except ValueError:
                            v = None
                    vals.append(v)
                lin = parse_taxonomy(vals[1])
                batch.append(vals + [lin.get(r, "") for r in TAX_RANKS])
                if len(batch) >= 20000:
                    con.executemany("INSERT INTO genomes VALUES (%s)" % ",".join("?" * (len(COLS) + 7)), batch)
                    n += len(batch)
                    batch = []
                    p = int(95 * (before + raw.tell()) / total)
                    if p != last:
                        last = p
                        progress(pct(p, "index: %d genomes" % n))
            if batch:
                con.executemany("INSERT INTO genomes VALUES (%s)" % ",".join("?" * (len(COLS) + 7)), batch)
                n += len(batch)
        raw.close()
        before += sizes[k]
    progress(pct(96, "index: %d genomes; building the search index ..." % n))
    for r in TAX_RANKS:
        con.execute('CREATE INDEX "i_%s" ON genomes ("%s" COLLATE NOCASE)' % (r, r))
    con.execute('CREATE INDEX i_acc ON genomes (accession)')
    # species clusters
    con.execute("CREATE TABLE clusters (species TEXT PRIMARY KEY, rep TEXT, ani_radius REAL, n_genomes INTEGER)")
    if paths.get("sp_clusters") and os.path.exists(paths["sp_clusters"]):
        with open(paths["sp_clusters"], encoding="utf-8", newline="") as f:
            rd = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
            head = [h.lower() for h in next(rd)]

            def col(*words):
                for i, h in enumerate(head):
                    if all(w in h for w in words):
                        return i
                return None
            ci, ri, ai, ni = col("species"), col("representative"), col("ani", "radius"), col("no.", "genomes")
            for row in rd:
                try:
                    sp = re.sub(r"^s__", "", row[ci])
                    con.execute("INSERT OR REPLACE INTO clusters VALUES (?,?,?,?)",
                                (sp, row[ri] if ri is not None else "",
                                 float(row[ai]) if ai is not None and row[ai] else None,
                                 int(row[ni]) if ni is not None and row[ni] else None))
                except (ValueError, IndexError, TypeError):
                    continue
    load_synonyms(con, paths)
    con.execute("CREATE TABLE info (key TEXT, value TEXT)")
    con.execute("INSERT INTO info VALUES ('version', ?)", (version,))
    con.execute("INSERT INTO info VALUES ('synonyms', ?)", (SYN_VERSION,))
    con.commit()
    con.close()
    os.replace(tmp, db_path(datadir))
    return n


SYN_VERSION = "2"
_SPECIES = re.compile(r"^(s__)?[A-Z][A-Za-z]+(_[A-Z]+)? [a-z]")


def load_synonyms(con, paths):
    """synonyms.bac120 / ar53: GTDB species and the names GTDB treats as their synonyms. The column of the
    synonym names is the one (besides the GTDB species) whose values look like species names; a column
    with 'type' in its header gives the kind of synonym."""
    con.execute("DROP TABLE IF EXISTS synonyms")
    con.execute("CREATE TABLE synonyms (species TEXT, synonym TEXT, kind TEXT)")
    for k in ("syn_bac", "syn_arc"):
        p = paths.get(k)
        if not p or not os.path.exists(p):
            continue
        with open(p, encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
        if len(rows) < 2:
            continue
        head = [h.lower() for h in rows[0]]
        data = rows[1:]
        gi = next((i for i, h in enumerate(head) if "gtdb" in h and "species" in h), 0)
        share = []
        for i in range(len(head)):
            if i == gi:
                continue
            vals = [r[i] for r in data if len(r) > i and r[i]]
            share.append((sum(1 for v in vals if _SPECIES.match(v)) / (len(vals) or 1), "synonym" in head[i], i))
        if not share:
            continue
        si = max(share)[2]
        ti = next((i for i, h in enumerate(head) if "type" in h), None)
        for r in data:
            if len(r) > max(gi, si):
                con.execute("INSERT INTO synonyms VALUES (?,?,?)",
                            (re.sub(r"^s__", "", r[gi]), re.sub(r"^s__", "", r[si]),
                             r[ti].lower().replace("_", " ") if ti is not None and len(r) > ti else ""))
    con.execute("CREATE INDEX IF NOT EXISTS i_syn ON synonyms (species)")


def parse_taxonomy(s):
    out = {}
    for part in (s or "").split(";"):
        part = part.strip()
        if len(part) > 3 and part[1:3] == "__" and part[0] in PREFIX:
            out[PREFIX[part[0]]] = part[3:]
    return out


# ====================================================================== quality
def quality(g):
    """GTDB-style quality score: completeness - 5 x contamination (higher is better)."""
    try:
        return float(g.get("completeness") or 0) - 5 * float(g.get("contamination") or 0)
    except (TypeError, ValueError):
        return -1e9


def best_genome(genomes):
    """Highest quality; ties: complete assemblies, larger N50, fewer contigs."""
    level = {"complete genome": 3, "chromosome": 2, "scaffold": 1}
    return max(genomes, key=lambda g: (quality(g), level.get((g.get("assembly_level") or "").lower(), 0),
                                       g.get("n50") or 0, -(g.get("contigs") or 1e9)), default=None)


def is_type(g):
    return (g.get("type_designation") or "").lower().startswith("type strain")


def is_rep(g):
    return str(g.get("is_rep", "")).lower() in ("t", "true", "1", "yes")


def genome_kind(g):
    c = (g.get("genome_category") or "").lower()
    if "metagenome" in c:
        return "MAG"
    if "single cell" in c:
        return "SAG"
    if c in ("", "none") or "isolate" in c:
        return "isolate"
    return c


# ====================================================================== backend
class GtdbBackend:
    name = "gtdb"

    def __init__(self, datadir, rep_mode="name"):
        p = db_path(datadir)
        if not os.path.exists(p):
            raise RuntimeError("no local GTDB index; run 'TGH_GTDB.py local' (GUI: Download / update) first")
        self.con = sqlite3.connect(p)
        self.con.row_factory = sqlite3.Row
        self.version = self.con.execute("SELECT value FROM info WHERE key='version'").fetchone()[0]
        self.rep_mode = rep_mode           # 'name' (nomenclatural type) or 'quality'
        self.recs = {}

    # ---- helpers
    def _genomes(self, rank, name):
        cur = self.con.execute('SELECT * FROM genomes WHERE "%s" = ? COLLATE NOCASE' % rank, (name,))
        return [dict(r) for r in cur]

    @staticmethod
    def key(rank, name):
        return "gt:%s:%s" % (rank, name)

    def _lineage(self, g, upto):
        lin = {}
        for r in TAX_RANKS:
            lin[r] = g[r]
            if r == upto:
                break
        return lin

    def taxon_record(self, rank, name):
        gs = self._genomes(rank, name)
        if not gs:
            raise IOError("%s %s not in the GTDB index" % (rank, name))
        name = gs[0][rank]                 # spelling as in GTDB
        rec = {"key": self.key(rank, name), "rank": rank, "name": name, "source": "gtdb",
               "url": "https://gtdb.ecogenomic.org/tree?r=%s__%s" % (CODE[rank], name.replace(" ", "%20")),
               "n_genomes": len(gs), "children": [], "synonyms": [],
               "n_type_genomes": sum(1 for g in gs if is_type(g)),
               "n_species": len({g["species"] for g in gs})}
        lin = self._lineage(gs[0], rank)
        rec["lineage"] = lin
        rec["lineage_keys"] = {r: self.key(r, v) for r, v in lin.items()}
        i = TAX_RANKS.index(rank)
        if i > 0:
            pr = TAX_RANKS[i - 1]
            rec["parent"], rec["parent_key"] = lin[pr], self.key(pr, lin[pr])
        if rank == "species":
            rep = next((g for g in gs if is_rep(g)), None) or best_genome(gs)
            rec["genome"] = genome_fields(rep)
            rec["type_genomes"] = [g["accession"] for g in gs if is_type(g)]
            rec["type_strains"] = sorted({s for g in gs if is_type(g) for s in split_strains(g.get("strain"))})
            cl = self.con.execute("SELECT * FROM clusters WHERE species = ?", (name,)).fetchone()
            if cl:
                rec["ani_radius"] = cl["ani_radius"]
            cols = [c[1] for c in self.con.execute("PRAGMA table_info(synonyms)")]
            kind = "kind" if "kind" in cols else "''"          # index built by an older TG-hunter
            rec["gtdb_synonyms"] = ["%s (%s)" % (r[0], r[1]) if r[1] else r[0] for r in self.con.execute(
                "SELECT synonym, %s FROM synonyms WHERE species = ?" % kind, (name,))]
            rec["children"] = [{"key": "gg:" + g["accession"], "name": g["accession"]}
                               for g in sorted(gs, key=lambda g: (not is_rep(g), not is_type(g), g["accession"]))]
        else:
            nxt = TAX_RANKS[i + 1]
            names = sorted({g[nxt] for g in gs if g[nxt]}, key=str.lower)
            rec["children"] = [{"key": self.key(nxt, n), "name": n} for n in names]
        return rec

    def genome_record(self, acc, parent=None):
        r = self.con.execute("SELECT * FROM genomes WHERE accession = ?", (acc,)).fetchone()
        if r is None:
            raise IOError("genome %s not in the GTDB index" % acc)
        g = dict(r)
        rec = {"key": "gg:" + acc, "rank": "genome", "name": strip_db(acc), "source": "gtdb",
               "url": "https://gtdb.ecogenomic.org/genome?gid=" + strip_db(acc),
               "genome": genome_fields(g), "children": [], "synonyms": [],
               "type_strains": split_strains(g.get("strain")) if is_type(g) else [],
               "strains": split_strains(g.get("strain"))}
        lin = self._lineage(g, "species")
        rec["lineage"] = dict(lin, genome=rec["name"])
        rec["lineage_keys"] = {k: self.key(k, v) for k, v in lin.items()}
        rec["parent"], rec["parent_key"] = lin["species"], self.key("species", lin["species"])
        return rec

    # ---- interface used by lpsn_core.fetch
    def get(self, key, parent=None):
        if key in self.recs:
            return self.recs[key]
        if key.startswith("gg:"):
            rec = self.genome_record(key[3:], parent)
        else:
            _, rank, name = key.split(":", 2)
            rec = self.taxon_record(rank, name)
        self.recs[key] = rec
        return rec

    def children(self, rec):
        out = []
        for c in rec.get("children", []):
            out.append((c["key"], "genome" if c["key"].startswith("gg:") else c["key"].split(":", 2)[1]))
        return out

    def find(self, text, fuzzy=False, rank=None):
        """[(rank, name)] of the taxa matching a name, case-insensitive. The rank comes from the prefix
        (g__Bacillus), or rank=, else all ranks are searched. GTDB suffixes are ignored unless given:
        Bacillus finds Bacillus, Bacillus_A ...; Bacillus_A only that genus. fuzzy: every name that contains
        the text. '*' and '?' are wildcards."""
        t = text.strip()
        m = re.match(r"^([dpcofgs])__(.+)$", t)
        if m:
            rank, t = PREFIX[m.group(1)], m.group(2).strip()
        ranks = [rank] if rank else TAX_RANKS
        hits = []
        for r in ranks:
            col = '"%s"' % r
            if fuzzy or "*" in t or "?" in t:
                q = t if ("*" in t or "?" in t) else "*%s*" % t
                like = q.replace("%", r"\%").replace("_", r"\_").replace("*", "%").replace("?", "_")
                rows = self.con.execute("SELECT DISTINCT %s FROM genomes WHERE %s LIKE ? ESCAPE '\\'" % (col, col),
                                        (like,)).fetchall()
                pat = re.compile("^" + re.escape(q.lower()).replace(r"\*", ".*").replace(r"\?", ".") + "$")
                names = [x[0] for x in rows if x[0] and pat.match(x[0].lower())]
            else:
                first = re.sub(r"_[A-Z]+\b", "", t.split()[0]) if t.split() else t
                rows = self.con.execute("SELECT DISTINCT %s FROM genomes WHERE %s LIKE ?" % (col, col),
                                        (first.replace("%", "") + "%",)).fetchall()    # exact filter below
                if re.search(r"_[A-Za-z]+\b", t):         # suffix given: this name only
                    names = [x[0] for x in rows if x[0] and x[0].lower() == t.lower()]
                else:
                    want = norm_name(t)
                    names = [x[0] for x in rows if x[0] and norm_name(x[0]) == want]
            hits += [(r, n) for n in sorted(set(names), key=str.lower)]
        return hits

    def resolve_all(self, text, fuzzy=False, rank=None):
        """Keys of all taxa matching the input (name, with or without prefix, or genome accession)."""
        t = text.strip()
        m = re.fullmatch(r"(?:GB_|RS_)?(GC[AF]_\d+\.\d+)", t)
        if m:
            row = self.con.execute("SELECT species FROM genomes WHERE accession LIKE ?",
                                   ("%" + m.group(1),)).fetchone()
            if not row:
                raise ValueError("genome %s not in GTDB release %s" % (t, self.version))
            return [self.key("species", row[0])]
        hits = self.find(t, fuzzy, rank)
        if not hits:
            raise ValueError("'%s' not found in GTDB release %s" % (text, self.version))
        ranks = sorted({r for r, _ in hits}, key=TAX_RANKS.index)
        if len(ranks) > 1:
            raise ValueError("'%s' is found at several ranks (%s); add the rank prefix, e.g. %s__%s"
                             % (text, ", ".join(ranks), CODE[ranks[0]], t))
        return [self.key(r, n) for r, n in hits]

    def resolve_fuzzy(self, text, rank):
        hits = self.find(text, True, rank)
        return [self.key(r, n) for r, n in hits]

    def resolve(self, text, rank_hint=None):
        if text.startswith("gt:"):
            return text
        keys = self.resolve_all(text)
        if len(keys) > 1:
            raise ValueError("'%s' matches several taxa: %s" % (text, ", ".join(k.split(":", 2)[2] for k in keys)))
        return keys[0]

    def ancestor(self, rec, rank):
        return rec.get("lineage_keys", {}).get(rank)

    def finish(self, nodes):
        """Representative type species and its genome for every taxon above species."""
        for n in nodes:
            if n.get("error") or not above(n["rank"], "species") or n["rank"] == "genome":
                continue
            g = self.representative(n["rank"], n["name"])
            if g:
                n["rep_species"] = g["species"]
                n["rep_genome"] = genome_fields(g)
                n["rep_type_strains"] = split_strains(g.get("strain")) if is_type(g) else []
                n["rep_how"] = g.get("_how", "")

    def representative(self, rank, name):
        gs = self._genomes(rank, name)
        if not gs:
            return None
        if self.rep_mode == "name":
            genus = None
            if rank == "genus":
                genus = name
            else:
                genus = type_genus_by_name(name, {g["genus"] for g in gs})
            if genus:
                ts = [g for g in gs if g["genus"].lower() == genus.lower() and
                      str(g.get("type_species_of_genus", "")).lower() in ("t", "true", "1")]
                pick = [g for g in ts if is_rep(g)] or [g for g in ts if is_type(g)] or ts
                if pick:
                    g = best_genome(pick)
                    g["_how"] = "type species of %s" % genus
                    return g
        g = best_genome(gs)
        if g:
            g["_how"] = "highest quality"
        return g

    def stats(self):
        return "GTDB release %s (local index)" % self.version


def type_genus_by_name(name, genera):
    """Type genus of a higher taxon from its name (ICNP / SeqCode endings: stem of the type genus +
    -aceae, -ales, -ia, -ota, -ati ...). Returns the genus, or None."""
    n = re.sub(r"_[A-Z]+$", "", name).lower()
    stem = None
    for suf in ("aceae", "ales", "ota", "ati", "ia", "ae"):
        if n.endswith(suf):
            stem = n[: -len(suf)]
            break
    if not stem:
        return None
    best = None
    for g in genera:
        gl = re.sub(r"_[a-z]+$", "", g.lower())
        if gl.startswith(stem) and (best is None or len(g) < len(best)):
            best = g
    # prefer the genus without suffix (Bacillus rather than Bacillus_A)
    if best:
        plain = [g for g in genera if g.lower() == re.sub(r"_[A-Z]+$", "", best).lower()]
        best = plain[0] if plain else best
    return best


def norm_name(n):
    """Name without GTDB suffixes, lower case: 'Bacillus_A cereus_B' -> 'bacillus cereus'."""
    return re.sub(r"_[A-Z]+\b", "", n or "").lower().strip()


def strip_db(acc):
    return re.sub(r"^(GB|RS)_", "", acc or "")


def split_strains(s):
    return [x.strip() for x in re.split(r"[;,]", s or "") if x.strip() and x.strip().lower() != "none"]


def genome_fields(g):
    if not g:
        return {}
    d = {"accession": strip_db(g.get("accession")), "kind": genome_kind(g),
         "is_rep": "yes" if is_rep(g) else "", "type_material": g.get("type_designation", ""),
         "ncbi_name": g.get("ncbi_organism_name", ""), "strain": g.get("strain", ""),
         "assembly_level": g.get("assembly_level", ""), "refseq_category": g.get("refseq_category", ""),
         "biosample": g.get("biosample", ""), "quality": round(quality(g), 2)}
    for k in ("completeness", "contamination", "genome_size", "gc", "contigs", "n50", "ssu_count", "trna_count"):
        if g.get(k) is not None:
            v = g[k]
            d[k] = int(v) if k in ("genome_size", "contigs", "n50", "ssu_count", "trna_count") else round(v, 2)
    return d


# ====================================================================== columns and categories
def _g(n, k):
    g = n.get("genome") if n.get("rank") in ("species", "genome") else n.get("rep_genome")
    return (g or {}).get(k, "")


def _type_strains(n):
    if n.get("rank") in ("species", "genome"):
        return "; ".join(n.get("type_strains", []))
    return "; ".join(n.get("rep_type_strains", []))


COLUMNS = [
    ("type_species", "Representative species", lambda n: n.get("rep_species", ""), True),
    ("rep_how", "Representative chosen by", lambda n: n.get("rep_how", ""), False),
    ("accession", "Genome accession", lambda n: _g(n, "accession"), True),
    ("is_rep", "GTDB representative", lambda n: _g(n, "is_rep"), True),
    ("type_material", "Type material", lambda n: _g(n, "type_material"), True),
    ("type_strains", "Type strains", _type_strains, True),
    ("ncbi_name", "NCBI name", lambda n: _g(n, "ncbi_name"), True),
    ("strain", "Strain", lambda n: _g(n, "strain"), False),
    ("kind", "Genome kind", lambda n: _g(n, "kind"), True),
    ("completeness", "Completeness (%)", lambda n: _g(n, "completeness"), True),
    ("contamination", "Contamination (%)", lambda n: _g(n, "contamination"), True),
    ("genome_size", "Genome size (bp)", lambda n: _g(n, "genome_size"), True),
    ("gc", "GC (%)", lambda n: _g(n, "gc"), True),
    ("contigs", "Contigs", lambda n: _g(n, "contigs"), True),
    ("n50", "N50", lambda n: _g(n, "n50"), True),
    ("assembly_level", "Assembly level", lambda n: _g(n, "assembly_level"), True),
    ("quality", "Quality (compl. - 5 x cont.)", lambda n: _g(n, "quality"), False),
    ("ssu_count", "16S rRNA genes", lambda n: _g(n, "ssu_count"), False),
    ("refseq_category", "RefSeq category", lambda n: _g(n, "refseq_category"), False),
    ("biosample", "BioSample", lambda n: _g(n, "biosample"), False),
    ("n_genomes", "Genomes", lambda n: n.get("n_genomes", "") if n.get("rank") != "genome" else "", True),
    ("n_type_genomes", "Type-strain genomes", lambda n: n.get("n_type_genomes", "") if n.get("rank") != "genome" else "", False),
    ("type_genomes", "Type-strain genome list", lambda n: "; ".join(strip_db(a) for a in n.get("type_genomes", [])), False),
    ("ani_radius", "ANI radius", lambda n: n.get("ani_radius", "") or "", False),
    ("gtdb_synonyms", "GTDB synonyms", lambda n: "; ".join(n.get("gtdb_synonyms", [])), False),
    ("flag", "Quality check", lambda n: n.get("flag", ""), True),
    ("gtdb_link", "GTDB link", lambda n: n.get("url", ""), False),
    ("note", "Note", lambda n: n.get("error", ""), False),
]

NOM_CATS = ["latin", "placeholder"]
TAX_CATS = ["type", "rep", "other"]


def is_placeholder(name):
    """GTDB names without a Latin form (UBA1234, JAABCD01, '4572-55' ...)."""
    words = re.sub(r"_[A-Z]+\b", "", name or "").split()
    return any(re.search(r"\d", w) or not re.match(r"^[A-Za-z]+$", w) for w in words) or not words


def nom_category(s, node=None):
    if node is None or node.get("rank") == "genome":
        return set(NOM_CATS)
    return "placeholder" if is_placeholder(node.get("name")) else "latin"


def tax_category(s, node=None):
    if node is None or node.get("rank") != "genome":
        return set(TAX_CATS)
    g = node.get("genome", {})
    c = set()
    if (g.get("type_material") or "").lower().startswith("type strain"):
        c.add("type")
    if g.get("is_rep"):
        c.add("rep")
    return c or {"other"}


def quality_filter(min_completeness=None, max_contamination=None, levels=None, kinds=None):
    """keep() function for lpsn_core.select: applies to genome rows only."""
    levels = {x.lower() for x in levels} if levels else None
    kinds = {x.lower() for x in kinds} if kinds else None

    def keep(n):
        if n.get("rank") != "genome":
            return True
        g = n.get("genome", {})
        if min_completeness is not None and (g.get("completeness") or 0) < min_completeness:
            return False
        if max_contamination is not None and (g.get("contamination") or 0) > max_contamination:
            return False
        if levels and (g.get("assembly_level") or "").lower() not in levels:
            return False
        if kinds and (g.get("kind") or "").lower() not in kinds:
            return False
        return True
    return keep


GTDB = core.Profile("GTDB", COLUMNS, NOM_CATS, TAX_CATS, nom_category, tax_category)
ASSEMBLY_LEVELS = ["Complete Genome", "Chromosome", "Scaffold", "Contig"]
KINDS = ["isolate", "MAG", "SAG"]


def _describe(fn, *args):
    """Write DESCRIPTION.md (never fails the main task)."""
    try:
        from . import describe
        getattr(describe, fn)(*args)
    except Exception as e:  # pragma: no cover
        log("  (description not written: %s)" % e)
