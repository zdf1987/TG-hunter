"""Identification module (round 1): 16S rRNA genes of new genomes / 16S rRNA gene sequences against the 16S libraries.

Input units: a genome FASTA (16S extracted), a 16S FASTA record, or a line "name <tab|,|:> identity" (genome
accession, Latin name or GTDB placeholder + 16S identity of the closest relative; no search, conclusion only).
Outputs go to data/results/Identification/<prefix>/ as <prefix>_NN_<keyword>.<ext>; NN runs over the whole
analysis (round 2 continues the numbering). The state of an analysis is kept in <prefix>_analysis.json."""
import csv
import glob
import datetime
import gzip
import json
import os
import re
import shutil
import subprocess
import tempfile
import time

from .common import NO_WINDOW, db_dir, res_dir, log, write_json, read_json
from . import ssu16s

GENOME_MIN = 500000            # FASTA with more bases is a genome
MIN_16S = 400
KEEP_HITS = 100                # hits kept per query and library (overlap)
SHOW_HITS = 30                 # hits shown in the results table
MIN_COVERAGE = 80.0            # hits with lower coverage are not used for conclusions
THRESHOLDS = [("species", 98.65), ("genus", 94.5), ("family", 86.5), ("order", 82.0), ("class", 78.5),
              ("phylum", 75.0)]
SAME_SPECIES = 99.8
OVERLAP_LEVELS = (100, 75, 50, 25)
BLAST_FIELDS = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"


# ====================================================================== input
def open_text(path):
    return gzip.open(path, "rt", errors="replace") if path.endswith(".gz") else open(path, errors="replace")


def read_fasta(path_or_text, is_text=False):
    out, head, seq = [], None, []
    lines = path_or_text.splitlines() if is_text else open_text(path_or_text)
    for line in lines:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if head is not None:
                out.append((head, "".join(seq)))
            head, seq = line[1:].strip(), []
        elif head is not None:
            seq.append(re.sub(r"[^A-Za-z]", "", line).upper().replace("U", "T"))
    if head is not None:
        out.append((head, "".join(seq)))
    if not is_text:
        lines.close()
    return out


_NAME_LINE = re.compile(r"^\s*(.+?)\s*(?:\t|,|:|;)\s*([0-9]+(?:\.[0-9]+)?)\s*%?\s*$")
_ACC_LINE = re.compile(r"^\s*(GC[AF]_\d{9}(?:\.\d+)?)\s*[,;:\t]?\s*$")
# nucleotide accessions (16S records, contigs ...): NR_025863.1, AB680284, MN908947.3, JAABCD010000001
NUC_ACC = r"(?:[A-Z]{2}_\d{6,9}|[A-Z]\d{5}|[A-Z]{2}\d{6,8}|[A-Z]{4,6}\d{8,10})(?:\.\d+)?"
_NUC_LINE = re.compile(r"^\s*(%s)\s*[,;:\t]?\s*$" % NUC_ACC)
EUTILS = os.environ.get("TGH_EUTILS", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/")


def parse_name_lines(text, source):
    """'name, identity' -> name unit (no 16S); a genome accession alone -> accession unit (the genome is
    downloaded and handled like a genome file)."""
    units, bad = [], []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        a = _ACC_LINE.match(line)
        if a:
            units.append({"id": a.group(1), "kind": "accession", "source": source, "accession": a.group(1)})
            continue
        a = _NUC_LINE.match(line)
        if a:
            units.append({"id": a.group(1), "kind": "nucleotide", "source": source, "accession": a.group(1)})
            continue
        m = _NAME_LINE.match(line)
        if not m or not 50 <= float(m.group(2)) <= 100:
            bad.append(line.strip())
            continue
        units.append({"id": m.group(1).strip(), "kind": "name", "source": source,
                      "name": m.group(1).strip(), "identity": float(m.group(2))})
    return units, bad


def safe(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_")[:60] or "query"


def stem(path):
    b = os.path.basename(path)
    return re.sub(r"\.(fna|fasta|fa|fas|fsa|seq|txt|tsv|csv|gz)$", "", re.sub(r"\.gz$", "", b), flags=re.I)


def parse_inputs(files=(), texts=()):
    """-> units, problems. A unit: {id, kind: genome|16S|name|accession|nucleotide, source, ...}.
    Lines of a text that are paths of existing files are read as files."""
    units, problems = [], []
    files = list(files)
    clean = []
    fasta_ext = re.compile(r"\.(fna|fa|fasta|fas|fsa|ffn|seq)(\.gz)?$", re.I)

    def expand(p):
        """A folder stands for the FASTA files in it (not in subfolders)."""
        if os.path.isdir(p):
            return [os.path.join(p, f) for f in sorted(os.listdir(p))
                    if fasta_ext.search(f) and os.path.isfile(os.path.join(p, f))]
        return [p]
    files = [x for p in files for x in expand(p)]
    for text in texts:
        keep = []
        for ln in text.splitlines():
            p = ln.strip().strip('"')
            if p and not p.startswith(">") and (os.sep in p or "/" in p) and os.path.exists(p):
                files += expand(p)
            else:
                keep.append(ln)
        if "\n".join(keep).strip():
            clean.append("\n".join(keep))
    texts = clean

    def from_fasta(recs, source, label):
        total = sum(len(s) for _, s in recs)
        if total >= GENOME_MIN:
            units.append({"id": label, "kind": "genome", "source": source, "contigs": recs, "length": total})
        else:
            for head, seq in recs:
                rid = head.split()[0] if head else "seq"
                units.append({"id": rid if len(recs) > 1 else label, "kind": "16S", "source": source,
                              "seqs": [(rid, seq)], "description": head})
    for path in files:
        with open_text(path) as f:
            first = f.read(4096).lstrip()
        if first.startswith(">"):
            from_fasta(read_fasta(path), path, stem(path))
        else:
            with open_text(path) as f:
                u, bad = parse_name_lines(f.read(), path)
            units += u
            problems += ["%s: cannot read line '%s'" % (os.path.basename(path), b) for b in bad]
    for i, text in enumerate(texts, 1):
        # pasted text may mix FASTA records with 'name, identity' lines and accessions
        entries = [ln for ln in text.splitlines() if _NAME_LINE.match(ln) or _ACC_LINE.match(ln) or
                   _NUC_LINE.match(ln)]
        if entries and any(ln.startswith(">") for ln in text.splitlines()):
            text = "\n".join(ln for ln in text.splitlines() if ln not in entries)
            u, bad = parse_name_lines("\n".join(entries), "input")
            units += u
        if text.lstrip().startswith(">"):
            recs = read_fasta(text, is_text=True)
            from_fasta(recs, "input", recs[0][0].split()[0] if len(recs) == 1 else "input%d" % i)
        else:
            u, bad = parse_name_lines(text, "input")
            units += u
            problems += ["cannot read line '%s'" % b for b in bad]
    seen = {}
    for u in units:
        base = safe(u["id"])
        n = seen.get(base, 0)
        seen[base] = n + 1
        u["id"] = base if n == 0 else "%s-%d" % (base, n)
    return units, problems


def make_prefix(units, base_dir):
    if len(units) == 1:
        p = safe(units[0]["id"])
    else:
        p = "job_%dtaxa_%s" % (len(units), datetime.date.today().strftime("%Y%m%d"))
    cand, k = p, 0
    while os.path.exists(os.path.join(base_dir, cand)):
        k += 1
        cand = "%s-%d" % (p, k)
    return cand


# ====================================================================== analysis state and file naming
class Analysis:
    def __init__(self, folder, state):
        self.folder, self.state = folder, state

    @classmethod
    def new(cls, datadir, units, libraries):
        base = res_dir(datadir, "Identification")
        os.makedirs(base, exist_ok=True)
        prefix = make_prefix(units, base)
        folder = os.path.join(base, prefix)
        os.makedirs(folder)
        st = {"prefix": prefix, "created": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "counter": 0,
              "files": [], "libraries": libraries, "units": [], "round": 0}
        return cls(folder, st)

    @classmethod
    def load(cls, path):
        if os.path.isdir(path):
            js = [f for f in os.listdir(path) if f.endswith("_analysis.json")]
            if not js:
                raise RuntimeError("%s: no analysis found" % path)
            path = os.path.join(path, js[0])
        return cls(os.path.dirname(path), read_json(path))

    def path(self, keyword, ext):
        self.state["counter"] += 1
        fn = "%s_%02d_%s.%s" % (self.state["prefix"], self.state["counter"], keyword, ext)
        self.state["files"].append({"no": self.state["counter"], "file": fn, "keyword": keyword})
        return os.path.join(self.folder, fn)

    def path_keep(self, keyword, ext):
        """Like path(), but the file of this keyword is reused (one file per analysis)."""
        for f in self.state["files"]:
            if f["keyword"] == keyword and f["file"].endswith("." + ext):
                return os.path.join(self.folder, f["file"])
        return self.path(keyword, ext)

    def save(self):
        write_json(os.path.join(self.folder, "%s_analysis.json" % self.state["prefix"]), self.state)


def list_analyses(datadir):
    base = res_dir(datadir, "Identification")
    if not os.path.isdir(base):
        return []
    return [os.path.join(base, d) for d in sorted(os.listdir(base))
            if os.path.exists(os.path.join(base, d, "%s_analysis.json" % d))]


# ====================================================================== libraries
def library_info(folder):
    m = ssu16s.manifest(folder)
    return {"folder": folder, "source": m.get("source"), "version": m.get("version"),
            "label": "%s %s" % (m.get("source"), m.get("version")), "count": m.get("count")}


def load_index(folder):
    idx = {}
    with open(os.path.join(folder, "16S_index.tsv"), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            idx[r["id"]] = r
    return idx


def ensure_blastdb(folder, blast_bin=None, progress=log):
    if any(os.path.exists(os.path.join(folder, "16S" + ext)) for ext in (".nsq", ".nal", ".00.nsq")):
        return
    mk = need_tool("makeblastdb", blast_bin)
    progress("Making the BLAST database of %s ..." % folder)
    run([mk, "-in", os.path.join(folder, "16S.fna"), "-dbtype", "nucl", "-out", os.path.join(folder, "16S"),
         "-parse_seqids"])
    m = ssu16s.manifest(folder)
    m["blast"] = True
    write_json(os.path.join(folder, "manifest.json"), m)


def need_tool(name, blast_bin=None):
    p = ssu16s.find_tool(name, blast_bin)
    if not p:
        raise RuntimeError("%s (BLAST+) not found; install BLAST+ or give its folder with --blast-bin" % name)
    return p


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True, **NO_WINDOW)
    if r.returncode != 0:
        raise RuntimeError("%s failed: %s" % (os.path.basename(cmd[0]), (r.stderr or r.stdout)[-800:]))
    return r.stdout


def phylum_of(taxonomy):
    m = re.search(r"p__([^;]+)", taxonomy or "")
    if m:
        return m.group(1)
    parts = [p.strip() for p in (taxonomy or "").split(";") if p.strip()]
    for p in parts[1:]:
        if p.endswith("ota"):
            return p
    return parts[1] if len(parts) > 1 else ""


def panel(libraries, cache_dir, progress=log):
    """Reference 16S panel for locating 16S genes in genomes: the longest sequence of each phylum."""
    os.makedirs(cache_dir, exist_ok=True)
    key = json.dumps([(lib, ssu16s.manifest(lib).get("date")) for lib in sorted(libraries)])
    fna, kf = os.path.join(cache_dir, "panel_16S.fna"), os.path.join(cache_dir, "panel_16S.json")
    try:
        if read_json(kf)["key"] == key and os.path.exists(fna):
            return fna
    except Exception:
        pass
    best = {}
    for lib in libraries:
        for r in load_index(lib).values():
            ph = phylum_of(r.get("taxonomy"))
            ln = int(r.get("length") or 0)
            if ph and 1300 <= ln <= 1700 and (ph not in best or ln > best[ph][0]):
                best[ph] = (ln, lib, r["id"])
    want = {}
    for ph, (ln, lib, rid) in best.items():
        want.setdefault(lib, {})[rid] = ph
    with open(fna, "w") as out:
        for lib, ids in want.items():
            for head, seq in read_fasta(os.path.join(lib, "16S.fna")):
                rid = head.split()[0]
                if rid in ids:
                    out.write(">%s_%s\n%s\n" % (safe(ids[rid]), rid, seq))
    write_json(kf, {"key": key, "phyla": len(best)})
    progress("16S panel for genomes: %d phyla" % len(best))
    return fna


# ====================================================================== 16S from genomes
def revcomp(s):
    return s.translate(str.maketrans("ACGTRYKMBVDHN", "TGCAYRMKVBHDN"))[::-1]


def extract_16s(unit, panel_fna, work, blast_bin=None, threads=2):
    """16S genes of a genome: regions hit by the panel (blastn), merged, >= MIN_16S bp."""
    gdir = os.path.join(work, "genome_" + unit["id"])
    os.makedirs(gdir, exist_ok=True)
    gfa = os.path.join(gdir, "genome.fna")
    names = {}
    with open(gfa, "w") as f:
        for i, (head, seq) in enumerate(unit["contigs"], 1):
            cid = "c%d" % i
            names[cid] = (head.split()[0] if head else cid, seq)
            f.write(">%s\n%s\n" % (cid, seq))
    run([need_tool("makeblastdb", blast_bin), "-in", gfa, "-dbtype", "nucl", "-out", os.path.join(gdir, "g")])
    out = run([need_tool("blastn", blast_bin), "-task", "blastn", "-query", panel_fna,
               "-db", os.path.join(gdir, "g"), "-evalue", "1e-20", "-outfmt", "6 sseqid sstart send length",
               "-max_target_seqs", "50", "-num_threads", str(threads)])
    regions = {}
    for line in out.splitlines():
        sid, s, e, ln = line.split("\t")
        if int(ln) < 100:
            continue
        s, e = int(s), int(e)
        strand = "+" if s <= e else "-"
        regions.setdefault((sid, strand), []).append((min(s, e), max(s, e)))
    found = []
    for (sid, strand), iv in regions.items():
        iv.sort()
        cur = None
        for a, b in iv:
            if cur and a <= cur[1] + 50:
                cur[1] = max(cur[1], b)
            else:
                if cur:
                    found.append((sid, strand, cur[0], cur[1]))
                cur = [a, b]
        if cur:
            found.append((sid, strand, cur[0], cur[1]))
    seqs = []
    for sid, strand, a, b in sorted(found, key=lambda x: -(x[3] - x[2])):
        if b - a + 1 < MIN_16S or b - a + 1 > 2500:
            continue
        contig, cseq = names[sid]
        s = cseq[a - 1:b]
        if strand == "-":
            s = revcomp(s)
        seqs.append(("%s_16S_%d" % (unit["id"], len(seqs) + 1), s, "%s:%d-%d(%s)" % (contig, a, b, strand)))
    shutil.rmtree(gdir, ignore_errors=True)
    return seqs


# ====================================================================== BLAST against the libraries
def blast_library(queries_fna, lib, blast_bin=None, threads=2, task="megablast"):
    out = run([need_tool("blastn", blast_bin), "-task", task, "-query", queries_fna,
               "-db", os.path.join(lib, "16S"), "-outfmt", "6 " + BLAST_FIELDS, "-max_target_seqs", "500",
               "-max_hsps", "1", "-evalue", "1e-10", "-num_threads", str(threads)])
    hits = {}
    for line in out.splitlines():
        f = line.split("\t")
        d = dict(zip(BLAST_FIELDS.split(), f))
        sid = re.sub(r"^(ref|gb|emb|dbj|lcl)\|", "", d["sseqid"]).rstrip("|")
        d["sseqid"] = sid
        hits.setdefault(d["qseqid"], []).append(d)
    return out, hits


def is_placeholder(species):
    w = (species or "").split()
    return len(w) >= 2 and (re.match(r"^sp\d", w[1]) is not None or "_" in w[0] or "_" in w[1])


def hit_label(r):
    """Name shown for a library entry. Entries without a species name (LTPlus: 'uncultured bacterium',
    'metagenome' ...) are shown by their kind and the lowest named taxon of their classification, e.g.
    'uncultured (Opitutaceae)'."""
    if r.get("species"):
        return r["species"]
    taxa = [t.strip() for t in re.split(r"[;/]", r.get("taxonomy") or "") if t.strip()]
    taxa = [re.sub(r"~\d+$", "", t) for t in taxa]
    taxa = [t for t in taxa if t.lower() not in ("noname", "unclassified", "unknown", "incertae sedis", "na")
            and not re.match(r"^[a-z]__$", t)]
    kind = "uncultured" if re.search(r"uncultured|environmental|metagenome", r.get("reason") or "", re.I) \
        else "unnamed"
    # the library's own description (newer libraries), without clone / isolate numbers
    own = re.split(r"\s+(clone|isolate|strain|str\.|partial|16S)\b", (r.get("name") or "").strip(), 1)[0].strip()
    kind = own or kind
    taxon = re.sub(r"^[a-z]__", "", taxa[-1]) if taxa else ""
    return "%s (%s)" % (kind, taxon) if taxon and taxon.lower() not in kind.lower() else kind


def rank_hits(raw, index, lib_label):
    out = []
    for d in raw:
        r = index.get(d["sseqid"], {})
        ln = int(d["length"])
        cov = 100.0 * ln / max(1, min(int(d["qlen"]), int(d["slen"])))
        out.append({"id": d["sseqid"], "species": r.get("species", ""), "label": hit_label(r),
                    "type": r.get("type") == "type",
                    "identity": float(d["pident"]), "coverage": min(100.0, cov), "bitscore": float(d["bitscore"]),
                    "accession": r.get("genome") or d["sseqid"], "taxonomy": r.get("taxonomy", ""),
                    "strain": r.get("strain", ""), "library": lib_label,
                    "placeholder": is_placeholder(r.get("species", ""))})
    out.sort(key=lambda h: (h["coverage"] >= MIN_COVERAGE, h["identity"], h["bitscore"]), reverse=True)
    return out[:KEEP_HITS]


# ====================================================================== conclusions
def level_of(identity):
    for rank, t in THRESHOLDS:
        if identity >= t:
            return rank
    return "domain"


def standing(h):
    """Hit of a species with a standing (non-placeholder) name: NCBI type material or a GTDB species with a
    Latin name (not GTDB-split, not spXXXX)."""
    return h["species"] and not h["placeholder"] and (h["type"] or h["library"].startswith("GTDB"))


CONCLUSIONS = {
    "same": ("probably belongs to {sp}; confirm with ANI",
             "大概率属于 {sp}；建议用 ANI 确认"),
    "likely": ("possibly belongs to {sp}; ANI is needed",
               "可能属于 {sp}；需要 ANI 确认"),
    "newsp": ("an undescribed species (closest: {sp}); determine its position and relatives by phylogenetic analysis",
              "未描述的新种（最近：{sp}）；通过系统发育分析确定分类位置和近缘种"),
    "newgen": ("possibly a new genus (closest: {sp}); phylogenetic analysis recommended",
               "可能属于新属（最近：{sp}）；建议通过系统发育分析确定"),
    "none": ("no hit with sufficient coverage", "没有覆盖度足够的匹配"),
    "noname": ("no species with a standing name given", "未给出有正式名称的种"),
}
RANK_ZH = {"species": "种", "genus": "属", "family": "科", "order": "目", "class": "纲", "phylum": "门",
           "domain": "域"}


def conclude(best_id, best_sp, ph=None):
    """best_id: identity to the closest species with a standing name; ph = (placeholder name, identity)."""
    if best_id is None:
        key = "none"
    elif best_id >= SAME_SPECIES:
        key = "same"
    elif best_id >= THRESHOLDS[0][1]:
        key = "likely"
    elif best_id >= THRESHOLDS[1][1]:
        key = "newsp"
    else:
        key = "newgen"
    en, zh = (t.format(sp=best_sp or "-") for t in CONCLUSIONS[key])
    if ph and ph[1] is not None and ph[1] >= THRESHOLDS[1][1]:     # placeholder within the genus thresholds
        lv = level_of(ph[1])
        if True:
            en += "; same %s as the GTDB placeholder %s (%.2f %%)" % (lv, ph[0], ph[1])
            zh += "；与 GTDB 占位种 %s（%.2f%%）属于同一%s级单元" % (ph[0], ph[1], RANK_ZH[lv])
    return key, en, zh


# ====================================================================== round 1
def round1(datadir, units, libraries, blast_bin=None, threads=2, progress=log):
    if not libraries:
        raise RuntimeError("no 16S library selected")
    libs = [library_info(lib) for lib in libraries]
    an = Analysis.new(datadir, units, libs)
    st = an.state
    progress("Analysis %s: %d input(s), libraries: %s" % (st["prefix"], len(units),
                                                           ", ".join(lib["label"] for lib in libs)))
    queries = []
    work = tempfile.mkdtemp(prefix="tgh_", dir=an.folder)
    accs = [u for u in units if u["kind"] == "accession"]
    if accs:
        fetch_accessions(datadir, accs, work, progress)
    nucs = [u for u in units if u["kind"] == "nucleotide"]
    if nucs:
        fetch_nucleotides(nucs, progress)
    seq_units = [u for u in units if u["kind"] in ("genome", "16S")]
    if seq_units:
        try:
            if any(u["kind"] == "genome" and not u.get("problem") for u in seq_units):
                pnl = panel(libraries, os.path.join(db_dir(datadir, "16S"), ".cache"), progress)
            for u in seq_units:
                if u["kind"] == "genome" and u.get("problem"):
                    continue
                if u["kind"] == "genome":
                    progress("Locating 16S genes in %s (%d bp) ..." % (u["id"], u["length"]))
                    s = extract_16s(u, pnl, work, blast_bin, threads)
                    u["copies"] = [{"id": a, "length": len(b), "location": c} for a, b, c in s]
                    if not s:
                        u["problem"] = "no 16S region of at least %d bp found" % MIN_16S
                        progress("  %s: %s" % (u["id"], u["problem"]))
                        continue
                    progress("  %d copies: %s bp" % (len(s), ", ".join(str(len(b)) for _, b, _ in s)))
                    distinct = len({b for _, b, _ in s})
                    u["distinct_copies"] = distinct
                    u["query"] = s[0][0]                       # the longest copy is used
                    queries += [(a, b, u["id"]) for a, b, _ in s]
                else:
                    rid, seq = u["seqs"][0]
                    if u.get("problem"):
                        continue
                    if len(seq) < MIN_16S:
                        u["problem"] = "sequence shorter than %d bp" % MIN_16S
                        progress("  %s: %s" % (u["id"], u["problem"]))
                        continue
                    u["query"] = u["id"]
                    queries.append((u["id"], seq, u["id"]))
            if queries:
                qf = an.path("16S_queries", "fna")
                with open(qf, "w") as f:
                    for qid, seq, uid in queries:
                        f.write(">%s %s %d bp\n%s\n" % (qid, uid, len(seq), ssu16s.wrap(seq)))
                raw_path = an.path("blast_raw", "tsv")
                hits = {}
                with open(raw_path, "w") as raw:
                    raw.write("library\t" + BLAST_FIELDS.replace(" ", "\t") + "\n")
                    for lib in libs:
                        ensure_blastdb(lib["folder"], blast_bin, progress)
                        progress("BLAST against %s ..." % lib["label"])
                        out, h = blast_library(qf, lib["folder"], blast_bin, threads)
                        low = [q for q, _, _ in queries if not h.get(q) or
                               max(float(x["pident"]) for x in h[q]) < 90]
                        if low:   # distant queries: the more sensitive blastn task
                            out2, h2 = blast_library(qf, lib["folder"], blast_bin, threads, task="blastn")
                            for q in low:
                                if q in h2:
                                    h[q] = h2[q]
                            out += out2
                        for line in out.splitlines():
                            raw.write(lib["label"] + "\t" + line + "\n")
                        idx = load_index(lib["folder"])
                        for q, lst in h.items():
                            hits.setdefault(q, {})[lib["label"]] = rank_hits(lst, idx, lib["label"])
                for u in seq_units:
                    if u.get("query"):
                        u["hits"] = hits.get(u["query"], {})
                        u["copy_hits"] = {q: hits.get(q, {}) for q, _, uid in queries if uid == u["id"]
                                          and q != u["query"]}
        finally:
            shutil.rmtree(work, ignore_errors=True)
    shutil.rmtree(work, ignore_errors=True)
    for u in units:
        u.pop("contigs", None)
        u.pop("seqs", None)
        summarize_unit(u, datadir)
    st["units"] = units
    st["round"] = 1
    write_results_csv(an.path("round1_results", "csv"), units, libs)
    mats = overlap(units, libs)
    if mats:
        write_overlap(an, mats, units)
    an.save()
    progress("Round 1 finished: %s" % an.folder)
    return an


def fetch_nucleotides(units, progress=log):
    """Nucleotide accessions (16S records ...) from NCBI (E-utilities efetch); > GENOME_MIN bp = genome."""
    import urllib.request
    import urllib.parse
    from .common import USER_AGENT
    progress("Downloading %d nucleotide record(s) from NCBI ..." % len(units))
    got = {}
    try:
        url = EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(
            {"db": "nuccore", "id": ",".join(u["accession"] for u in units), "rettype": "fasta", "retmode": "text",
             "tool": "TG-hunter"})
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": USER_AGENT}),
                                    timeout=300) as r:
            text = r.read().decode("utf-8", "replace")
        for head, seq in read_fasta(text, is_text=True):
            acc = head.split()[0]
            got[acc] = (head, seq)
            got[acc.split(".")[0]] = (head, seq)
    except Exception as e:
        progress("  NCBI E-utilities: %s" % e)
    for u in units:
        rec = got.get(u["accession"]) or got.get(u["accession"].split(".")[0])
        if not rec:
            u.update(kind="16S", seqs=[(u["id"], "")], problem="record %s could not be downloaded" % u["accession"])
            progress("  " + u["problem"])
            continue
        head, seq = rec
        if len(seq) >= GENOME_MIN:
            u.update(kind="genome", contigs=[(head, seq)], length=len(seq))
        else:
            u.update(kind="16S", seqs=[(u["id"], seq)], description=head)


def fetch_accessions(datadir, units, work, progress=log):
    """Genome accessions given alone: use a kept copy (data/databases/genomes/fasta) or download them;
    the units become genome units."""
    from . import ncbi
    todo = []
    for u in units:
        kept = os.path.join(genome_dir(datadir), "fasta", u["accession"] + ".fna.gz")
        if os.path.exists(kept):
            u.update(kind="genome", contigs=read_fasta(kept), from_accession=True)
            u["length"] = sum(len(s) for _, s in u["contigs"])
        else:
            todo.append(u)
    if todo:
        progress("Downloading %d genome(s) given by accession ..." % len(todo))
        d = os.path.join(work, "accessions")
        ncbi.download_genomes([u["accession"] for u in todo], d, progress=lambda *a: None, batch=10)
        files = {f.split(".fna")[0]: os.path.join(d, f) for f in os.listdir(d)} if os.path.isdir(d) else {}
        for u in todo:
            fp = files.get(u["accession"]) or next((v for k, v in files.items()
                                                    if k.split(".")[0] == u["accession"].split(".")[0]), None)
            if fp:
                u.update(kind="genome", contigs=read_fasta(fp), from_accession=True)
                u["length"] = sum(len(s) for _, s in u["contigs"])
                os.remove(fp)
            else:
                u["problem"] = "genome %s could not be downloaded" % u["accession"]
                u["kind"] = "genome"
                u["contigs"] = []
                u["length"] = 0
                progress("  " + u["problem"])


def summarize_unit(u, datadir):
    if u["kind"] == "name":
        sp, tax = resolve_name(u["name"], datadir)
        u["closest"] = {"species": sp, "identity": u["identity"], "library": "user", "accession":
                        u["name"] if re.match(r"GC[AF]_\d", u["name"]) else "", "taxonomy": tax}
        ph = is_placeholder(sp)
        key, en, zh = conclude(None if ph else u["identity"], sp, (sp, u["identity"]) if ph else None)
        if ph:
            u["closest_placeholder"] = "%s (%.2f %%)" % (sp, u["identity"])
            u["closest"] = None
            key = "noname"
            en = CONCLUSIONS["noname"][0] + en[len(CONCLUSIONS["none"][0]):]
            zh = CONCLUSIONS["noname"][1] + zh[len(CONCLUSIONS["none"][1]):]
    else:
        allh = [h for lst in u.get("hits", {}).values() for h in lst if h["coverage"] >= MIN_COVERAGE]
        st = sorted([h for h in allh if standing(h)], key=lambda h: (h["identity"], h["type"]), reverse=True)
        ph = sorted([h for h in allh if h["placeholder"]], key=lambda h: h["identity"], reverse=True)
        best = st[0] if st else None
        u["closest"] = best and {k: best[k] for k in ("species", "identity", "coverage", "library", "accession",
                                                     "taxonomy", "type")}
        u["closest_placeholder"] = ph[0]["species"] if ph else None
        key, en, zh = conclude(best["identity"] if best else None, best["species"] if best else None,
                               (ph[0]["species"], ph[0]["identity"]) if ph else None)
        if u.get("problem"):
            p = u["problem"]
            if "could not be downloaded" in p:
                zh = "无法下载基因组 %s" % u.get("accession", "")
            elif p.startswith("no 16S region"):
                zh = "基因组中没有找到不短于 %d bp 的 16S 区段" % MIN_16S
            else:
                zh = "序列短于 %d bp" % MIN_16S
            key, en = "none", p
    u["conclusion"] = {"key": key, "en": en, "zh": zh,
                       "level": level_of(u["closest"]["identity"]) if u.get("closest") else
                       (level_of(u["identity"]) if u["kind"] == "name" else None)}


def resolve_name(name, datadir):
    """Species name and taxonomy for a genome / 16S accession or a name (local GTDB index / NCBI database /
    16S libraries)."""
    import sqlite3
    if re.fullmatch(NUC_ACC, name):
        for lib in ssu16s.find_libraries(db_dir(datadir, "16S")):
            idx = load_index(lib)
            r = idx.get(name) or next((v for k, v in idx.items() if k.split(".")[0] == name.split(".")[0]), None)
            if r and r.get("species"):
                return r["species"], r.get("taxonomy", "")
    g = os.path.join(db_dir(datadir, "GTDB"), "gtdb.sqlite")
    if os.path.exists(g):
        con = sqlite3.connect(g)
        try:
            if re.match(r"GC[AF]_\d", name):
                base = name.split(".")[0]
                r = con.execute("SELECT species, gtdb_taxonomy FROM genomes WHERE accession LIKE ? OR "
                                "accession LIKE ? LIMIT 1", ("%" + base + ".%", "%" + base.replace("GCF", "GCA")
                                                             + ".%")).fetchone()
            else:
                r = con.execute("SELECT species, gtdb_taxonomy FROM genomes WHERE species=? OR species=? LIMIT 1",
                                (name, "s__" + name)).fetchone()
            if r:
                return re.sub(r"^s__", "", r[0]), r[1] or ""
        finally:
            con.close()
    n = os.path.join(db_dir(datadir, "NCBI"), "ncbi.sqlite")
    if re.match(r"GC[AF]_\d", name) and os.path.exists(n):
        con = sqlite3.connect(n)
        r = con.execute("SELECT organism FROM genomes WHERE accession LIKE ? LIMIT 1",
                        (name.split(".")[0] + ".%",)).fetchone()
        con.close()
        if r:
            return " ".join(r[0].split()[:2]), ""
    return name, ""


# ====================================================================== outputs
def write_results_csv(path, units, libs):
    """One block per input: the conclusion, then the top hits with the libraries side by side
    (species, coverage, identity, accession)."""
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        for u in units:
            q = next((c for c in u.get("copies", []) if c["id"] == u.get("query")), None)
            if u["kind"] == "name":
                w.writerow(["Input: %s" % u["id"], "name + identity (%.2f %%)" % u["identity"]])
            else:
                w.writerow(["Input: %s" % u["id"], u["kind"], "16S used: %s" % (u.get("query") or "-"),
                            ("%d bp" % q["length"]) if q else "",
                            ("%d 16S copies (%d distinct)" % (len(u["copies"]), u.get("distinct_copies", 0)))
                            if u.get("copies") else ""])
            c = u.get("closest") or {}
            w.writerow(["Closest (standing name)", c.get("species", ""),
                        ("identity %.2f %%" % c["identity"]) if c.get("identity") is not None else "",
                        ("coverage %.1f %%" % c["coverage"]) if c.get("coverage") is not None else "",
                        c.get("library", ""), c.get("accession", ""),
                        "level reached: %s" % (u["conclusion"].get("level") or "-"),
                        "closest GTDB placeholder: %s" % (u.get("closest_placeholder") or "-")])
            w.writerow(["Conclusion", u["conclusion"]["en"]])
            if not u.get("hits"):
                w.writerow([])
                continue
            head = ["Rank"]
            for lib in libs:
                head += ["%s species" % lib["label"], "Coverage (%)", "Identity (%)", "Accession"]
            w.writerow(head)
            for i in range(SHOW_HITS):
                row = [i + 1]
                for lib in libs:
                    lst = u["hits"].get(lib["label"], [])
                    if i < len(lst):
                        h = lst[i]
                        row += [(h.get("label") or h["species"]) + (" (T)" if h["type"] and not h["placeholder"] else ""),
                                "%.1f" % h["coverage"], "%.2f" % h["identity"], h["accession"]]
                    else:
                        row += ["", "", "", ""]
                if any(row[1:]):
                    w.writerow(row)
            w.writerow([])


def overlap(units, libs):
    """Per library: shared hits / hits of the smaller set; the value used is the highest over libraries."""
    us = [u for u in units if u.get("hits")]
    if len(us) < 2:
        return None
    ids = [u["id"] for u in us]
    # a small library (< 2 x KEEP_HITS sequences) gives every query nearly the same hits: not used
    big = [lib for lib in libs if (lib.get("count") or 0) >= 2 * KEEP_HITS] or libs
    libs = big
    mat = [[100.0 if i == j else 0.0 for j in range(len(us))] for i in range(len(us))]
    which = [["" for _ in us] for _ in us]
    for i in range(len(us)):
        for j in range(i + 1, len(us)):
            best, bl = 0.0, ""
            for lib in libs:
                a = {h["id"] for h in us[i]["hits"].get(lib["label"], [])}
                b = {h["id"] for h in us[j]["hits"].get(lib["label"], [])}
                if a and b:
                    v = 100.0 * len(a & b) / min(len(a), len(b))
                    if v > best:
                        best, bl = v, lib["label"]
            mat[i][j] = mat[j][i] = round(best, 1)
            which[i][j] = which[j][i] = bl
    return {"ids": ids, "matrix": mat, "library": which}


def overlap_pairs(mats, threshold=0):
    out = []
    ids, m = mats["ids"], mats["matrix"]
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            if m[i][j] >= threshold:
                out.append((ids[i], ids[j], m[i][j], mats["library"][i][j]))
    return sorted(out, key=lambda x: -x[2])


def write_overlap(an, mats, units):
    ids, m = mats["ids"], mats["matrix"]
    with open(an.path("overlap_matrix", "tsv"), "w") as f:
        f.write("\t" + "\t".join(ids) + "\n")
        for i, a in enumerate(ids):
            f.write(a + "\t" + "\t".join("%.1f" % v for v in m[i]) + "\n")
    with open(an.path("overlap_pairs", "tsv"), "w") as f:
        f.write("query 1\tquery 2\toverlap (%)\tlibrary\t" + "\t".join(">=%d%%" % t for t in OVERLAP_LEVELS) + "\n")
        for a, b, v, lib in overlap_pairs(mats):
            f.write("%s\t%s\t%.1f\t%s\t%s\n" % (a, b, v, lib, "\t".join("yes" if v >= t else ""
                                                                       for t in OVERLAP_LEVELS)))
    an.state["overlap"] = mats


# ====================================================================== merging (between round 1 and 2)
def merge_groups(an, pairs):
    """pairs: list of (id1, id2) to merge -> connected groups stored in the analysis."""
    parent = {u["id"]: u["id"] for u in an.state["units"]}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in pairs:
        if a not in parent or b not in parent:
            raise RuntimeError("unknown query: %s" % (a if a not in parent else b))
        parent[find(a)] = find(b)
    groups = {}
    for x in parent:
        groups.setdefault(find(x), []).append(x)
    an.state["groups"] = sorted((sorted(g) for g in groups.values()), key=lambda g: (-len(g), g))
    warn = group_warnings(an)
    with open(an.path_keep("merged_groups", "tsv"), "w") as f:
        f.write("group\tqueries\tclosest species of the inputs\tnote\n")
        for i, g in enumerate(an.state["groups"], 1):
            f.write("%d\t%s\t%s\t%s\n" % (i, ", ".join(g), "; ".join(
                "%s: %s" % (u, c) for u, c in closest_of(an, g)), warn.get(tuple(g), "")))
    an.state["group_warnings"] = {", ".join(k): v for k, v in warn.items()}
    an.save()
    return an.state["groups"]


def closest_of(an, group):
    units = {u["id"]: u for u in an.state["units"]}
    out = []
    for i in group:
        c = (units.get(i) or {}).get("closest") or {}
        out.append((i, "%s (%.2f %%)" % (c["species"], c["identity"]) if c.get("species") and c.get("identity")
                    else "-"))
    return out


def group_warnings(an):
    """Groups whose inputs have their closest standing-name species in different genera."""
    units = {u["id"]: u for u in an.state["units"]}
    out = {}
    for g in an.state.get("groups") or []:
        genera = {((units.get(i) or {}).get("closest") or {}).get("species", "").split(" ")[0] for i in g} - {""}
        if len(genera) > 1:
            out[tuple(g)] = "inputs closest to different genera (%s): check whether they belong together" % \
                ", ".join(sorted(genera))
    return out


# ====================================================================== round 2: NCBI genomes not yet in GTDB
SCOPE = [  # (lowest identity, default rank, strict rank)
    (SAME_SPECIES, "species", "genus"),
    (THRESHOLDS[0][1], "genus", "family"),
    (THRESHOLDS[1][1], "family", "order")]
DISTANT_RANKS = ("family", "order", "class", "phylum")
MAX_NEW = 100
MAX_LIST = 60000
NEW_LIB = "NCBI_new_genomes"


def scope_rank(identity, strict=False, distant=None):
    for low, rank, srank in SCOPE:
        if identity is not None and identity >= low:
            return srank if strict else rank
    return distant          # < 94.5 %: only when the user chose a rank


def ncbi_classification(api, names):
    """NCBI classification {rank: name} of the first name NCBI knows (species, then genus)."""
    for nm in names:
        if not nm:
            continue
        try:
            d = api.get("/taxonomy/taxon/%s/dataset_report" % __import__("urllib.parse").parse.quote(nm, safe=""))
        except IOError:
            continue
        for r in d.get("reports", []):
            c = (r.get("taxonomy") or {}).get("classification") or {}
            if c:
                return {k: v.get("name") for k, v in c.items() if isinstance(v, dict)}
    return {}


def gtdb_accessions(datadir):
    """Numbers of all genome accessions in the local GTDB index ('000160075' for GCF/GCA_000160075.2) and the
    newest NCBI release date in it."""
    import sqlite3
    p = os.path.join(db_dir(datadir, "GTDB"), "gtdb.sqlite")
    if not os.path.exists(p):
        return set(), None
    con = sqlite3.connect(p)
    nums, newest = set(), None
    for acc, rel in con.execute("SELECT accession, release_date FROM genomes"):
        m = re.search(r"GC[AF]_(\d+)", acc or "")
        if m:
            nums.add(m.group(1))
        if rel and (newest is None or rel > newest):
            newest = rel
    con.close()
    return nums, newest


def acc_num(acc):
    m = re.search(r"GC[AF]_(\d+)", acc or "")
    return m.group(1) if m else None


def group_units(an):
    units = {u["id"]: u for u in an.state["units"]}
    groups = an.state.get("groups") or [[u["id"]] for u in an.state["units"]]
    return [[units[i] for i in g if i in units] for g in groups]


NO_16S = "no 16S rRNA gene sequence: round 2 cannot be performed (no genome is downloaded)"


def pct_line(p, what):
    return "[%3d%%] %s" % (max(0, min(100, int(p))), what)


def round2(datadir, an, strict=False, distant=None, force=False, api_key=None, blast_bin=None, threads=2,
           progress=log, confirm=None, keep_genomes=False, only=None):
    """confirm(question) -> bool is asked for distant groups without a rank and for > MAX_NEW new genomes
    (None: skip such groups unless force)."""
    from . import ncbi
    if an.state.get("round", 0) < 1:
        raise RuntimeError("run round 1 first")
    api = ncbi.Api(api_key, progress)
    in_gtdb, gtdb_newest = gtdb_accessions(datadir)
    if not in_gtdb:
        progress("WARNING: no local GTDB index; all NCBI genomes count as new")
    libs = [lib["folder"] for lib in an.state["libraries"]]
    staging = os.path.join(db_dir(datadir, "16S"), ".staging", an.state["prefix"])
    os.makedirs(staging, exist_ok=True)
    work = tempfile.mkdtemp(prefix="tgh2_", dir=an.folder)
    results, staged, nostatus = [], {}, {}
    cache, cache_seqs = load_genome_cache(datadir)
    try:
        pnl = panel(libs, os.path.join(db_dir(datadir, "16S"), ".cache"), progress) if libs else None
        for g in group_units(an):
            if only and not any(u["id"] in only for u in g):
                continue
            res = {"members": [u["id"] for u in g], "status": "", "genomes": []}
            results.append(res)
            if not any(u.get("query") for u in g):
                res["status"] = NO_16S
                progress("%s: %s" % (", ".join(res["members"]), NO_16S))
                continue
            best = max((u for u in g if u.get("closest") or u["kind"] == "name"),
                       key=lambda u: (u.get("closest") or {}).get("identity") or u.get("identity") or 0, default=None)
            if best is None:
                res["status"] = "no result of round 1"
                continue
            c = best.get("closest") or {"species": (best.get("closest_placeholder") or "").split(" (")[0],
                                         "identity": best.get("identity")}
            ident = c.get("identity")
            rank = scope_rank(ident, strict, distant)
            res.update(closest=c.get("species"), identity=ident)
            if rank is None:
                if confirm and confirm("distant", res):
                    rank = res.get("rank")
                if rank is None:
                    res["status"] = ("identity < %.1f %%: large search with uncertain result; give a rank "
                                     "(family, order, class or phylum) to search anyway. Suggestion: search the 16S in "
                                     "NCBI nr / genome databases first, then use TG-hunter to download reference "
                                     "genomes." % THRESHOLDS[1][1])
                    progress("%s: %s" % (", ".join(res["members"]), res["status"]))
                    continue
            sp = re.sub(r"_[A-Z]+\b", "", c.get("species") or "")
            cls = ncbi_classification(api, [sp, sp.split()[0] if sp else ""])
            if not cls:
                tax = c.get("taxonomy") or ""
                cls = {k: re.sub(r"_[A-Z]+$", "", v) for k, v in
                       re.findall(r"([pcofgs])__([^;]+)", tax)}
                cls = {{"p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus",
                        "s": "species"}[k]: v for k, v in cls.items()}
            taxon = cls.get(rank)
            res.update(rank=rank, taxon=taxon, classification=cls)
            if not taxon:
                res["status"] = "the %s of %s is not known in NCBI" % (rank, sp)
                progress("%s: %s" % (", ".join(res["members"]), res["status"]))
                continue
            total = api.count([taxon], {})
            res["in_scope"] = total
            progress("%s: closest %s (%.2f %%) -> search %s %s: %d genomes in NCBI"
                     % (", ".join(res["members"]), sp, ident or 0, rank, taxon, total))
            if total > MAX_LIST:
                res["status"] = "%d genomes in %s: too many to check" % (total, taxon)
                continue
            accs = {}
            for r in api.taxon_reports([taxon], {"returned_content": "ASSM_ACC"}):
                n = acc_num(r.get("accession"))
                if n and n not in in_gtdb:
                    old = accs.get(n)
                    if old is None or r["accession"].startswith("GCF_"):
                        accs[n] = r["accession"]
            res["new"] = len(accs)
            progress("  %d genomes not in GTDB" % len(accs))
            if len(accs) > MAX_NEW and not force:
                if not (confirm and confirm("many", res)):
                    res["status"] = ("%d new genomes (> %d): large analysis with uncertain results. Suggestion: "
                                     "search the 16S in NCBI nr / genome databases first, then use TG-hunter to "
                                     "download reference genomes (or run again with --yes)." % (len(accs), MAX_NEW))
                    progress("  " + res["status"])
                    continue
            if not accs:
                res["status"] = "no NCBI genome outside GTDB in %s %s" % (rank, taxon)
                continue
            recs = {r["accession"]: ncbi.from_report(r) for r in api.accession_reports(sorted(accs.values()))}
            save_ncbi_reports(datadir, recs)      # quality etc. for page 3.0 (merging needs no network)
            for a in sorted(accs.values()):
                r = recs.get(a) or {"accession": a}
                x = {k: r.get(k) for k in ("accession", "organism", "strain", "type_material", "assembly_level",
                                           "release_date", "submitter", "mag")}
                if not x.get("mag") and re.search(r"(^|[_.\s-])bin[_.\d]|MAG\b", x.get("strain") or ""):
                    x["mag"] = "yes (bin)"
                res["genomes"].append(x)
            todo = [x for x in res["genomes"] if x["accession"] not in staged and x["accession"] not in nostatus]
            # genomes checked before: their 16S (or the lack of it) is known, no new download
            for x in list(todo):
                c = cache.get(x["accession"])
                if c and c["status"] in ("extracted", "no 16S"):
                    if c["status"] == "extracted" and c["accession"] in cache_seqs:
                        staged[x["accession"]] = (cache_seqs[c["accession"]], x, int(c["copies"] or 1))
                    else:
                        nostatus[x["accession"]] = "no 16S >= %d bp" % MIN_16S
                    todo.remove(x)
            if len(todo) < len(res["genomes"]):
                progress("  %d genomes known from earlier analyses (no new download)"
                         % (len(res["genomes"]) - len(todo)))
            if todo:
                progress("  downloading %d genomes and extracting 16S ..." % len(todo))
                gdir = os.path.join(work, "genomes")
                done_n = 0
                for i in range(0, len(todo), 10):
                    chunk = todo[i:i + 10]
                    ncbi.download_genomes([x["accession"] for x in chunk], gdir, api_key, progress=lambda *a: None,
                                          batch=10)
                    for x in chunk:
                        fp = os.path.join(gdir, x["accession"] + ".fna")
                        if not os.path.exists(fp):
                            nostatus[x["accession"]] = "download failed"
                            continue
                        unit = {"id": safe(x["accession"]), "contigs": read_fasta(fp)}
                        s = extract_16s(unit, pnl, work, blast_bin, threads)
                        if s:
                            staged[x["accession"]] = (s[0][1], x, len(s))
                        else:
                            nostatus[x["accession"]] = "no 16S >= %d bp" % MIN_16S
                        cache_genome(datadir, x, s, fp, keep_genomes, an.state["prefix"])
                    done_n += len(chunk)
                    progress(pct_line(100.0 * done_n / len(todo), "  genomes %d of %d (16S found: %d)"
                                      % (done_n, len(todo), sum(1 for y in todo[:done_n]
                                                                if y["accession"] in staged))))
            for x in res["genomes"]:
                if x["accession"] in staged:
                    x["16S_length"] = len(staged[x["accession"]][0])
                    x["16S_copies"] = staged[x["accession"]][2]
                    x["16S_status"] = "extracted"
                else:
                    x["16S_status"] = nostatus.get(x["accession"], "")
            compare(res, g, staged, work, blast_bin, threads, an)
            res["status"] = "done"
        newest = gtdb_newest
        for res in results:
            for x in res["genomes"]:
                x["newer_than_gtdb"] = bool(newest and x.get("release_date") and x["release_date"] > newest)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    if staged:
        write_staging(staging, staged, an.state["prefix"])
    for res in results:
        conclude_round2(res, an)
    if only and an.state.get("round2"):
        # keep the earlier results of the groups not run now
        done = {tuple(r["members"]) for r in results}
        results = [r for r in an.state["round2"]["results"] if tuple(r["members"]) not in done] + results
        order = {tuple(u["id"] for u in g): i for i, g in enumerate(group_units(an))}
        results.sort(key=lambda r: order.get(tuple(r["members"]), 999))
    mark_used(datadir, [x["accession"] for r in results for x in r["genomes"]
                        if x["accession"] in staged or x["accession"] in nostatus], an.state["prefix"])
    try:
        from .describe import describe_genomes
        describe_genomes(genome_dir(datadir))
    except Exception as e:  # pragma: no cover
        progress("  (description not written: %s)" % e)
    an.state["round2"] = {"results": results, "strict": strict, "distant": distant, "keep_genomes": keep_genomes,
                          "staging": staging if staged else None, "staged": len(staged),
                          "gtdb_newest": gtdb_newest}
    an.state["round"] = 2
    write_round2_csv(an.path("round2_results", "csv"), results)
    if staged:
        fn = an.path("new_genomes_16S", "fna")
        shutil.copy(os.path.join(staging, "16S.fna"), fn)
    an.save()
    return results


def compare(res, members, staged, work, blast_bin, threads, an):
    qs = []
    for u in members:
        if u.get("query"):
            for rec in read_fasta(os.path.join(an.folder, next(f["file"] for f in an.state["files"]
                                                               if f["keyword"] == "16S_queries"))):
                if rec[0].split()[0] == u["query"]:
                    qs.append((u["id"], rec[1]))
    subj = [(x["accession"], staged[x["accession"]][0]) for x in res["genomes"] if x["accession"] in staged]
    if not qs or not subj:
        return
    sf, qf = os.path.join(work, "s.fna"), os.path.join(work, "q.fna")
    with open(sf, "w") as f:
        for a, s in subj:
            f.write(">%s\n%s\n" % (a, s))
    with open(qf, "w") as f:
        for a, s in qs:
            f.write(">%s\n%s\n" % (a, s))
    out = run([need_tool("blastn", blast_bin), "-task", "blastn", "-query", qf, "-subject", sf,
               "-outfmt", "6 " + BLAST_FIELDS, "-max_hsps", "1", "-max_target_seqs", "5000", "-evalue", "1e-10"])
    best = {}
    for line in out.splitlines():
        d = dict(zip(BLAST_FIELDS.split(), line.split("\t")))
        cov = min(100.0, 100.0 * int(d["length"]) / max(1, min(int(d["qlen"]), int(d["slen"]))))
        k = d["sseqid"]
        v = (float(d["pident"]), cov, d["qseqid"])
        if cov >= MIN_COVERAGE and (k not in best or v[0] > best[k][0]):
            best[k] = v
    for x in res["genomes"]:
        if x["accession"] in best:
            x["identity"], x["coverage"], x["query"] = best[x["accession"]]
    res["genomes"].sort(key=lambda x: (x.get("identity") or 0), reverse=True)


def conclude_round2(res, an):
    """Same criteria as round 1; a new NCBI genome counts as a standing name only if it is type material."""
    ident, sp = res.get("identity"), res.get("closest")
    from .ncbi import is_type
    typed = [x for x in res["genomes"] if x.get("identity") and is_type(x.get("type_material"))
             and x.get("organism") and not re.search(r"\bsp\.", x["organism"])]
    if typed and (ident is None or typed[0]["identity"] > ident):
        ident, sp = typed[0]["identity"], " ".join(typed[0]["organism"].split()[:2])
    key, en, zh = conclude(ident, sp)
    close = [x for x in res["genomes"] if (x.get("identity") or 0) >= THRESHOLDS[0][1]]
    if close:
        top = close[0]
        en += "; %d new NCBI genome(s) >= %.2f %% (closest: %s %s, %.2f %%)" % (
            len(close), THRESHOLDS[0][1], top["accession"], top.get("organism") or "", top["identity"])
        zh += "；%d 个 NCBI 新基因组一致性 >= %.2f%%（最近：%s %s，%.2f%%）" % (
            len(close), THRESHOLDS[0][1], top["accession"], top.get("organism") or "", top["identity"])
    if res["status"] == NO_16S:
        res["conclusion"] = {"key": "skipped", "en": NO_16S,
                             "zh": "没有 16S rRNA 基因序列，无法进行第二轮（不下载基因组）"}
        return
    if res["status"] != "done":
        en, zh = res["status"] or en, status_zh(res) or zh
        key = "skipped"
    res["conclusion"] = {"key": key, "en": en, "zh": zh}


def status_zh(res):
    st = res.get("status") or ""
    sugg = "建议先用 16S rRNA 基因序列在 NCBI 的 nr 库和基因组数据库中检索，获得大致分类地位后再用 TG-hunter 下载参考基因组"
    if st.startswith("identity <"):
        return "一致性低于 %.1f%%：搜索量大且结果不确定；如仍要搜索，请选择科、目、纲或门。%s。" % (THRESHOLDS[1][1], sugg)
    if "new genomes (>" in st:
        return "%s 个新基因组（> %d）：分析量较大，结果不确定。%s（或加 --yes 再运行）。" % (res.get("new"), MAX_NEW, sugg)
    if "too many to check" in st:
        return "%s 中有 %s 个基因组，数量过多，无法检查。%s。" % (res.get("taxon"), res.get("in_scope"), sugg)
    if st.startswith("no NCBI genome outside GTDB"):
        return "%s %s 中没有 GTDB 以外的 NCBI 基因组" % (RANK_ZH.get(res.get("rank"), res.get("rank")), res.get("taxon"))
    if "is not known in NCBI" in st:
        return "NCBI 中查不到该种所在的%s" % RANK_ZH.get(res.get("rank"), res.get("rank") or "")
    if st == "no result of round 1":
        return "第一轮没有结果"
    return st


def write_round2_csv(path, results):
    cols = [("accession", "Accession"), ("organism", "NCBI organism"), ("strain", "Strain"),
            ("type_material", "Type material"), ("identity", "16S identity (%)"), ("coverage", "Coverage (%)"),
            ("query", "Closest input"), ("16S_status", "16S"), ("16S_length", "16S length (bp)"), ("16S_copies", "16S copies"),
            ("assembly_level", "Assembly level"), ("mag", "MAG"),
            ("release_date", "Release date"), ("newer_than_gtdb", "Newer than GTDB"), ("submitter", "Submitter")]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        for res in results:
            w.writerow(["Inputs: %s" % ", ".join(res["members"]),
                        "closest: %s (%s)" % (res.get("closest") or "-", "%.2f %%" % res["identity"]
                                              if res.get("identity") is not None else "-"),
                        "search: %s %s" % (res.get("rank") or "-", res.get("taxon") or "-"),
                        "NCBI genomes: %s" % res.get("in_scope", "-"), "not in GTDB: %s" % res.get("new", "-"),
                        "with 16S: %d" % sum(1 for x in res["genomes"] if x.get("16S_length")),
                        "no 16S >= %d bp: %d" % (MIN_16S, sum(1 for x in res["genomes"]
                                                             if (x.get("16S_status") or "").startswith("no 16S"))),
                        "download failed: %d" % sum(1 for x in res["genomes"]
                                                    if x.get("16S_status") == "download failed")])
            w.writerow(["Conclusion", res["conclusion"]["en"]])
            if res["genomes"]:
                w.writerow([c[1] for c in cols])
                for x in res["genomes"]:
                    row = []
                    for k, _ in cols:
                        v = x.get(k)
                        row.append("%.2f" % v if isinstance(v, float) else ("yes" if v is True else
                                                                         "" if v in (None, False) else v))
                    w.writerow(row)
            w.writerow([])


def write_staging(folder, staged, prefix):
    """16S of the new genomes, as a library folder (not used until added with addlib)."""
    from .ncbi import is_type
    recs = []
    for acc, (seq, x, ncopies) in sorted(staged.items()):
        org = x.get("organism") or ""
        recs.append({"id": acc, "genome": acc, "species": " ".join(org.split()[:2]),
                     "type": is_type(x.get("type_material")),
                     "length": len(seq), "source": "NCBI genome",
                     "reason": "round 2 of %s" % prefix, "strain": x.get("strain") or "", "taxonomy": "",
                     "seq": seq})
    ssu16s.write_library(folder, recs, "NCBI new genomes (staging)", datetime.date.today().isoformat(),
                         {"analysis": prefix}, None, None, lambda *a: None,
                         {"description": "16S rRNA genes extracted from NCBI genomes that are not in GTDB "
                                         "(round 2 of the Identification module), waiting to be added.",
                          "terms": "NCBI places no restrictions on the use of these data."})


def add_to_library(datadir, staging, blast_bin=None, progress=log):
    """Append the staged sequences to the library NCBI_new_genomes (accessions already there are replaced)."""
    lib = os.path.join(db_dir(datadir, "16S"), NEW_LIB)
    old = read_library(lib) if ssu16s.is_library(lib) else []
    new = read_library(staging)
    have = {acc_num(r["genome"]) for r in new}
    recs = [r for r in old if acc_num(r["genome"]) not in have] + new
    ssu16s.write_library(lib, recs, "NCBI new genomes", datetime.date.today().isoformat(),
                         {"sequences added last": len(new)}, None, blast_bin, progress,
                         {"description": "16S rRNA genes extracted from NCBI genomes that were not in GTDB when "
                                         "they were found (Identification, round 2); grows with each addition.",
                          "terms": "NCBI places no restrictions on the use of these data."})
    shutil.rmtree(staging, ignore_errors=True)
    return lib, len(new), len(recs)


def read_library(folder):
    idx = load_index(folder)
    out = []
    for head, seq in read_fasta(os.path.join(folder, "16S.fna")):
        r = dict(idx.get(head.split()[0], {}))
        if r:
            r["seq"] = seq
            r["type"] = r.get("type") == "type"
            r["length"] = int(r.get("length") or len(seq))
            out.append(r)
    return out


def dedup_new_library(datadir, blast_bin=None, progress=log):
    """Remove from NCBI_new_genomes the genomes now in GTDB or whose species + strain are in an NCBI
    type-strain library."""
    lib = os.path.join(db_dir(datadir, "16S"), NEW_LIB)
    if not ssu16s.is_library(lib):
        progress("No library %s." % NEW_LIB)
        return 0
    recs = read_library(lib)
    in_gtdb, _ = gtdb_accessions(datadir)
    from .ncbi import strain_tokens
    typed = set()
    for other in ssu16s.find_libraries(db_dir(datadir, "16S")):
        if ssu16s.manifest(other).get("source") == "NCBI":
            for r in load_index(other).values():
                for t in strain_tokens(r.get("strain", "")):
                    typed.add((r["species"].lower(), t))
    keep, gone = [], []
    for r in recs:
        toks = strain_tokens(r.get("strain", ""))
        if acc_num(r["genome"]) in in_gtdb or any((r["species"].lower(), t) in typed for t in toks):
            gone.append(r)
        else:
            keep.append(r)
    if gone:
        ssu16s.write_library(lib, keep, "NCBI new genomes", datetime.date.today().isoformat(),
                             {"removed by the last check": len(gone)}, None, blast_bin, progress,
                             ssu16s.manifest(lib) and {k: ssu16s.manifest(lib).get(k)
                                                       for k in ("description", "terms")})
    progress("%s: %d sequences removed (now in GTDB / NCBI type strains), %d kept." % (NEW_LIB, len(gone),
                                                                                      len(keep)))
    return len(gone)


# ====================================================================== genomes checked in round 2 (shared cache)
GENOME_INFO_COLS = ["accession", "organism", "strain", "type_material", "assembly_level", "mag", "release_date",
                    "status", "16S_length", "copies", "file", "checked", "first_analysis", "analyses", "in_gtdb"]


def read_genome_info(datadir):
    p = os.path.join(genome_dir(datadir), "genome_info.tsv")
    rows = {}
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            rows = {r["accession"]: r for r in csv.DictReader(f, delimiter="\t")}
    return rows


def write_genome_info(datadir, rows):
    d = genome_dir(datadir)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "genome_info.tsv"), "w", encoding="utf-8") as f:
        f.write("\t".join(GENOME_INFO_COLS) + "\n")
        for r in rows.values():
            f.write("\t".join(str(r.get(k) or "").replace("\t", " ") for k in GENOME_INFO_COLS) + "\n")


def dedup_genomes(datadir, blast_bin=None, progress=log):
    """After a GTDB update: mark checked genomes now included in the local GTDB release (column in_gtdb; their
    records and files are kept) and remove them from the 16S library NCBI_new_genomes."""
    in_gtdb, _ = gtdb_accessions(datadir)
    rows = read_genome_info(datadir)
    n = 0
    for r in rows.values():
        now = "yes" if acc_num(r["accession"]) in in_gtdb else ""
        if now != (r.get("in_gtdb") or ""):
            r["in_gtdb"] = now
        n += bool(now)
    if rows:
        write_genome_info(datadir, rows)
    progress("%d of %d checked genomes are now included in the local GTDB release." % (n, len(rows)))
    removed = dedup_new_library(datadir, blast_bin, progress)
    try:
        from .describe import describe_genomes
        describe_genomes(genome_dir(datadir))
    except Exception:
        pass
    return n, removed


def mark_used(datadir, accessions, prefix):
    """Record that these genomes were used by an analysis (column 'analyses')."""
    rows = read_genome_info(datadir)
    changed = False
    for a in accessions:
        r = rows.get(a)
        if r is None:
            continue
        used = [x for x in (r.get("analyses") or "").split(",") if x]
        if prefix not in used:
            r["analyses"] = ",".join(used + [prefix])
            changed = True
    if changed:
        write_genome_info(datadir, rows)


def backfill_batches(datadir):
    """Records made before batches were kept: take the analyses from their round-2 results (oldest first)."""
    rows = read_genome_info(datadir)
    if not rows or all(r.get("analyses") for r in rows.values()):
        return 0
    ans = []
    for d in list_analyses(datadir):
        try:
            st = Analysis.load(d).state
        except Exception:
            continue
        if st.get("round2"):
            ans.append((st.get("created", ""), st["prefix"], st["round2"].get("results", [])))
    n = 0
    for _, prefix, results in sorted(ans):
        for res in results:
            for x in res.get("genomes", []):
                r = rows.get(x.get("accession"))
                if r is None:
                    continue
                used = [a for a in (r.get("analyses") or "").split(",") if a]
                if prefix not in used:
                    r["analyses"] = ",".join(used + [prefix])
                    n += 1
                if not r.get("first_analysis"):
                    r["first_analysis"] = prefix
    if n:
        write_genome_info(datadir, rows)
    return n


def genome_batches(datadir):
    """Analyses that used checked genomes: [{analysis, date, genomes, downloaded, with_16S, kept}]."""
    backfill_batches(datadir)
    out = {}
    for r in read_genome_info(datadir).values():
        for a in [x for x in (r.get("analyses") or r.get("first_analysis") or "").split(",") if x] or ["(unknown)"]:
            b = out.setdefault(a, {"analysis": a, "date": r.get("checked") or "", "genomes": 0, "downloaded": 0,
                                   "with_16S": 0, "kept": 0})
            b["genomes"] += 1
            b["downloaded"] += r.get("first_analysis") == a
            b["with_16S"] += r.get("status") == "extracted"
            b["kept"] += bool(r.get("file"))
            if r.get("checked") and (not b["date"] or r["checked"] < b["date"]):
                b["date"] = r["checked"]
    return sorted(out.values(), key=lambda b: (b["date"], b["analysis"]))


def genome_dir(datadir):
    return db_dir(datadir, "genomes")


def load_genome_cache(datadir):
    """genome_info.tsv (features and 16S status of every genome checked) + 16S_longest.fna."""
    d = genome_dir(datadir)
    info, seqs = {}, {}
    p = os.path.join(d, "genome_info.tsv")
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                info[r["accession"]] = r
    q = os.path.join(d, "16S_longest.fna")
    if os.path.exists(q):
        for head, seq in read_fasta(q):
            seqs[head.split()[0]] = seq
    return info, seqs


def ncbi_reports_path(datadir):
    return os.path.join(genome_dir(datadir), "ncbi_reports.json")


def read_ncbi_reports(datadir):
    """{accession: {"date", "rec"}}: NCBI Datasets genome reports of the step-2 genomes (assembly statistics,
    CheckM, NCBI ANI check, culture collection ...), saved by round 2."""
    p = ncbi_reports_path(datadir)
    if os.path.exists(p):
        try:
            with open(p, encoding="utf-8") as f:
                return json.load(f)
        except ValueError:
            pass
    return {}


def save_ncbi_reports(datadir, recs):
    cache = read_ncbi_reports(datadir)
    today = datetime.date.today().isoformat()
    for acc, rec in recs.items():
        for a in {acc, rec.get("accession")} - {None, ""}:
            cache[a] = {"date": today, "rec": rec}
    os.makedirs(genome_dir(datadir), exist_ok=True)
    tmp = ncbi_reports_path(datadir) + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(cache, f)
    os.replace(tmp, ncbi_reports_path(datadir))


def cache_genome(datadir, x, copies, fasta_path, keep=False, prefix=""):
    """Record a checked genome (and its longest 16S); keep the genome FASTA (gzip) if asked."""
    d = genome_dir(datadir)
    os.makedirs(d, exist_ok=True)
    kept = ""
    if keep and os.path.exists(fasta_path):
        kept = os.path.join("fasta", x["accession"] + ".fna.gz")
        os.makedirs(os.path.join(d, "fasta"), exist_ok=True)
        with open(fasta_path, "rb") as src, gzip.open(os.path.join(d, kept), "wb") as dst:
            shutil.copyfileobj(src, dst)
    if os.path.exists(fasta_path):
        os.remove(fasta_path)
    row = {k: x.get(k) or "" for k in GENOME_INFO_COLS}
    row.update(status="extracted" if copies else "no 16S", file=kept,
               checked=datetime.date.today().isoformat(), first_analysis=prefix, analyses=prefix)
    if copies:
        row["16S_length"], row["copies"] = len(copies[0][1]), len(copies)
        with open(os.path.join(d, "16S_longest.fna"), "a") as f:
            f.write(">%s %s\n%s\n" % (x["accession"], x.get("organism") or "", ssu16s.wrap(copies[0][1])))
    rows = read_genome_info(datadir)
    old = rows.get(x["accession"], {})
    if old.get("file") and not kept:
        row["file"] = old["file"]
    if old.get("first_analysis"):
        row["first_analysis"] = old["first_analysis"]
        used = [a for a in (old.get("analyses") or "").split(",") if a]
        row["analyses"] = ",".join(used + ([prefix] if prefix and prefix not in used else []))
    rows[x["accession"]] = row
    write_genome_info(datadir, rows)


# ====================================================================== related taxa for the other modules
GTDB_PREFIX = {"domain": "d", "phylum": "p", "class": "c", "order": "o", "family": "f", "genus": "g",
               "species": "s"}


def rank_name(taxonomy, rank, species=""):
    """Name of a rank in a GTDB ('d__…;p__…') or NCBI ('Bacteria; Bacillati; Bacillota; …') lineage."""
    tax = taxonomy or ""
    if "__" in tax:
        m = re.search(r"(?:^|;)\s*%s__([^;]*)" % GTDB_PREFIX[rank], tax)
        return m.group(1).strip() if m else ""
    parts = [p.strip() for p in tax.split(";") if p.strip()]
    if rank == "genus":
        return (species or "").split()[0] if species else (parts[-1] if parts else "")
    ends = {"family": "aceae", "order": "ales", "phylum": "ota"}
    if rank in ends:
        return next((p for p in parts if p.endswith(ends[rank])), "")
    if rank == "class":
        ph = next((i for i, p in enumerate(parts) if p.endswith("ota")), None)
        return parts[ph + 1] if ph is not None and ph + 1 < len(parts) and not parts[ph + 1].endswith("ales") \
            else ""
    if rank == "domain":
        return parts[0] if parts else ""
    return ""


def is_latin(name):
    return bool(re.fullmatch(r"[A-Z][a-z]+", name or ""))


GENUS_MIN, FAMILY_MIN = 20, 10      # species with Latin names needed to search a genus / a family
GENUS_IDENTITY = 97.0


def _latin_species(name):
    w = (name or "").replace("s__", "").split()
    if len(w) < 2:
        return None
    g, e = re.sub(r"_[A-Z]+$", "", w[0]), re.sub(r"_[A-Z]+$", "", w[1])
    if is_latin(g) and re.fullmatch(r"[a-z]+", e):
        return "%s %s" % (g, e)
    return None


class SpeciesCounter:
    """Species with Latin names in a genus / family, from the local data: GTDB index, LPSN CSV file,
    SeqCode local copy (records of the registry cache)."""

    def __init__(self, datadir):
        self.datadir = datadir
        self._lpsn = self._sc = None

    def gtdb(self, rank, name):
        """(species, genera) of a GTDB genus / family (suffixes like _A count as the same Latin name)."""
        import sqlite3
        p = os.path.join(db_dir(self.datadir, "GTDB"), "gtdb.sqlite")
        sp, genera = set(), set()
        if not os.path.exists(p) or not name:
            return sp, genera
        con = sqlite3.connect(p)
        pre = GTDB_PREFIX[rank]
        for (tax,) in con.execute("SELECT DISTINCT gtdb_taxonomy FROM genomes WHERE gtdb_taxonomy LIKE ?",
                                  ("%%%s__%s%%" % (pre, name),)):
            if re.sub(r"_[A-Z]+$", "", rank_name(tax, rank)) != name:
                continue
            x = _latin_species(rank_name(tax, "species"))
            if x:
                sp.add(x)
            gn = re.sub(r"_[A-Z]+$", "", rank_name(tax, "genus"))
            if is_latin(gn):
                genera.add(gn)
        con.close()
        return sp, genera

    def lpsn(self):
        if self._lpsn is None:
            self._lpsn = {}
            d = os.path.join(db_dir(self.datadir, "LPSN"), "download")
            files = sorted(f for f in os.listdir(d) if f.startswith("lpsn_gss_") and f.endswith(".csv")) \
                if os.path.isdir(d) else []
            if files:
                with open(os.path.join(d, files[-1]), encoding="utf-8-sig", errors="replace") as f:
                    for r in csv.DictReader(f):
                        if r.get("sp_epithet") and not r.get("subsp_epithet"):
                            self._lpsn.setdefault(r["genus_name"], set()).add(
                                "%s %s" % (r["genus_name"], r["sp_epithet"]))
        return self._lpsn

    def seqcode(self):
        if self._sc is None:
            self._sc = {}
            d = os.path.join(db_dir(self.datadir, "SeqCode"), "cache", "seqcode")
            for root, _, fs in os.walk(d) if os.path.isdir(d) else []:
                for fn in fs:
                    try:
                        with open(os.path.join(root, fn), encoding="utf-8") as f:
                            e = json.load(f)
                    except Exception:
                        continue
                    if isinstance(e, dict) and e.get("rank") == "species":
                        x = _latin_species(re.sub(r"^(Candidatus|Ca\.)\s+", "",
                                                  re.sub(r"[\"'\u201c\u201d]", "", e.get("name", ""))))
                        if x:
                            self._sc.setdefault(x.split()[0], set()).add(x)
        return self._sc

    def count(self, rank, name, sources=("gtdb", "lpsn", "seqcode")):
        sp, genera = self.gtdb(rank, name)
        if rank == "genus":
            genera = {name}
        for src in sources:
            if src == "lpsn":
                for g in genera:
                    sp |= self.lpsn().get(g, set())
            elif src == "seqcode":
                for g in genera:
                    sp |= self.seqcode().get(g, set())
        return len(sp)


def best_genome_name(an, hits, datadir):
    """Original (NCBI) name of the genome of the best hit (for the Candidatus rule)."""
    import sqlite3
    for h in sorted(hits, key=lambda h: h["identity"], reverse=True):
        acc = h.get("accession") or ""
        if not re.match(r"GC[AF]_\d", acc):
            continue
        g = os.path.join(db_dir(an_datadir(an), "GTDB"), "gtdb.sqlite")
        if os.path.exists(g):
            con = sqlite3.connect(g)
            n = acc_num(acc)
            r = con.execute("SELECT ncbi_organism_name FROM genomes WHERE accession LIKE ? OR accession LIKE ?",
                            ("%GCA_" + n + "%", "%GCF_" + n + "%")).fetchone()
            con.close()
            if r and r[0]:
                return r[0]
        info = read_genome_info(an_datadir(an)).get(acc)
        if info and info.get("organism"):
            return info["organism"]
        return h.get("species") or ""
    return ""


def an_datadir(an):
    """Data folder of an analysis (…/results/Identification/<prefix>)."""
    return os.path.dirname(os.path.dirname(os.path.dirname(an.folder)))


PARENT = {"genus": "family", "family": "order", "order": "class", "class": "phylum"}
STOP_ADVICE = ("search it by hand on the GTDB, LPSN and SeqCode pages with the lowest rank above species "
               "(e.g. genus)")


def related_taxa(an, distant=None):
    """Taxa to search in GTDB, LPSN and SeqCode for each group (rules of 2026-12-16):
    identity to the closest standing-name species >= 97 % -> genus, raised to family if GTDB + LPSN have fewer
    than 20 species with Latin names in the genus; 94.5-97 % -> family; a family with fewer than 10 species with
    Latin names (GTDB, LPSN, SeqCode) or identity < 94.5 % -> no automatic search (advice).
    GTDB gets the GTDB name (placeholders too); LPSN / SeqCode a Latin name only. If the best-matching genome's
    original name contains 'Candidatus', SeqCode gets the taxon one rank higher."""
    datadir = an_datadir(an)
    counter = SpeciesCounter(datadir)
    out = []
    for g in group_units(an):
        res = {"members": [u["id"] for u in g], "rank": None, "gtdb": None, "latin": None, "seqcode": None,
               "seqcode_rank": None, "note": ""}
        out.append(res)
        hits = [h for u in g for lst in (u.get("hits") or {}).values() for h in lst if h["coverage"] >= MIN_COVERAGE]
        st = sorted([h for h in hits if standing(h)], key=lambda h: h["identity"], reverse=True)
        gt = sorted([h for h in hits if h["library"].startswith("GTDB")], key=lambda h: h["identity"], reverse=True)
        best = st[0]["identity"] if st else max((h["identity"] for h in hits), default=None)
        named = [u for u in g if u["kind"] == "name"]
        if best is None and named:
            u = max(named, key=lambda x: x["identity"])
            c = u.get("closest") or {}
            sp = c.get("species") or (u.get("closest_placeholder") or "").split(" (")[0] or u["name"]
            fake = {"species": sp, "taxonomy": c.get("taxonomy") or "", "identity": u["identity"],
                    "library": "GTDB" if "__" in (c.get("taxonomy") or "") else "user",
                    "placeholder": is_placeholder(sp), "type": True, "accession": u["name"]}
            hits = [fake]
            st = [] if fake["placeholder"] else [fake]
            gt = [fake] if fake["library"] == "GTDB" else []
            best = u["identity"]
        if best is None:
            res["note"] = "no 16S hit"
            continue
        res["identity"] = best
        if best < THRESHOLDS[1][1]:
            res["note"] = "identity %.2f %% < %.1f %%: no automatic search; %s" % (best, THRESHOLDS[1][1], STOP_ADVICE)
            continue

        def names(rank):
            gname = None
            if gt:
                nm = rank_name(gt[0]["taxonomy"], rank, gt[0]["species"])
                gname = "%s__%s" % (GTDB_PREFIX[rank], nm) if nm else None
            latin = None
            for h in st + gt:
                nm = re.sub(r"_[A-Z]+$", "", rank_name(h["taxonomy"], rank, h["species"]))
                if is_latin(nm):
                    latin = nm
                    break
            return gname, latin
        rank = "genus" if best >= GENUS_IDENTITY else "family"
        gname, latin = names(rank)
        if rank == "genus":
            n = counter.count("genus", latin or re.sub(r"^g__|_[A-Z]+$", "", gname or ""), ("gtdb", "lpsn"))
            res["genus_species"] = n
            if n < GENUS_MIN:
                res["note"] = "genus %s: %d species with Latin names (< %d) -> family" % (latin or gname, n, GENUS_MIN)
                rank = "family"
                gname, latin = names(rank)
        if rank == "family":
            fam = latin or re.sub(r"^f__|_[A-Z]+$", "", gname or "")
            n = counter.count("family", fam)
            res["family_species"] = n
            if n < FAMILY_MIN:
                res["note"] = ((res["note"] + "; ") if res["note"] else "") + \
                    ("family %s: %d species with Latin names (< %d): no automatic search; %s"
                     % (fam or "?", n, FAMILY_MIN, STOP_ADVICE))
                continue
        res.update(rank=rank, gtdb=gname, latin=latin)
        if not latin:
            res["note"] = (res["note"] + "; " if res["note"] else "") + "only GTDB placeholder names: GTDB only"
        # Candidatus: SeqCode gets the taxon one rank higher
        res["seqcode"], res["seqcode_rank"] = latin, rank if latin else None
        orig = best_genome_name(an, hits, datadir)
        if "candidatus" in orig.lower():
            up = PARENT.get(rank)
            _, upl = names(up) if up else (None, None)
            if upl:
                res["seqcode"], res["seqcode_rank"] = upl, up
                res["note"] = (res["note"] + "; " if res["note"] else "") + \
                    "best genome '%s' is Candidatus: SeqCode searches %s %s" % (orig, up, upl)
    r2 = {tuple(r["members"]): r for r in (an.state.get("round2") or {}).get("results", [])}
    for res in out:
        r = r2.get(tuple(res["members"]))
        res["ncbi_genomes"] = [x["accession"] for x in (r or {}).get("genomes", [])
                               if x.get("identity") or (x.get("16S_status") or "").lower().startswith("no 16s")]
    return out


def write_related(an, related):
    p = an.path_keep("related_taxa", "tsv")
    with open(p, "w", encoding="utf-8") as f:
        f.write("inputs\trank\tidentity\tGTDB\tLPSN\tSeqCode\tnew NCBI genomes (step 2)\tnote\n")
        for r in related:
            f.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (
                ", ".join(r["members"]), r.get("rank") or "", "%.2f" % r["identity"] if r.get("identity") else "",
                r.get("gtdb") or "", r.get("latin") or "", r.get("seqcode") or "",
                ",".join(r.get("ncbi_genomes") or []), r.get("note") or ""))
    an.state["related"] = related
    an.save()
    return p


# ====================================================================== push plan (one result per input group)
PUSH_DBS = (("GTDB", "gtdb"), ("LPSN", "latin"), ("SeqCode", "seqcode"))


FRESH_DAYS = 30
LOW_RANKS = ("species", "subspecies", "genome", "strain")
DEFAULT_BOTTOM = {"GTDB": "genome", "LPSN": "species", "SeqCode": "species"}


def _plain(name):
    return re.sub(r"^[a-z]__", "", name or "").strip()


def db_updated(datadir, db):
    """Time (epoch) the local database of a module was last updated, or 0."""
    d = db_dir(datadir, db)
    paths = {"GTDB": [os.path.join(d, "local_release.json")],
             "LPSN": glob.glob(os.path.join(d, "download", "*.csv")),
             "SeqCode": [os.path.join(d, "local_copy.json")]}.get(db, [])
    return max([os.path.getmtime(x) for x in paths if os.path.exists(x)] or [0])


def _result_time(meta, path):
    try:
        return time.mktime(time.strptime(meta.get("date", ""), "%Y-%m-%d %H:%M"))
    except (ValueError, OverflowError):
        return os.path.getmtime(path)


def scan_results(datadir, db):
    """Results of a module: [{folder, top, top_rank, bottom, time, path}] (newest first)."""
    out = []
    for f in glob.glob(os.path.join(res_dir(datadir, db), "*", "lpsn_records.json")):
        try:
            with open(f, encoding="utf-8") as h:
                head = h.read(4000)
            m = re.search(r'"meta"\s*:\s*(\{.*?\})', head, re.S)
            meta = json.loads(m.group(1)) if m else read_json(f)["meta"]
        except (ValueError, OSError, KeyError):
            try:
                meta = read_json(f)["meta"]
            except Exception:
                continue
        out.append({"folder": os.path.basename(os.path.dirname(f)), "top": _plain(meta.get("top") or meta.get("query")),
                    "top_rank": meta.get("top_rank", ""), "bottom": meta.get("bottom_rank", ""),
                    "time": _result_time(meta, f), "path": f})
    return sorted(out, key=lambda r: -r["time"])


def _contains(path, taxon, rank):
    try:
        nodes = read_json(path)["nodes"]
    except Exception:
        return False
    return any(_plain(n.get("name")) == taxon and n.get("rank") == rank for n in nodes)


def find_result(datadir, db, taxon, rank, results=None, now=None):
    """Existing result covering taxon (its own result, else a result of a higher taxon that contains it), down to
    species or genomes. Returns (row, fresh, reason) or (None, False, "")."""
    taxon = _plain(taxon)
    results = scan_results(datadir, db) if results is None else results
    usable = [r for r in results if r["bottom"] in LOW_RANKS]
    hit = next((r for r in usable if r["top"] == taxon and r["top_rank"] == rank), None)
    if hit is None:
        hit = next((r for r in usable if r["top_rank"] != rank and _contains(r["path"], taxon, rank)), None)
    if hit is None:
        return None, False, ""
    now = now or time.time()
    if now - hit["time"] > FRESH_DAYS * 86400:
        return hit, False, "result older than %d days" % FRESH_DAYS
    if db_updated(datadir, db) > hit["time"]:
        return hit, False, "local %s database updated after the result" % db
    return hit, True, ""


def default_folder(db, taxon, rank, bottom):
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", _plain(taxon)).strip("_")
    return "%s_%s-%s" % (safe, rank, bottom)


def push_plan(an, related, databases=("GTDB", "LPSN", "SeqCode"), datadir=None, bottoms=None):
    """One push per input group and database. Result folders keep the default names of each module
    (<taxon>_<rank>-<bottom>), so results are shared by all analyses. A taxon is not fetched again when a result
    exists for it (or for a higher taxon containing it) that is younger than FRESH_DAYS and newer than the local
    database. Rows {inputs, database, rank, taxon, result, status, note}; status: search | refresh | existing |
    reuse | not pushed | listed."""
    datadir = datadir or an_datadir(an)
    bottoms = dict(DEFAULT_BOTTOM, **(bottoms or {}))
    rows, done, scans = [], {}, {}
    for r in related:
        members = ", ".join(r["members"])
        for db, key in PUSH_DBS:
            if db not in databases:
                continue
            taxon = r.get(key)
            rank = r.get("seqcode_rank") if db == "SeqCode" else r.get("rank")
            if not taxon:
                rows.append({"inputs": members, "database": db, "rank": rank or "", "taxon": "", "result": "",
                             "status": "not pushed", "note": r.get("note") or "no name for this database"})
                continue
            if (db, taxon) in done:
                rows.append(dict(done[(db, taxon)], inputs=members, status="reuse",
                                 note="same taxon as an earlier input"))
                continue
            if db not in scans:
                scans[db] = scan_results(datadir, db)
            hit, fresh, reason = find_result(datadir, db, taxon, rank, scans[db])
            note = r.get("note") or ""
            if hit and fresh:
                status, folder = "existing", hit["folder"]
                if hit["top"] != _plain(taxon):
                    note = "; ".join(x for x in (note, "part of the result of %s %s" % (hit["top_rank"], hit["top"])) if x)
            else:
                status = "refresh" if hit else "search"
                folder = default_folder(db, taxon, rank, bottoms[db])
                if reason:
                    note = "; ".join(x for x in (note, reason) if x)
            row = {"inputs": members, "database": db, "rank": rank, "taxon": taxon, "result": folder,
                   "status": status, "note": note}
            done[(db, taxon)] = row
            rows.append(row)
        if r.get("ncbi_genomes"):
            rows.append({"inputs": members, "database": "NCBI (new genomes)", "rank": "", "taxon": "",
                         "result": ",".join(r["ncbi_genomes"]), "status": "listed",
                         "note": "%d new genomes of step 2" % len(r["ncbi_genomes"])})
    return rows


def write_push_record(an, rows):
    """One push record per analysis listing every push with its date (the latest push of an input and database
    is the valid one); written anew from the pushes stored in the analysis."""
    p = an.path_keep("push_record", "tsv")
    cols = ["inputs", "database", "rank", "taxon", "result", "status", "note"]
    date = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    an.state["pushes"] = an.state.get("pushes", []) + [{"file": os.path.basename(p), "rows": rows, "date": date}]
    with open(p, "w", encoding="utf-8") as f:
        f.write("\t".join(["pushed", "inputs", "database", "rank", "taxon pushed",
                           "result folder (data/results/<database>/)", "status", "note"]) + "\n")
        for push in an.state["pushes"]:
            for r in push["rows"]:
                f.write("\t".join([push["date"]] + [str(r.get(c) or "").replace("\t", " ") for c in cols]) + "\n")
    an.save()
    return p


def latest_pushes(an):
    """{(inputs, database): row} of the latest push of each input group and database."""
    out = {}
    for push in an.state.get("pushes", []):
        for r in push["rows"]:
            out[(r["inputs"], r["database"])] = dict(r, date=push["date"])
    return out
