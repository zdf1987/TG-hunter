"""Toolbox: genome and 16S rRNA gene sequence retrieval, ANI (matrix or one vs. many), name replacement.

ANI = two-way ANI of lib/ani.py (port of enveomics ani.rb). AF = reciprocal best-match fragments / fragments of the
smaller genome (symmetric), so one matrix holds ANI in the upper half and AF in the lower half.
Pairs are cached in data/databases/genomes/ani_pairs.tsv by the MD5 of the two genome files, so a pair is never
calculated twice (whatever the file names or folders).
"""
import csv
import datetime
import gzip
import hashlib
import os
import re
import shutil
import tempfile

from .common import log

FASTA_EXT = (".fna", ".fa", ".fasta", ".fas", ".fsa", ".ffn", ".fna.gz", ".fa.gz", ".fasta.gz", ".fas.gz",
             ".fsa.gz")
PAIR_COLS = ["md5 1", "md5 2", "ANI (%)", "SD (%)", "AF (%)", "fragments", "fragments (smaller genome)",
             "one-way ANI 1 (%)", "one-way ANI 2 (%)", "date"]
ACC_RE = re.compile(r"\bGC[AF]_\d{9}\.\d+\b")


def is_fasta(path):
    return path.lower().endswith(FASTA_EXT)


def display_name(path):
    b = os.path.basename(path)
    if b.lower().endswith(".gz"):
        b = b[:-3]
    return os.path.splitext(b)[0]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def gather_genomes(paths=(), folders=(), accessions=(), datadir=None, api_key=None, progress=log):
    """[{name, path, accession}] from genome files, folders (FASTA files in them, not in subfolders) and genome
    accessions (local copy if any, else downloaded into the genome cache). Names are made unique."""
    out = []
    for p in paths:
        if os.path.isdir(p):
            folders = list(folders) + [p]
        elif os.path.exists(p):
            out.append({"path": os.path.abspath(p), "name": display_name(p), "accession": _acc_in(p)})
        else:
            progress("WARNING: not found: %s" % p)
    for d in folders:
        files = sorted(f for f in os.listdir(d) if is_fasta(f) and os.path.isfile(os.path.join(d, f)))
        if not files:
            progress("WARNING: no FASTA file in %s" % d)
        for f in files:
            p = os.path.join(d, f)
            out.append({"path": os.path.abspath(p), "name": display_name(p), "accession": _acc_in(p)})
    accessions = [a for a in dict.fromkeys(accessions) if a]
    if accessions:
        from . import collect
        if not datadir:
            raise RuntimeError("a data folder is needed for genome accessions")
        reg = collect.read_registry(datadir)
        need = [a for a in accessions if not collect.local_file(datadir, a, "genome", reg)]
        if need:
            fetch_genomes(datadir, need, api_key, progress)
            reg = collect.read_registry(datadir)
        for a in accessions:
            p = collect.local_file(datadir, a, "genome", reg)
            if p:
                out.append({"path": p, "name": a, "accession": a})
            else:
                progress("WARNING: genome %s could not be obtained" % a)
    seen = {}
    for g in out:                              # unique names (same file name in two folders)
        n = g["name"]
        if n in seen:
            seen[n] += 1
            g["name"] = "%s_%d" % (n, seen[n])
        else:
            seen[n] = 1
    return out


def _acc_in(path):
    m = ACC_RE.search(os.path.basename(path))
    return m.group(0) if m else ""


def fetch_genomes(datadir, accessions, api_key=None, progress=log):
    """Download genome FASTA files into the genome cache (databases/genomes/fasta, gzip) and register them."""
    from . import collect, ncbi, nearest
    tmp = tempfile.mkdtemp(prefix="tgh_dl_")
    try:
        progress("Downloading %d genomes ..." % len(accessions))
        ncbi.download_genomes(list(accessions), tmp, api_key, None, progress)
        kept = os.path.join(nearest.genome_dir(datadir), "fasta")
        os.makedirs(kept, exist_ok=True)
        entries = []
        for a in accessions:
            src = os.path.join(tmp, a + ".fna")
            if os.path.exists(src):
                dst = os.path.join(kept, a + ".fna.gz")
                with open(src, "rb") as fi, gzip.open(dst, "wb") as fo:
                    shutil.copyfileobj(fi, fo)
                entries.append((a, "genome", dst, "downloaded (toolbox)"))
        collect.register_files(datadir, entries)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ---------------------------------------------------------------- ANI
def pair_cache_path(datadir):
    return os.path.join(datadir, "databases", "genomes", "ani_pairs.tsv")


def read_pairs(datadir):
    p = pair_cache_path(datadir) if datadir else None
    out = {}
    if p and os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                out[(r["md5 1"], r["md5 2"])] = r
                out[(r["md5 2"], r["md5 1"])] = dict(r, **{"md5 1": r["md5 2"], "md5 2": r["md5 1"],
                                                           "one-way ANI 1 (%)": r["one-way ANI 2 (%)"],
                                                           "one-way ANI 2 (%)": r["one-way ANI 1 (%)"]})
    return out


def append_pair(datadir, row):
    if not datadir:
        return
    p = pair_cache_path(datadir)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    new = not os.path.exists(p)
    with open(p, "a", encoding="utf-8") as f:
        if new:
            f.write("\t".join(PAIR_COLS) + "\n")
        f.write("\t".join(str(row.get(c, "")) for c in PAIR_COLS) + "\n")


def plan_pairs(genomes, queries=None):
    """Index pairs (i, j), i < j. queries: names of the 'one' side (None or all = full matrix); the other side is
    always the whole list."""
    names = [g["name"] for g in genomes]
    q = set(queries or names)
    unknown = q - set(names)
    if unknown:
        raise ValueError("not in the genome list: %s" % ", ".join(sorted(unknown)))
    return [(i, j) for i in range(len(genomes)) for j in range(i + 1, len(genomes))
            if names[i] in q or names[j] in q]


def run(genomes, queries=None, outdir=".", prefix="ANI", threads=1, blast_bin=None, datadir=None, fmt="tsv",
        progress=log, stop=None):
    """ANI of the planned pairs; writes <prefix>_pairs.tsv (raw results) and <prefix>_matrix.tsv (upper half ANI,
    lower half AF, diagonal 100) – plus .xlsx versions when fmt == 'xlsx'. Returns the pair rows."""
    from concurrent.futures import ThreadPoolExecutor, as_completed
    from . import ani as anim
    os.makedirs(outdir, exist_ok=True)
    pairs = plan_pairs(genomes, queries)
    progress("%d genomes, %d pairs (%s)" % (len(genomes), len(pairs),
                                           "matrix" if not queries or len(set(queries)) == len(genomes)
                                           else "one vs. many: " + ", ".join(queries)))
    progress("Checking files ...")
    for g in genomes:
        g["md5"] = md5(g["path"])
    cache = read_pairs(datadir)
    results = {}
    todo = []
    for i, j in pairs:
        r = cache.get((genomes[i]["md5"], genomes[j]["md5"]))
        if genomes[i]["md5"] == genomes[j]["md5"]:
            r = {"ANI (%)": "100.00", "AF (%)": "100.0", "SD (%)": "0.00", "fragments": "", "note": "same file"}
        if r:
            results[(i, j)] = r
        else:
            todo.append((i, j))
    if len(pairs) - len(todo):
        progress("%d pairs calculated before (reused)" % (len(pairs) - len(todo)))
    work = tempfile.mkdtemp(prefix="tgh_ani_")
    try:
        if todo:
            need = sorted({k for p in todo for k in p})
            objs = {}
            threads = max(1, int(threads or 1))
            with ThreadPoolExecutor(max_workers=threads) as pool:
                progress("Preparing %d genomes (fragments, BLAST databases) ..." % len(need))
                for k, o in zip(need, pool.map(lambda k: anim.Genome(genomes[k]["path"], work, blast_bin), need)):
                    objs[k] = o
                futs = {pool.submit(anim.ani, objs[i], objs[j], 1, blast_bin): (i, j) for i, j in todo}
                for n, fut in enumerate(as_completed(futs), 1):
                    if stop and stop():
                        progress("Stopped.")
                        break
                    i, j = futs[fut]
                    try:
                        r = fut.result()
                    except Exception as e:
                        progress("  %s vs %s failed: %s" % (genomes[i]["name"], genomes[j]["name"], e))
                        continue
                    row = {"md5 1": genomes[i]["md5"], "md5 2": genomes[j]["md5"],
                           "ANI (%)": "" if r["ani"] is None else "%.2f" % r["ani"],
                           "SD (%)": "" if r["sd"] is None else "%.2f" % r["sd"],
                           "AF (%)": "" if r["coverage"] is None else "%.1f" % r["coverage"],
                           "fragments": r["fragments"], "fragments (smaller genome)": r["min_fragments"],
                           "one-way ANI 1 (%)": r["one_way_1"] or "", "one-way ANI 2 (%)": r["one_way_2"] or "",
                           "date": datetime.date.today().isoformat()}
                    append_pair(datadir, row)
                    results[(i, j)] = row
                    progress("[%3d%%] %s vs %s: %s" % (
                        100 * n // len(todo), genomes[i]["name"], genomes[j]["name"],
                        "ANI %s %%, AF %s %%" % (row["ANI (%)"], row["AF (%)"]) if row["ANI (%)"] else
                        "too few matching fragments (%d)" % r["fragments"]))
    finally:
        shutil.rmtree(work, ignore_errors=True)
    rows = []
    for i, j in pairs:
        r = results.get((i, j))
        if not r:
            continue
        rows.append({"genome 1": genomes[i]["name"], "genome 2": genomes[j]["name"],
                     "ANI (%)": r.get("ANI (%)", ""), "AF (%)": r.get("AF (%)", ""), "SD (%)": r.get("SD (%)", ""),
                     "fragments": r.get("fragments", ""),
                     "fragments (smaller genome)": r.get("fragments (smaller genome)", ""),
                     "one-way ANI 1 (%)": r.get("one-way ANI 1 (%)", ""),
                     "one-way ANI 2 (%)": r.get("one-way ANI 2 (%)", ""),
                     "file 1": genomes[i]["path"], "file 2": genomes[j]["path"]})
    write_outputs(genomes, rows, outdir, prefix, fmt, progress)
    return rows


RAW_COLS = ["genome 1", "genome 2", "ANI (%)", "AF (%)", "SD (%)", "fragments", "fragments (smaller genome)",
            "one-way ANI 1 (%)", "one-way ANI 2 (%)", "file 1", "file 2"]


def matrix(genomes, rows):
    """Square table: header ['ANI \\ AF', names...]; cell (i, j), i < j = ANI; i > j = AF; diagonal 100;
    pairs not calculated empty; 'n.d.' = too few matching fragments."""
    names = [g["name"] for g in genomes]
    idx = {n: k for k, n in enumerate(names)}
    m = [["" for _ in names] for _ in names]
    for k in range(len(names)):
        m[k][k] = "100"
    for r in rows:
        i, j = idx[r["genome 1"]], idx[r["genome 2"]]
        if i > j:
            i, j = j, i
        m[i][j] = r["ANI (%)"] or "n.d."
        m[j][i] = r["AF (%)"] or "n.d."
    return ["ANI (upper) \\ AF (lower)"] + names, [[n] + m[k] for k, n in enumerate(names)]


def write_outputs(genomes, rows, outdir, prefix, fmt="tsv", progress=log):
    head, body = matrix(genomes, rows)
    p1 = os.path.join(outdir, prefix + "_pairs.tsv")
    p2 = os.path.join(outdir, prefix + "_matrix.tsv")
    with open(p1, "w", encoding="utf-8") as f:
        f.write("\t".join(RAW_COLS) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, "")) for c in RAW_COLS) + "\n")
    with open(p2, "w", encoding="utf-8") as f:
        f.write("\t".join(head) + "\n")
        for r in body:
            f.write("\t".join(r) + "\n")
    progress("Pairs: %s" % p1)
    progress("Matrix (upper half ANI, lower half AF): %s" % p2)
    if fmt == "xlsx":
        p3 = os.path.join(outdir, prefix + ".xlsx")
        write_xlsx_matrix(p3, head, body, rows)
        progress("Excel: %s" % p3)


def write_xlsx_matrix(path, head, body, rows):
    """Sheet 'Matrix' (ANI upper half green scale, AF lower half blue scale, 95 % ANI in bold) + sheet 'Pairs'."""
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment
    wb = Workbook()
    ws = wb.active
    ws.title = "Matrix"
    ws.append(head)
    n = len(body)
    for r in body:
        ws.append([r[0]] + [_num(x) for x in r[1:]])
    for k in range(n):
        for c in range(n):
            cell = ws.cell(row=k + 2, column=c + 2)
            v = cell.value
            cell.alignment = Alignment(horizontal="center")
            if not isinstance(v, float) or k == c:
                continue
            if c > k:                          # ANI 75..100 -> white..green
                t = max(0.0, min(1.0, (v - 75) / 25))
                cell.fill = PatternFill("solid", fgColor=_mix("FFFFFF", "63BE7B", t))
                if v >= 95:
                    cell.font = Font(bold=True)
            else:                              # AF 0..100 -> white..blue
                t = max(0.0, min(1.0, v / 100))
                cell.fill = PatternFill("solid", fgColor=_mix("FFFFFF", "5B9BD5", t))
    for c in range(1, n + 2):
        ws.cell(row=1, column=c).font = Font(bold=True)
        ws.cell(row=c, column=1).font = Font(bold=True)
    ws.freeze_panes = "B2"
    ws2 = wb.create_sheet("Pairs")
    ws2.append(RAW_COLS)
    for r in rows:
        ws2.append([_num(r.get(c, "")) for c in RAW_COLS])
    wb.save(path)


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return x


def _mix(a, b, t):
    ca = [int(a[i:i + 2], 16) for i in (0, 2, 4)]
    cb = [int(b[i:i + 2], 16) for i in (0, 2, 4)]
    return "".join("%02X" % round(x + (y - x) * t) for x, y in zip(ca, cb))


# ================================================================ tables -> entries (genome / 16S extraction)
RANK_COLS = ["domain", "phylum", "class", "order", "family", "genus", "species", "subspecies"]
ACC_HEADERS = ["genome accession", "type genome", "accession", "genome", "assembly accession", "assembly_accession",
               "genome_accession", "gtdb representative genome"]
NAME_HEADERS = ["name", "organism", "organism name", "ncbi name", "species name", "taxon"]
TYPE_SP_HEADERS = ["type species (representative)", "representative species", "type species"]
STRAIN_HEADERS = ["strain", "type strains", "type strain", "strains"]
SSU_HEADERS = ["16s rrna gene", "16s rrna", "16s accession", "16s"]
NUC_RE = re.compile(r"^[A-Z]{1,2}_?\d{5,9}(\.\d+)?$")


def _col(header, names):
    low = [h.strip().lower() for h in header]
    for n in names:
        if n in low:
            return low.index(n)
    return None


def result_table(path):
    """Header and rows of a page result (folder with lpsn_records.json of 2.1 / 2.2 / 2.3: all columns)."""
    from . import lpsn_core as core, collect
    meta, nodes = core.load_result(path)
    prof = collect.profiles().get(meta.get("module", "LPSN"))
    return core.table(nodes, prof.column_keys, profile=prof)


def read_source(path):
    """(header, rows) of a table file, a page result folder / lpsn_records.json, or a plain list."""
    from . import collect
    if os.path.isdir(path) or path.endswith("lpsn_records.json"):
        return result_table(path)
    if path.lower().endswith((".fna", ".fa", ".fasta", ".fas")):
        raise ValueError("%s is a FASTA file, not a table or list" % path)
    return collect.read_table(path)


def entries_from_table(header, rows, label=""):
    """One entry per row: name (lowest rank filled, else a name column), rank, accession, strains, type species,
    16S accession, all cells (for name templates). A table without known columns is a plain list."""
    from .common import guess_rank
    header = [str(h) for h in header]
    low = [h.strip().lower() for h in header]
    rcols = [(low.index(r), r) for r in RANK_COLS if r in low]
    ia, iname = _col(header, ACC_HEADERS), _col(header, NAME_HEADERS)
    its, ist, issu = _col(header, TYPE_SP_HEADERS), _col(header, STRAIN_HEADERS), _col(header, SSU_HEADERS)
    imn = _col(header, ["merged no."])
    if imn is None and label.endswith("_merged.tsv"):
        imn = _col(header, ["no."])
    known = rcols or ia is not None or iname is not None or its is not None
    if not known:                                     # plain list (the first line is data too)
        out = []
        for r in [header] + rows:
            cell = next((c.strip() for c in r if c.strip()), "")
            if not cell:
                continue
            e = {"source": label, "values": {"Name": cell}, "name": "", "rank": "", "accession": "", "strains": [],
                 "type_species": "", "ssu_accession": "", "merged_no": ""}
            m = ACC_RE.search(cell)
            if m:
                e["accession"] = m.group(0)
            elif NUC_RE.match(cell):
                e["ssu_accession"] = cell
            else:
                e["name"] = cell
                e["rank"] = guess_rank(cell) or "genus"
            out.append(e)
        return out
    out = []
    for r in rows:
        r = ["" if x is None else str(x) for x in r] + [""] * (len(header) - len(r))
        vals = {h: r[k].strip() for k, h in enumerate(header)}
        name, rank = "", ""
        for k, rk in rcols:
            if r[k].strip():
                name, rank = r[k].strip(), rk
        if not name and iname is not None:
            name = r[iname].strip()
            rank = guess_rank(name) or ""
        acc = ""
        if ia is not None:
            m = ACC_RE.search(r[ia])
            acc = m.group(0) if m else ""
        else:
            for c in r:
                m = ACC_RE.search(c)
                if m:
                    acc = m.group(0)
                    break
        ssu = ""
        if issu is not None:
            m = re.search(r"\b[A-Z]{1,2}_?\d{5,9}(\.\d+)?\b", r[issu])
            ssu = m.group(0) if m and not ACC_RE.match(m.group(0)) else ""
        strains = [x.strip() for x in re.split(r"[;=]", r[ist]) if x.strip()] if ist is not None else []
        out.append({"source": label, "values": vals, "name": name, "rank": rank, "accession": acc,
                    "strains": strains, "type_species": r[its].strip() if its is not None else "",
                    "ssu_accession": ssu, "merged_no": r[imn].strip() if imn is not None else ""})
    out = [e for e in out if e["name"] or e["accession"] or e["ssu_accession"]]
    if any(e["accession"] for e in out):
        # a table with genomes (GTDB, page 3.0): higher taxa without a genome of their own are headings
        out = [e for e in out if e["accession"] or e["rank"] in ("species", "subspecies", "")]
    return out


def read_entries(paths=(), text="", progress=log):
    """Entries of all given tables / result folders / lists, plus pasted lines (names, accessions)."""
    out = []
    for p in paths:
        try:
            h, rows = read_source(p)
        except Exception as e:
            raise ValueError("%s: %s" % (p, e))
        es = entries_from_table(h, rows, os.path.basename(p.rstrip("/")))
        for e in es:
            e["table"] = p
        progress("%s: %d entries" % (p, len(es)))
        out += es
    lines = [x for x in (text or "").splitlines() if x.strip()]
    if lines:
        es = entries_from_table([lines[0]], [[x] for x in lines[1:]], "pasted")
        progress("pasted: %d entries" % len(es))
        out += es
    return out


# ---------------------------------------------------------------- names of output files / sequences
NAME_FIELDS = {"species": ["species", "name", "organism", "ncbi name", "taxon"],
               "strain": ["strain", "type strains", "type strain"],
               "accession": ["genome accession", "accession", "type genome", "genome"]}


def entry_field(e, key):
    """Value of a template field: a table header (case not important) or species / strain / accession."""
    k = key.strip().lower()
    vals = {h.strip().lower(): v for h, v in e["values"].items()}
    found = e.get("found") or {}
    if k in ("species", "name", "organism"):
        if vals.get(k):
            return vals[k]
        if found.get("species"):
            return found["species"]
        if e.get("rank") in ("species", "subspecies"):
            return e.get("name", "")
        return e.get("type_species") or e.get("name", "")
    if k in ("strain", "strains"):
        v = found.get("strain") or vals.get("strain") or (e["strains"][0] if e.get("strains") else "")
        return v
    if k in ("accession", "genome accession"):
        return found.get("accession") or e.get("accession") or vals.get(k, "") or e.get("ssu_accession", "")
    if k in vals:
        return vals[k]
    raise KeyError(key)


def parse_template(text):
    return [x.strip() for x in re.split(r"\s*-\s*", text or "") if x.strip()]


def check_template(entries, fields):
    """Headers of a template missing in a table -> ValueError (pseudo fields species / strain / accession are
    always there)."""
    pseudo = {"species", "name", "organism", "strain", "strains", "accession", "genome accession"}
    bad = {}
    for e in entries:
        have = {h.strip().lower() for h in e["values"]}
        for f in fields:
            if f.lower() not in pseudo and f.lower() not in have:
                bad.setdefault(e.get("table") or e["source"], set()).add(f)
    if bad:
        raise ValueError("header not found: " + "; ".join("%s: %s (headers: %s)" % (
            os.path.basename(t), ", ".join(sorted(f)),
            ", ".join(next(e for e in entries if (e.get("table") or e["source"]) == t)["values"]))
            for t, f in bad.items()))


def clean_name(text, sep="_"):
    t = re.sub(r"[\s/\\:;,|()\[\]{}'\"*?<>=]+", sep, text.strip())
    t = re.sub(re.escape(sep) + "+", sep, t) if sep else t
    return t.strip(sep + "._") or "unnamed"


def make_name(e, fields, sep="_"):
    parts = []
    for f in fields:
        v = entry_field(e, f)
        if v:
            parts.append(clean_name(v, sep))
    return sep.join(parts) or clean_name(e.get("accession") or e.get("name") or "unnamed", sep)


def unique(names):
    seen, out = {}, []
    for n in names:
        if n in seen:
            seen[n] += 1
            n = "%s%s%d" % (n, "_", seen[n])
        else:
            seen[n] = 1
        out.append(n)
    return out


# ---------------------------------------------------------------- LPSN: type taxa and type strains
def lpsn_backend(datadir, offline=False):
    from . import lpsn_core as core
    from .common import db_dir
    return core.WebBackend(os.path.join(db_dir(datadir, "LPSN"), "cache"), delay=1.0, offline=offline)


def lpsn_type_chain(backend, name, rank=None):
    """Name (any rank) -> its type species and type strain: {species, strains, ssu_accession, chain}.
    Genus -> type species; family and higher -> type genus -> type species. Synonyms follow the correct name."""
    from . import lpsn_web as web
    from .common import guess_rank
    rank = rank or guess_rank(name) or "genus"
    key = None
    guess = "/%s/%s" % (rank, re.sub(r"\s+", "-", name.strip().lower().replace("candidatus ", "")))
    try:
        rec = backend.get(guess)
        key = guess
    except Exception:
        key = backend.resolve(name, rank)
        rec = backend.get(key)
    chain = [rec["name"]]
    for _ in range(8):
        if rec.get("correct_name_key") and rec.get("correct_name_key") != rec.get("key", key):
            rec = backend.get(rec["correct_name_key"])
            chain.append(rec["name"] + " (correct name)")
        if rec["rank"] in ("species", "subspecies"):
            break
        if not rec.get("type_key"):
            raise ValueError("%s: no nomenclatural type in LPSN" % rec["name"])
        rec = backend.get(rec["type_key"])
        chain.append(rec["name"])
    if rec["rank"] not in ("species", "subspecies"):
        raise ValueError("%s: no type species found" % name)
    del web
    return {"species": rec["name"], "strains": rec.get("type_strains") or [],
            "ssu_accession": rec.get("ssu_accession", ""), "chain": " > ".join(chain)}


def need_type_chain(e):
    return not e.get("accession") and e.get("name") and e.get("rank") not in ("species", "subspecies", "")


# ---------------------------------------------------------------- genome extraction
def resolve_genomes(entries, datadir, use_lpsn=True, api_key=None, progress=log):
    """Genome accession of each entry: its own; higher taxa -> type species (table, else LPSN) -> type strain ->
    NCBI genome (type material or matched type-strain number); species -> type strain genome. Sets
    e['found'] = {accession, species, strain, how} or e['problem']."""
    from . import ncbi
    backend = lpsn_backend(datadir) if use_lpsn else None
    targets = []
    for e in entries:
        if e.get("accession"):
            e["found"] = {"accession": e["accession"], "how": "accession in the table"}
            continue
        if not e.get("name"):
            e["problem"] = "no name or accession"
            continue
        sp, strains, how = e["name"], list(e.get("strains") or []), "type strain"
        if need_type_chain(e):
            if e.get("type_species") and e["strains"]:
                sp, how = e["type_species"], "type species (table) > type strain"
            elif backend:
                try:
                    c = lpsn_type_chain(backend, e["name"], e["rank"])
                    sp, strains, how = c["species"], c["strains"], "LPSN: %s > type strain" % c["chain"]
                except Exception as ex:
                    e["problem"] = "LPSN: %s" % ex
                    continue
            else:
                e["problem"] = "higher taxon without type species"
                continue
        elif not strains and backend and e.get("rank") in ("species", "subspecies"):
            try:
                c = lpsn_type_chain(backend, e["name"], e["rank"])
                strains, how = c["strains"], "LPSN type strain"
            except Exception as ex:
                progress("  %s: LPSN: %s" % (e["name"], ex))
        e["_target"] = {"name": sp, "rank": "species", "sources": ["toolbox"], "synonyms": [],
                        "strains": strains, "accessions": [], "info": {}}
        e["_how"] = how
        targets.append(e["_target"])
    if targets:
        progress("Finding the type-strain genomes of %d taxa in NCBI ..." % len(targets))
        ncbi.match(datadir, targets, genomes="type", online=True, api_key=api_key, progress=progress)
    for e in entries:
        t = e.pop("_target", None)
        if t is None:
            continue
        gs = [g for g in t.get("genomes", []) if ncbi.is_type(g.get("type_material"))
              or "type-strain number" in g.get("methods", [])]
        if gs:
            g = gs[0]
            e["found"] = {"accession": g["accession"], "species": t["name"], "strain": g.get("strain", ""),
                          "how": e.pop("_how") + " (%s)" % ", ".join(g.get("methods", []))}
        else:
            e.pop("_how", None)
            e["problem"] = "no genome of the type strain of %s in NCBI" % t["name"]
    return entries


def fill_genome_names(entries, datadir, api_key=None, progress=log):
    """Species name and strain of genomes given only by accession (NCBI reports), for file names."""
    from . import ncbi
    need = [e for e in entries if e.get("found") and not e["found"].get("strain")]
    accs = sorted({e["found"]["accession"] for e in need})
    if not accs:
        return
    info = {}
    try:
        db = ncbi.open_db(datadir)
        for a in accs:
            for r in db.by_accession(a):
                info[a] = r
        db.close()
    except Exception:
        pass
    todo = [a for a in accs if a not in info]
    if todo:
        progress("Names and strains of %d genomes from NCBI ..." % len(todo))
        try:
            for r in ncbi.Api(api_key, progress).accession_reports(todo):
                rec = ncbi.from_report(r)
                info[rec["accession"]] = rec
                if rec.get("paired"):
                    info.setdefault(rec["paired"], rec)
        except Exception as ex:
            progress("  (%s)" % ex)
    for e in need:
        r = info.get(e["found"]["accession"])
        if r:
            e["found"].setdefault("species", ncbi.short_name(r.get("organism", "")))
            e["found"]["strain"] = r.get("strain", "")


def extract_genomes(entries, outdir, datadir, fields=("species", "strain", "accession"), sep="_",
                    types=("genome",), api_key=None, use_lpsn=True, progress=log):
    """Genome files of the entries into outdir/<type>/<name><suffix> (local copies used, others downloaded),
    plus manifest.tsv and failed.tsv."""
    from . import collect, ncbi
    check_template(entries, fields)
    resolve_genomes(entries, datadir, use_lpsn, api_key, progress)
    ok = [e for e in entries if e.get("found")]
    seen = set()
    ok = [e for e in ok if not (e["found"]["accession"] in seen or seen.add(e["found"]["accession"]))]
    if any(f.lower() in ("species", "strain", "strains", "name", "organism") for f in fields):
        fill_genome_names(ok, datadir, api_key, progress)
    names = unique([make_name(e, fields, sep) for e in ok])
    reg = collect.read_registry(datadir)
    need = sorted({e["found"]["accession"] for e in ok
                   if not all(collect.local_file(datadir, e["found"]["accession"], t, reg) for t in types)})
    progress("%d genomes: %d on this computer, %d to download (%s)" % (len(ok), len(ok) - len(need), len(need),
                                                                     ", ".join(types)))
    tmp = tempfile.mkdtemp(prefix="tgh_gx_")
    failed = [(e, e.get("problem", "")) for e in entries if not e.get("found")]
    rows = []
    try:
        if need:
            ncbi.download_genomes(need, tmp, api_key, None, progress, types=types, subdirs=True)
            entries_reg = []
            for t in types:
                for a in need:
                    p = os.path.join(tmp, t, a + collect.ncbi_suffix(t))
                    if os.path.exists(p) and t == "genome":
                        dst = os.path.join(datadir, "databases", "genomes", "fasta", a + ".fna.gz")
                        os.makedirs(os.path.dirname(dst), exist_ok=True)
                        if not os.path.exists(dst):
                            with open(p, "rb") as fi, gzip.open(dst, "wb") as fo:
                                shutil.copyfileobj(fi, fo)
                            entries_reg.append((a, "genome", dst, "downloaded (toolbox)"))
            collect.register_files(datadir, entries_reg)
            reg = collect.read_registry(datadir)
        for e, nm in zip(ok, names):
            a = e["found"]["accession"]
            files = []
            for t in types:
                src = collect.local_file(datadir, a, t, reg) or os.path.join(tmp, t, a + collect.ncbi_suffix(t))
                if not os.path.exists(src):
                    continue
                d = os.path.join(outdir, t) if len(types) > 1 else outdir
                os.makedirs(d, exist_ok=True)
                dst = os.path.join(d, nm + collect.ncbi_suffix(t))
                if src.endswith(".gz") and not dst.endswith(".gz"):
                    with gzip.open(src, "rb") as fi, open(dst, "wb") as fo:
                        shutil.copyfileobj(fi, fo)
                else:
                    shutil.copyfile(src, dst)
                files.append(dst)
            if files:
                rows.append([nm, a, e["found"].get("species") or e.get("name", ""), e["found"].get("strain", ""),
                             e["found"]["how"], e.get("source", ""), "; ".join(files)])
            else:
                failed.append((e, "genome %s could not be obtained" % a))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(outdir, exist_ok=True)
    write_rows(os.path.join(outdir, "manifest.tsv"),
               ["file name", "accession", "species", "strain", "how found", "table", "files"], rows)
    write_rows(os.path.join(outdir, "failed.tsv"), ["entry", "table", "problem"],
               [[e.get("name") or e.get("accession") or e.get("ssu_accession"), e.get("source", ""), p]
                for e, p in failed])
    progress("%d genomes written to %s; %d entries without genome (failed.tsv)" % (len(rows), outdir, len(failed)))
    return rows, failed


def write_rows(path, header, rows):
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x).replace("\t", " ") for x in r) + "\n")


# ---------------------------------------------------------------- 16S extraction
def efetch_fasta(accessions, progress=log):
    """{accession (with and without version): (header, sequence)} from NCBI nuccore (E-utilities)."""
    import urllib.request
    import urllib.parse
    from .common import USER_AGENT
    from . import nearest
    got = {}
    accessions = list(dict.fromkeys(accessions))
    for i in range(0, len(accessions), 150):
        part = accessions[i:i + 150]
        try:
            url = nearest.EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(
                {"db": "nuccore", "id": ",".join(part), "rettype": "fasta", "retmode": "text", "tool": "TG-hunter"})
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": USER_AGENT}),
                                        timeout=300) as r:
                text = r.read().decode("utf-8", "replace")
            for head, seq in nearest.read_fasta(text, is_text=True):
                acc = head.split()[0]
                got[acc] = got[acc.split(".")[0]] = (head, seq)
        except Exception as ex:
            progress("  NCBI E-utilities: %s" % ex)
        progress("[%3d%%] 16S records %d of %d" % (100 * min(i + 150, len(accessions)) // len(accessions),
                                                   min(i + 150, len(accessions)), len(accessions)))
    return got


def library_ids(datadir):
    """{sequence id (with and without version): library entry} of all local 16S libraries."""
    import glob
    out = {}
    for idx in sorted(glob.glob(os.path.join(datadir, "databases", "16S", "*", "16S_index.tsv"))):
        lib = os.path.dirname(idx)
        if os.path.basename(lib).startswith("."):
            continue
        fasta = os.path.relpath(os.path.join(lib, "16S.fna"), datadir)
        with open(idx, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                e = {"kind": "library", "library": os.path.basename(lib), "file": fasta, "id": r["id"],
                     "species": r.get("species", ""), "strain": r.get("strain", "")}
                for k in (r["id"], r["id"].split(".")[0], r["id"].split("__")[0]):
                    out.setdefault(k, e)
    return out


def parse_nuc_title(title):
    """Species and strain from an NCBI nucleotide title, e.g. 'NR_025863.1 Abiotrophia defectiva strain ATCC 49176
    16S ribosomal RNA, partial sequence' or 'D50541.1 Abiotrophia defectiva gene for 16S rRNA, strain: ATCC 49176'."""
    words = title.split()[1:]
    n = 3 if words and words[0] in ("Candidatus", "Ca.") else 2
    sp = " ".join(words[:n]) if len(words) >= n and words[n - 1][:1].islower() else ""
    # unnamed organisms keep the NCBI name as given ('Bacillus sp.', 'uncultured bacterium')
    m = re.search(r"\b(?:strain|isolate)[:\s]+(.+?)(?:\s+(?:16S|small subunit|gene|partial|complete|clone)\b|,|;|$)",
                  title)
    return sp, m.group(1).strip() if m else ""


def ssu_lists_near(path):
    """16S list of page 3.0 next to a merged table / download view: {merged No.: [entries]}."""
    d = os.path.dirname(os.path.abspath(path))
    out = {}
    for p in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if p.endswith("_16S.tsv"):
            with open(os.path.join(d, p), encoding="utf-8") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    out.setdefault(r["No."], []).append({"kind": r["kind"], "library": r["source"],
                                                         "file": r["file"], "id": r["sequence id"],
                                                         "length": r["length (bp)"], "genome": r["genome"]})
    return out


def extract_16s(entries, outfile, datadir, fields=("species", "strain"), sep="_", all_copies=False,
                separate=False, use_lpsn=True, from_genomes=True, blast_bin=None, api_key=None, progress=log):
    """16S rRNA gene sequences of the entries into one FASTA (outfile) [+ one file per entry], manifest and failed lists.
    Order of sources: 16S accession in the table; 16S list of page 3.0 (Merged No.); 16S libraries and step-2
    extractions (by genome accession, by species + type strain); LPSN type strain 16S (higher taxa: type genus >
    type species > type strain); 16S extracted from the genome (local, else downloaded)."""
    from . import collect, nearest
    check_template(entries, fields)
    idx = collect.SsuIndex(datadir)
    near = {}
    backend = lpsn_backend(datadir) if use_lpsn else None
    fetch, genome_jobs = [], []
    by_id = library_ids(datadir)
    for e in entries:
        e["seqs"] = []
        e["found"] = {"accession": e.get("accession", "")}
        if e.get("merged_no") and e.get("table"):
            if e["table"] not in near:
                near[e["table"]] = ssu_lists_near(e["table"])
            for x in near[e["table"]].get(e["merged_no"], []):
                s_ = collect.read_ssu(datadir, x)
                if s_:
                    e["seqs"].append((x["id"], s_))
                    e["how"] = "page 3.0 16S list (%s)" % x["library"]
                elif x["kind"] == "genome" and x.get("genome"):
                    e["found"]["accession"] = e["found"]["accession"] or x["genome"]
            if e["seqs"]:
                continue
        if e.get("ssu_accession"):
            x = by_id.get(e["ssu_accession"]) or by_id.get(e["ssu_accession"].split(".")[0])
            s_ = collect.read_ssu(datadir, x) if x else None
            if s_:
                e["seqs"].append((x["id"], s_))
                e["how"] = "16S accession in the table (%s)" % x["library"]
                sp = re.sub(r"^s__", "", x.get("species") or "")
                if sp:
                    e["found"]["species"] = sp
                if x.get("strain"):
                    e["found"]["strain"] = x["strain"].split(";")[0].strip()
            else:
                fetch.append(e["ssu_accession"])
                e["_acc"], e["how"] = e["ssu_accession"], "16S accession in the table (NCBI)"
            continue
        acc = e["found"]["accession"]
        if acc:
            k = collect.acc_key(acc)
            for src in (idx.by_genome.get(k), idx.extracted.get(k)):
                s = collect.read_ssu(datadir, src) if src else None
                if s:
                    e["seqs"].append((src["id"], s))
                    e["how"] = src["library"]
                    break
            if e["seqs"]:
                continue
        sp = e.get("name", "")
        if not acc and need_type_chain(e):
            if e.get("type_species"):
                sp = e["type_species"]
            elif backend:
                try:
                    c = lpsn_type_chain(backend, e["name"], e["rank"])
                    sp = c["species"]
                    e["found"]["species"], e["chain"] = sp, c["chain"]
                    if c["ssu_accession"]:
                        fetch.append(c["ssu_accession"])
                        e["_acc"], e["how"] = c["ssu_accession"], "LPSN: %s > type strain 16S" % c["chain"]
                        continue
                except Exception as ex:
                    progress("  %s: LPSN: %s" % (e["name"], ex))
        if sp and not acc:
            for x in idx.type_of_species.get(collect.norm_name(sp), []):
                s = collect.read_ssu(datadir, x)
                if s:
                    e["seqs"].append((x["id"], s))
                    e["how"] = "%s (type strain)" % x["library"]
                    e["found"]["species"] = sp
                    break
            if e["seqs"]:
                continue
            if backend and e.get("rank") in ("species", "subspecies", "") or (backend and sp != e.get("name")):
                try:
                    c = lpsn_type_chain(backend, sp, "species")
                    if c["ssu_accession"]:
                        fetch.append(c["ssu_accession"])
                        e["_acc"], e["how"] = c["ssu_accession"], "LPSN type strain 16S"
                        e["found"]["species"] = c["species"]
                        continue
                except Exception as ex:
                    progress("  %s: LPSN: %s" % (sp, ex))
        if acc and from_genomes:
            genome_jobs.append(e)
            continue
        e["problem"] = "no 16S found"
    if fetch:
        progress("Downloading %d 16S records from NCBI ..." % len(set(fetch)))
        got = efetch_fasta(fetch, progress)
        for e in entries:
            a = e.pop("_acc", None)
            if a:
                r = got.get(a) or got.get(a.split(".")[0])
                if r:
                    e["seqs"].append((r[0].split()[0], r[1]))
                    sp, st = parse_nuc_title(r[0])
                    if sp:
                        e["found"].setdefault("species", sp)
                    if st:
                        e["found"].setdefault("strain", st)
                else:
                    e["problem"] = "16S record %s could not be downloaded" % a
    if genome_jobs:
        progress("Extracting 16S from %d genomes ..." % len(genome_jobs))
        libs = [os.path.dirname(p) for p in
                __import__("glob").glob(os.path.join(datadir, "databases", "16S", "*", "manifest.json"))]
        work = tempfile.mkdtemp(prefix="tgh_16s_")
        try:
            pf = nearest.panel([x for x in libs if not os.path.basename(x).startswith(".")],
                               os.path.join(datadir, "databases", "16S", ".cache"), progress)
            reg = collect.read_registry(datadir)
            need = [e["found"]["accession"] for e in genome_jobs
                    if not collect.local_file(datadir, e["found"]["accession"], "genome", reg)]
            if need:
                fetch_genomes(datadir, need, api_key, progress)
                reg = collect.read_registry(datadir)
            for k, e in enumerate(genome_jobs, 1):
                a = e["found"]["accession"]
                p = collect.local_file(datadir, a, "genome", reg)
                if not p:
                    e["problem"] = "genome %s could not be obtained" % a
                    continue
                unit = {"id": re.sub(r"[^A-Za-z0-9_.]", "_", a), "contigs": nearest.read_fasta(p)}
                seqs = nearest.extract_16s(unit, pf, work, blast_bin)
                if seqs:
                    e["seqs"] = [(sid, s) for sid, s, _ in seqs]
                    e["how"] = "extracted from the genome (%d copies)" % len(seqs)
                else:
                    e["problem"] = "no 16S rRNA gene found in genome %s" % a
                progress("[%3d%%] %s: %s" % (100 * k // len(genome_jobs), a, e.get("how") or e.get("problem")))
        finally:
            shutil.rmtree(work, ignore_errors=True)
    ok, seen = [], set()
    for e in entries:                          # the same genome in two tables: once
        if e.get("seqs"):
            k = e["found"].get("accession") or id(e)
            if k not in seen:
                seen.add(k)
                ok.append(e)
    fill_genome_names([e for e in ok if e["found"].get("accession")], datadir, api_key, progress) \
        if any(f.lower() in ("species", "strain") for f in fields) else None
    names = unique([make_name(e, fields, sep) for e in ok])
    os.makedirs(os.path.dirname(os.path.abspath(outfile)), exist_ok=True)
    rows = []
    with open(outfile, "w") as fo:
        for e, nm in zip(ok, names):
            seqs = sorted(e["seqs"], key=lambda x: -len(x[1]))
            use = seqs if all_copies else seqs[:1]
            for k, (sid, s) in enumerate(use, 1):
                head = nm if len(use) == 1 else "%s_%d" % (nm, k)
                fo.write(">%s %s\n%s\n" % (head, sid, "\n".join(s[i:i + 80] for i in range(0, len(s), 80))))
            if separate:
                d = os.path.splitext(outfile)[0] + "_files"
                os.makedirs(d, exist_ok=True)
                with open(os.path.join(d, nm + ".fasta"), "w") as f1:
                    for k, (sid, s) in enumerate(use, 1):
                        f1.write(">%s %s\n%s\n" % (nm if len(use) == 1 else "%s_%d" % (nm, k), sid, s))
            rows.append([nm, e.get("name") or e["found"].get("accession") or e.get("ssu_accession", ""), e["found"].get("accession", ""),
                         ", ".join(sid for sid, _ in use), max(len(s) for _, s in use), len(seqs), e.get("how", ""),
                         e.get("source", "")])
    base = os.path.splitext(outfile)[0]
    write_rows(base + "_manifest.tsv", ["sequence name", "entry", "genome", "sequence id", "length (bp)",
                                        "sequences found", "how found", "table"], rows)
    failed = [e for e in entries if not e.get("seqs")]
    write_rows(base + "_failed.tsv", ["entry", "table", "problem"],
               [[e.get("name") or e.get("accession") or e.get("ssu_accession"), e.get("source", ""),
                 e.get("problem", "")] for e in failed])
    progress("%d sequences of %d entries written to %s; %d entries without 16S (%s)" % (
        sum(1 for _ in rows), len(entries), outfile, len(failed), base + "_failed.tsv"))
    return rows, failed


# ================================================================ name replacement
RENAME_FORMATS = [
    ("auto", "Detect from the file", ""),
    ("newick", "Newick tree", ".nwk .tre .tree .treefile .newick .contree"),
    ("nexus", "NEXUS (tree / alignment)", ".nex .nexus .nxs .con.tre .trees"),
    ("phyloxml", "PhyloXML", ".xml .phyloxml"),
    ("fasta", "FASTA", ".fasta .fa .fna .faa .ffn .fas .aln.fasta .mfa"),
    ("phylip", "PHYLIP alignment", ".phy .phylip"),
    ("clustal", "Clustal alignment", ".aln .clustal"),
    ("stockholm", "Stockholm alignment", ".sto .stk .stockholm"),
    ("table", "Table / matrix (TSV, CSV, PHYLIP distances)", ".tsv .csv .txt .dist .mat .meg"),
    ("itol", "iTOL annotation file", ".txt"),
    ("svg", "SVG figure", ".svg"),
    ("text", "Other (plain text, whole words)", ""),
]


def norm_label(s, fuzzy=True):
    s = s.strip().strip("'\"")
    if not fuzzy:
        return s
    s = re.sub(r"[\s_]+", "_", s.lower())
    return re.sub(r"\b(gc[af]_\d{9})\.\d+\b", r"\1", s)


class Renamer:
    """Old -> new names from a table: old = cells of the 'current' headers joined by sep_old, new = cells of the
    'wanted' headers joined by sep_new. Exact match first; fuzzy: case, space/_ and accession versions ignored,
    and a label matches if it contains an old name or is contained in one (longest old name wins)."""

    def __init__(self, header, rows, cur_fields, new_fields, sep_old="_", sep_new="_", fuzzy=True):
        low = [h.strip().lower() for h in header]
        miss = [f for f in cur_fields + new_fields if f.lower() not in low]
        if miss:
            raise ValueError("header not found: %s (headers: %s)" % (", ".join(miss), ", ".join(header)))
        ic = [low.index(f.lower()) for f in cur_fields]
        inew = [low.index(f.lower()) for f in new_fields]
        self.fuzzy = fuzzy
        self.map, self.nmap = {}, {}
        for r in rows:
            r = list(r) + [""] * (len(header) - len(r))
            old = sep_old.join(r[k].strip() for k in ic if r[k].strip())
            new = sep_new.join(clean_name(r[k], sep_new) for k in inew if r[k].strip())
            if old and new:
                self.map.setdefault(old, new)
                self.nmap.setdefault(norm_label(old, fuzzy), (old, new))
        self.keys = sorted(self.nmap, key=len, reverse=True)
        self.report = {}

    def lookup(self, label):
        """New name or None; records how the label was matched."""
        lab = label.strip().strip("'\"")
        if not lab:
            return None
        if lab in self.map:
            return self._rec(label, self.map[lab], "exact")
        n = norm_label(lab, self.fuzzy)
        if n in self.nmap:
            return self._rec(label, self.nmap[n][1], "exact (normalised)" if self.fuzzy else "exact")
        if not self.fuzzy:
            return self._rec(label, None, "not found")
        hits = [k for k in self.keys if len(k) >= 3 and (k in n or n in k)]
        if not hits:
            return self._rec(label, None, "not found")
        best = [k for k in hits if len(k) == len(hits[0])]
        news = {self.nmap[k][1] for k in best}
        if len(news) > 1:
            return self._rec(label, None, "ambiguous: " + ", ".join(self.nmap[k][0] for k in best))
        return self._rec(label, self.nmap[best[0]][1], "fuzzy (%s)" % self.nmap[best[0]][0])

    def _rec(self, label, new, how):
        r = self.report.setdefault(label, [new, how, 0])
        r[2] += 1
        return new


def detect_format(path, text):
    p = path.lower()
    t = text.lstrip()
    if t.startswith("#NEXUS") or t.upper().startswith("#NEXUS"):
        return "nexus"
    if t.startswith("<?xml") and "<phyloxml" in t[:2000].lower() or p.endswith(".phyloxml"):
        return "phyloxml"
    if t.startswith("<svg") or (t.startswith("<?xml") and "<svg" in t[:3000]) or p.endswith(".svg"):
        return "svg"
    if t.startswith(">"):
        return "fasta"
    if t.startswith("CLUSTAL") or t.startswith("MUSCLE") or t.startswith("PROBCONS"):
        return "clustal"
    if t.startswith("# STOCKHOLM"):
        return "stockholm"
    if re.match(r"^(DATASET_|TREE_COLORS|LABELS|COLLAPSE|POPUP_INFO|DATASET\w*)", t):
        return "itol"
    if t.startswith("(") and t.rstrip().endswith(";"):
        return "newick"
    if re.match(r"^\s*\d+\s+\d+\s*\n", text):
        return "phylip"
    if re.match(r"^\s*\d+\s*\n", text):
        return "table"                         # PHYLIP distance matrix
    if "\t" in text.split("\n", 1)[0] or p.endswith((".csv", ".tsv")):
        return "table"
    return "text"


def _quote_newick(name):
    return "'%s'" % name.replace("'", "''") if re.search(r"[\s(),:;\[\]']", name) else name


def rename_newick(text, rn):
    """Leaf labels (after '(' or ','); internal labels / support values are left alone. Comments [..] kept."""
    out, i, n = [], 0, len(text)
    prev = ""
    while i < n:
        c = text[i]
        if c == "[":
            j = text.find("]", i)
            j = n - 1 if j < 0 else j
            out.append(text[i:j + 1])
            i = j + 1
            continue
        if c in "(,":
            out.append(c)
            prev = c
            i += 1
            ws = re.match(r"\s*", text[i:]).group(0)
            out.append(ws)
            i += len(ws)
            if i < n and text[i] == "'":
                j = i + 1
                while j < n:
                    if text[j] == "'" and (j + 1 >= n or text[j + 1] != "'"):
                        break
                    j += 2 if text[j] == "'" else 1
                label = text[i + 1:j].replace("''", "'")
                new = rn.lookup(label)
                out.append(_quote_newick(new) if new else text[i:j + 1])
                i = j + 1
            elif i < n and text[i] not in "(),:;[":
                m = re.match(r"[^(),:;\[\]]+", text[i:])
                label = m.group(0)
                core_ = label.rstrip()
                new = rn.lookup(core_)
                out.append((_quote_newick(new) + label[len(core_):]) if new else label)
                i += len(label)
            continue
        out.append(c)
        prev = c
        i += 1
    del prev
    return "".join(out)


def rename_nexus(text, rn):
    def translate(m):
        items = re.split(r"(,)", m.group(2))          # 'num label' items, commas kept
        for k, it in enumerate(items):
            mm = re.match(r"(\s*\S+\s+)('[^']*'|\S+)(\s*)$", it)
            if mm:
                new = rn.lookup(mm.group(2).strip("'"))
                if new:
                    items[k] = mm.group(1) + _quote_newick(new) + mm.group(3)
        return m.group(1) + "".join(items) + m.group(3)
    has_tr = re.search(r"(?is)\btranslate\b", text)
    text = re.sub(r"(?is)(\btranslate\b)(.*?)(;)", translate, text)
    def label(mm):
        new = rn.lookup(mm.group(1).strip("'"))
        return _quote_newick(new) if new else mm.group(1)
    text = re.sub(r"(?is)(\btaxlabels\b)(.*?)(;)",
                  lambda m: m.group(1) + re.sub(r"('[^']*'|[^\s;]+)", label, m.group(2)) + m.group(3), text)
    if not has_tr:                          # labels written in the trees themselves
        text = re.sub(r"(?im)^(\s*tree\s+[^=]+=\s*(?:\[[^\]]*\]\s*)*)(.*)$",
                      lambda m: m.group(1) + rename_newick(m.group(2), rn), text)
    # matrix of a DATA / CHARACTERS block: first word of each row
    def matrix(m):
        lines = m.group(2).split("\n")
        for k, line in enumerate(lines):
            mm = re.match(r"(\s*)('[^']*'|\S+)(\s+.*)", line)
            if mm:
                new = rn.lookup(mm.group(2).strip("'"))
                if new:
                    lines[k] = mm.group(1) + _quote_newick(new) + mm.group(3)
        return m.group(1) + "\n".join(lines) + m.group(3)
    return re.sub(r"(?is)(\bmatrix\b)(.*?)(;)", matrix, text)


def rename_fasta(text, rn):
    def head(m):
        parts = m.group(1).split(None, 1)
        new = rn.lookup(parts[0]) if parts else None
        if not new and len(parts) > 1:
            new = rn.lookup(m.group(1))         # whole header (e.g. 'Genus species strain')
            return ">" + new if new else m.group(0)
        return ">" + new + (" " + parts[1] if len(parts) > 1 else "") if new else m.group(0)
    return re.sub(r"(?m)^>(.*)$", head, text)


def rename_first_word(text, rn, skip=r"^(CLUSTAL|MUSCLE|PROBCONS|#|//|\s)"):
    out = []
    for line in text.split("\n"):
        if not line.strip() or re.match(skip, line):
            out.append(line)
            continue
        m = re.match(r"(\S+)(.*)", line)
        new = rn.lookup(m.group(1))
        out.append(new + m.group(2) if new else line)
    return "\n".join(out)


def rename_phylip(text, rn):
    lines = text.split("\n")
    if not lines or not re.match(r"^\s*\d+\s+\d+", lines[0]):
        return rename_first_word(text, rn)
    ntax = int(lines[0].split()[0])
    out, done = [lines[0]], 0
    for line in lines[1:]:
        if done < ntax and line.strip():
            m = re.match(r"(\S+)(\s+.*)", line)
            if m:
                new = rn.lookup(m.group(1))
                line = (new + m.group(2)) if new else line
            done += 1
        out.append(line)
    return "\n".join(out)


def rename_table(text, rn):
    """Header row cells and first column cells (TSV, CSV, PHYLIP distance matrices: whitespace)."""
    first = text.split("\n", 1)[0]
    delim = "\t" if "\t" in first else "," if "," in first else None
    out = []
    for k, line in enumerate(text.split("\n")):
        if not line.strip():
            out.append(line)
            continue
        if delim:
            cells = line.split(delim)
            if k == 0:
                cells = [rn.lookup(c) or c for c in cells]
            else:
                cells[0] = rn.lookup(cells[0]) or cells[0]
            out.append(delim.join(cells))
        else:
            out.append(rename_first_word(line, rn, skip=r"^\s*\d+\s*$|^\s"))
    return "\n".join(out)


def rename_itol(text, rn):
    sep = "\t"
    m = re.search(r"(?m)^SEPARATOR\s+(\w+)", text)
    if m:
        sep = {"TAB": "\t", "COMMA": ",", "SPACE": " "}.get(m.group(1).upper(), "\t")
    out, data = [], False
    for line in text.split("\n"):
        if data and line.strip() and not line.startswith("#"):
            cells = line.split(sep)
            cells[0] = rn.lookup(cells[0]) or cells[0]
            line = sep.join(cells)
        if line.strip() == "DATA":
            data = True
        out.append(line)
    return "\n".join(out)


def rename_xml_tag(text, rn, tag):
    def one(m):
        new = rn.lookup(m.group(2))
        return m.group(1) + (xml_escape(new) if new else m.group(2)) + m.group(3)
    return re.sub(r"(<%s(?:\s[^>]*)?>)([^<]+)(</%s>)" % (tag, tag), one, text)


def xml_escape(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def rename_text(text, rn):
    """Whole words only, longest old name first, every place once (no chained replacements)."""
    olds = sorted(rn.map, key=len, reverse=True)
    if not olds:
        return text
    pat = re.compile(r"(?<![A-Za-z0-9_.])(%s)(?![A-Za-z0-9_])" % "|".join(re.escape(o) for o in olds),
                     re.I if rn.fuzzy else 0)

    def one(m):
        new = rn.lookup(m.group(1))
        return new or m.group(1)
    return pat.sub(one, text)


HANDLERS = {"newick": rename_newick, "nexus": rename_nexus, "fasta": rename_fasta, "phylip": rename_phylip,
            "clustal": rename_first_word, "stockholm": rename_first_word, "table": rename_table, "itol": rename_itol,
            "phyloxml": lambda t, rn: rename_xml_tag(t, rn, "name"), "svg": lambda t, rn: rename_xml_tag(t, rn, "text"),
            "text": rename_text}


def rename_files(table, files, cur_fields, new_fields, fmt="auto", sep_old="_", sep_new="_", fuzzy=True,
                 outdir=None, suffix="_renamed", dry_run=False, progress=log):
    """New files <name><suffix><ext> (next to the originals or in outdir) + <name><suffix>_report.tsv.
    The originals are never changed. Returns [(file, out, format, counts)]."""
    from . import collect
    header, rows = collect.read_table(table)
    results = []
    for path in files:
        rn = Renamer(header, rows, cur_fields, new_fields, sep_old, sep_new, fuzzy)
        with open(path, encoding="utf-8-sig", errors="replace") as f:
            text = f.read()
        kind = detect_format(path, text) if fmt in ("auto", "", None) else fmt
        new = HANDLERS[kind](text, rn)
        counts = {"replaced": sum(1 for v in rn.report.values() if v[0]),
                  "not found": sum(1 for v in rn.report.values() if v[1] == "not found"),
                  "ambiguous": sum(1 for v in rn.report.values() if v[1].startswith("ambiguous"))}
        base, ext = os.path.splitext(os.path.basename(path))
        if ext == ".gz":
            base, ext = os.path.splitext(base)
        d = outdir or os.path.dirname(os.path.abspath(path))
        out = os.path.join(d, base + suffix + ext)
        progress("%s (%s): %d names replaced, %d not found, %d ambiguous" % (
            os.path.basename(path), kind, counts["replaced"], counts["not found"], counts["ambiguous"]))
        if not dry_run:
            os.makedirs(d, exist_ok=True)
            with open(out, "w", encoding="utf-8") as f:
                f.write(new)
            write_rows(os.path.join(d, base + suffix + "_report.tsv"), ["name in file", "new name", "match", "times"],
                       [[k, v[0] or "", v[1], v[2]] for k, v in sorted(rn.report.items(), key=lambda x: x[1][1])])
            progress("  -> %s" % out)
        results.append((path, out, kind, counts))
    return results
