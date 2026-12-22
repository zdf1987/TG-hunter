"""16S rRNA gene libraries of TG-hunter (built by TGH_Build16S.py, used by the Identification module).

A library is a folder with
  16S.fna            sequences; header: >ID species|type|length  (type = 'type' or '-')
  16S_index.tsv      id, genome, species, type, length, source, reason, strain, taxonomy
  manifest.json      {"format": "TG-hunter 16S library", "source", "version", "date", "count", "params", "blast"}
  16S.n*             BLAST database (makeblastdb), if BLAST+ was found
  build_report.tsv   (GTDB) species without a sequence of the minimum length"""
import datetime
import os
import re
import shutil
import subprocess

from .common import NO_WINDOW, read_json, write_json

FORMAT = "TG-hunter 16S library"
INDEX_COLS = ["id", "genome", "species", "type", "length", "source", "reason", "strain", "taxonomy", "name"]
# name: the original description of entries without a species name (LTPlus: "uncultured bacterium", "metagenome")


def is_library(folder):
    try:
        return read_json(os.path.join(folder, "manifest.json")).get("format") == FORMAT
    except Exception:
        return False


def same_path_key(path):
    """Key that is equal for the same folder written differently (relative, symlinks, / or \\, case on Windows)."""
    return os.path.normcase(os.path.realpath(os.path.abspath(path)))


def _content_key(folder):
    """Same library copied to another folder: same source, version, count and 16S.fna size."""
    try:
        m = manifest(folder)
        return (m.get("source"), m.get("version"), m.get("count"),
                os.path.getsize(os.path.join(folder, "16S.fna")))
    except Exception:
        return None


def find_libraries(*folders):
    """Library folders in these folders (and the folders themselves); each library once, even when a folder is
    given twice in different spellings or holds a copy of a library already found (the first one is kept)."""
    out, seen, contents = [], set(), set()
    for base in folders:
        if not base or not os.path.isdir(base):
            continue
        cands = [base] + [os.path.join(base, d) for d in sorted(os.listdir(base))]
        for c in cands:
            if not (os.path.isdir(c) and is_library(c)):
                continue
            k, ck = same_path_key(c), _content_key(c)
            if k in seen or (ck and ck in contents):
                continue
            seen.add(k)
            if ck:
                contents.add(ck)
            out.append(os.path.normpath(os.path.abspath(c)))
    return out


def manifest(folder):
    return read_json(os.path.join(folder, "manifest.json"))


def find_tool(name, path=None):
    """Path of a BLAST+ program: given folder, PATH, or common install folders."""
    if path:
        p = os.path.join(path, name) if os.path.isdir(path) else path
        for cand in (p, p + ".exe"):
            if os.path.isfile(cand):
                return cand
    found = shutil.which(name)
    if found:
        return found
    for d in ("/usr/local/ncbi/blast/bin", os.path.expanduser("~/miniconda3/bin"),
              os.path.expanduser("~/anaconda3/bin"), r"C:\Program Files\NCBI\blast\bin"):
        for cand in (os.path.join(d, name), os.path.join(d, name + ".exe")):
            if os.path.isfile(cand):
                return cand
    return None


def wrap(seq, width=80):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def ascii_text(text):
    """makeblastdb accepts only ASCII in FASTA titles: accents removed, other characters dropped."""
    import unicodedata
    t = unicodedata.normalize("NFKD", str(text or "").replace("\xa0", " "))
    return re.sub(r"\s+", " ", t.encode("ascii", "ignore").decode()).strip()


def unique_ids(records):
    """Sequence IDs unique also for makeblastdb -parse_seqids, which reads 'MG757438' and 'MG757438.1' as the
    same accession: later ones get __2, __3 ... (in place, before the files are written)."""
    seen = {}
    for r in records:
        sid = re.sub(r"[^\x21-\x7e]", "_", ascii_text(r["id"]) or "seq")
        key = re.sub(r"\.\d+$", "", sid).upper()
        if key in seen:
            seen[key] += 1
            sid = "%s__%d" % (sid, seen[key])
            while re.sub(r"\.\d+$", "", sid).upper() in seen:
                seen[key] += 1
                sid = "%s__%d" % (r["id"], seen[key])
            seen[re.sub(r"\.\d+$", "", sid).upper()] = 1
        else:
            seen[key] = 1
        r["id"] = sid


def write_library(folder, records, source, version, params, report=None, blast_bin=None, progress=print,
                  extra=None):
    """records: dicts with INDEX_COLS + 'seq'. Writes fasta, index, manifest and the BLAST database."""
    os.makedirs(folder, exist_ok=True)
    for fn in os.listdir(folder):          # an old BLAST database must not survive a rebuild
        if re.match(r"^16S\.(\d+\.)?n[a-z]{2}$", fn):
            os.remove(os.path.join(folder, fn))
    unique_ids(records)
    fna = os.path.join(folder, "16S.fna")
    with open(fna, "w", encoding="ascii") as f:
        for r in records:
            f.write(">%s %s|%s|%d\n%s\n" % (r["id"], ascii_text(r["species"]),
                                            "type" if r["type"] else "-", r["length"], wrap(r["seq"])))
    with open(os.path.join(folder, "16S_index.tsv"), "w", encoding="utf-8") as f:
        f.write("\t".join(INDEX_COLS) + "\n")
        for r in records:
            f.write("\t".join(str("type" if c == "type" and r[c] else ("" if c == "type" else r.get(c, "")))
                              .replace("\t", " ").replace("\n", " ") for c in INDEX_COLS) + "\n")
    if report is not None:
        with open(os.path.join(folder, "build_report.tsv"), "w", encoding="utf-8") as f:
            f.write("species\treason\n")
            for sp, why in report:
                f.write("%s\t%s\n" % (sp, why))
    blast = False
    mk = find_tool("makeblastdb", blast_bin)
    if mk:
        progress("makeblastdb ...")
        r = subprocess.run([mk, "-in", fna, "-dbtype", "nucl", "-out", os.path.join(folder, "16S"),
                            "-title", "TG-hunter 16S %s %s" % (source, version), "-parse_seqids"],
                           capture_output=True, text=True, **NO_WINDOW)
        blast = r.returncode == 0
        if not blast:
            progress("makeblastdb failed: %s" % (r.stderr or r.stdout)[-500:])
    else:
        progress("makeblastdb (BLAST+) not found: the BLAST database will be made when the library is first "
                 "used, or run again with --blast-bin.")
    write_json(os.path.join(folder, "manifest.json"),
               {"format": FORMAT, "source": source, "version": version, "count": len(records),
                "date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "params": params, "blast": blast,
                **(extra or {})})
    try:
        from .describe import describe_16s
        describe_16s(folder)
    except Exception as e:  # pragma: no cover
        progress("  (description not written: %s)" % e)
    return blast
