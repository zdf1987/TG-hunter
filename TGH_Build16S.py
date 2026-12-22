#!/usr/bin/env python3
"""TG-hunter - build the light-weight 16S rRNA gene libraries used by the Identification module.
(Command line only; the GUI only selects libraries. Needs BLAST+ (makeblastdb) for the BLAST database.)

gtdb:  one 16S rRNA gene sequence per GTDB species, from ssu_all of the GTDB release of the local GTDB index
       (the index is built first if there is none)
       (run TGH_GTDB.py local first). The representative genome's longest 16S is used if it is at least
       --full-length (1200 bp); otherwise the longest 16S of another genome of the species is used (genomes
       with a sequence >= --full-length first, then type strain, quality = completeness - 5 x contamination,
       length). Sequences shorter than --min-length (400 bp) are never used; species without such a sequence
       are listed in build_report.tsv. ssu_all (~1.5 GB unpacked) is downloaded and deleted afterwards
       (--keep-files keeps it; --ssu-file uses a file you already have).
ncbi:  NCBI RefSeq 16S rRNA gene sequences of type material (Bacteria + Archaea, RefSeq Targeted Loci).
custom: your own 16S FASTA file(s) (.fna/.fasta, .gz allowed) -> one library (or one per file with --separate).
       Header: >ID description; the species is taken from the description (first two words) unless a
       metadata table (--meta, TSV with column id and any of species, type, genome, strain, taxonomy) gives it.
ltp:   LTPlus (All-Species Living Tree Project): the ARB FASTA export (--fasta) and its table (--csv);
       all entries are kept and type strains flagged from the table; the two files are checked first.
describe: write the DESCRIPTION.md files of all local data again (16S libraries, GTDB, NCBI, SeqCode, LPSN).
dedup: remove from the library NCBI_new_genomes (16S of NCBI genomes found in round 2 of the Identification)
       the genomes now in GTDB or in the NCBI type-strain library (done automatically after gtdb / ncbi).

Each library is written to its own folder in --out (default: <data>/databases/16S/): 16S.fna, 16S_index.tsv,
manifest.json, BLAST database.

Examples
  python3 TGH_Build16S.py gtdb
  python3 TGH_Build16S.py ncbi
  python3 TGH_Build16S.py gtdb --ssu-file ssu_all_r232.fna.gz --out /data/16S --blast-bin /opt/blast/bin
  python3 TGH_Build16S.py custom -i my_strains.fasta -i lab_isolates.fna.gz --name MyLab --type-all
"""
import argparse
import datetime
import gzip
import os
import re
import sqlite3
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from lib.common import VERSION, BUILD, log, db_dir                 # noqa: E402
from lib import ssu16s                                              # noqa: E402

DEFAULT_DATA = os.path.join(HERE, "data")
NCBI_FTP = os.environ.get("TGH_NCBI_FTP", "https://ftp.ncbi.nlm.nih.gov")
_ACC = re.compile(r"(GC[AF]_\d+\.\d+)")


def open_text(path):
    return gzip.open(path, "rt", errors="replace") if path.endswith(".gz") else open(path, errors="replace")


def fasta(path):
    """(record number, header, sequence) of a FASTA file (.gz allowed)."""
    head, seq, n = None, [], -1
    with open_text(path) as f:
        for line in f:
            if line.startswith(">"):
                if head is not None:
                    yield n, head, "".join(seq)
                head, seq, n = line[1:].strip(), [], n + 1
            else:
                seq.append(line.strip())
    if head is not None:
        yield n, head, "".join(seq)


def genome_of(header):
    m = _ACC.search(header.split()[0]) or _ACC.search(header)
    return m.group(1) if m else None


# ====================================================================== GTDB
def download_ssu_all(version, folder, mirror):
    from lib import gtdb
    r = "r" + version.split(".")[0]
    names = ["genomic_files_all/ssu_all.fna.gz", "genomic_files_all/ssu_all_%s.fna.gz" % r]
    path = os.path.join(folder, "ssu_all_%s.fna.gz" % r)
    if os.path.exists(path):
        log("Using %s (already downloaded)" % path)
        return path
    err = None
    for nm in names:
        try:
            log("Downloading %s%s ..." % (gtdb.MIRRORS[mirror], nm))
            gtdb.download(gtdb.MIRRORS[mirror] + nm, path)
            return path
        except Exception as e:
            err = e
            log("  (%s)" % e)
    raise RuntimeError("cannot download ssu_all: %s" % err)


def build_gtdb(args):
    index = args.gtdb_index or os.path.join(db_dir(args.datadir, "GTDB"), "gtdb.sqlite")
    if not os.path.exists(index):
        if args.gtdb_index:
            log("ERROR: GTDB index not found: %s" % index)
            return 1
        # first build: make the local GTDB index (metadata of the latest release, ~330 MB download) in one go
        log("No local GTDB index yet: building it first (TGH_GTDB.py local) ...")
        import TGH_GTDB
        rc = TGH_GTDB.main(["--datadir", args.datadir, "local", "--mirror", args.mirror])
        if rc or not os.path.exists(index):
            log("ERROR: the local GTDB index could not be built")
            return rc or 1
    con = sqlite3.connect(index)
    version = (con.execute("SELECT value FROM info WHERE key='version'").fetchone() or ["?"])[0]
    log("GTDB release %s (local index %s)" % (version, index))
    genomes, species = {}, {}
    for acc, sp, rep, tdes, comp, cont, strain, tax in con.execute(
            "SELECT accession, species, is_rep, type_designation, completeness, contamination, strain, "
            "gtdb_taxonomy FROM genomes"):
        a = genome_of(acc)
        if not a or not sp:
            continue
        genomes[a] = {"species": sp, "rep": rep in ("t", "True", "true", "1", 1),
                      "type": "type strain" in (tdes or ""), "quality": (comp or 0) - 5 * (cont or 0),
                      "strain": strain or "", "taxonomy": tax or ""}
        species.setdefault(sp, []).append(a)
    con.close()
    log("%d genomes of %d species in the index." % (len(genomes), len(species)))

    folder = os.path.join(args.out, "GTDB_r%s" % version.split(".")[0])
    os.makedirs(folder, exist_ok=True)
    ssu = args.ssu_file or download_ssu_all(version, folder, args.mirror)

    log("Reading %s (pass 1: lengths) ..." % ssu)
    best, n_seq, n_short = {}, 0, 0
    for n, head, seq in fasta(ssu):
        n_seq += 1
        a = genome_of(head)
        if a is None:
            continue
        ln = len(seq)
        if ln < args.min_length:
            n_short += 1
            continue
        if a not in best or ln > best[a][0]:
            best[a] = (ln, n)
        if n_seq % 200000 == 0:
            log("  %d sequences" % n_seq)
    log("%d sequences, %d shorter than %d bp; %d genomes with a usable 16S."
        % (n_seq, n_short, args.min_length, len(best)))

    chosen, report = {}, []
    for sp, accs in sorted(species.items()):
        rep = next((a for a in accs if genomes[a]["rep"]), None)
        if rep in best and best[rep][0] >= args.full_length:
            chosen[best[rep][1]] = (rep, "representative")
            continue
        cands = [a for a in accs if a in best]
        if not cands:
            report.append((sp, "no 16S >= %d bp in any genome" % args.min_length))
            continue
        cands.sort(key=lambda a: (best[a][0] >= args.full_length, genomes[a]["type"], genomes[a]["quality"],
                                  best[a][0]), reverse=True)
        a = cands[0]
        why = "representative" if a == rep else "supplement"
        if best[a][0] < args.full_length:
            why += " (< %d bp)" % args.full_length
        chosen[best[a][1]] = (a, why)

    log("Pass 2: extracting %d sequences ..." % len(chosen))
    records = []
    for n, head, seq in fasta(ssu):
        if n in chosen:
            a, why = chosen[n]
            g = genomes[a]
            records.append({"id": a, "genome": a, "species": g["species"], "type": g["type"], "length": len(seq),
                            "source": "GTDB r%s" % version, "reason": why, "strain": g["strain"],
                            "taxonomy": g["taxonomy"], "seq": seq.upper()})
    records.sort(key=lambda r: r["taxonomy"])
    params = {"min_length": args.min_length, "full_length": args.full_length, "ssu_file": os.path.basename(ssu)}
    ssu16s.write_library(folder, records, "GTDB", version, params, report, args.blast_bin, log)
    if not args.ssu_file and not args.keep_files:
        os.remove(ssu)
    n_sup = sum(1 for r in records if r["reason"].startswith("supplement"))
    log("GTDB 16S library: %d species (%d supplemented from other genomes), %d species without 16S -> %s"
        % (len(records), n_sup, len(report), folder))
    return 0


# ====================================================================== NCBI
def genbank_records(path):
    """Minimal GenBank flat-file reader: accession.version, organism, strain, culture collection, type
    material, lineage, sequence."""
    rec, seq, in_seq, in_org, pending = None, [], False, False, None
    with open_text(path) as f:
        for line in f:
            if line.startswith("LOCUS"):
                rec, seq, in_seq, in_org, pending = {"strain": "", "cc": [], "type_material": "", "lineage": ""}, \
                    [], False, False, None
            elif rec is None:
                continue
            elif line.startswith("VERSION"):
                rec["id"] = line.split()[1]
            elif line.startswith("  ORGANISM"):
                rec["organism"] = line[12:].strip()
                in_org = True
            elif in_org and line.startswith("            "):
                rec["lineage"] += line.strip() + " "
            elif line.startswith("ORIGIN"):
                in_seq, in_org = True, False
            elif line.startswith("//"):
                rec["seq"] = "".join(seq).upper()
                yield rec
                rec = None
            elif in_seq:
                seq.append(re.sub(r"[^A-Za-z]", "", line))
            elif pending:
                # continuation of a qualifier value that spans several lines
                part = line.strip()
                pending[1].append(part.rstrip('"'))
                if part.endswith('"'):
                    _set(rec, pending[0], " ".join(pending[1]))
                    pending = None
            else:
                in_org = in_org and line.startswith("            ")
                m = re.match(r'\s+/(strain|culture_collection|type_material)="(.*)$', line.rstrip("\n"))
                if m:
                    k, v = m.groups()
                    if v.endswith('"'):
                        _set(rec, k, v[:-1])
                    else:
                        pending = (k, [v])


def _set(rec, key, value):
    if key == "strain":
        rec["strain"] = value
    elif key == "culture_collection":
        rec["cc"].append(value)
    else:
        rec["type_material"] = value


def build_ncbi(args):
    from lib import gtdb
    from lib.ncbi import short_name
    stamp = datetime.date.today().isoformat()
    folder = os.path.join(args.out, "NCBI_16S_%s" % stamp.replace("-", ""))
    os.makedirs(folder, exist_ok=True)
    records = []
    for dom, fn in (("Bacteria", "bacteria.16SrRNA.gbff.gz"), ("Archaea", "archaea.16SrRNA.gbff.gz")):
        path = os.path.join(folder, fn)
        gtdb.download("%s/refseq/TargetedLoci/%s/%s" % (NCBI_FTP, dom, fn), path)
        n0 = len(records)
        for r in genbank_records(path):
            if len(r["seq"]) < args.min_length:
                continue
            strain = "; ".join(dict.fromkeys(x for x in [r["strain"]] + [c.replace(":", " ") for c in r["cc"]] if x))
            records.append({"id": r["id"], "genome": "", "species": short_name(r.get("organism", "")),
                            "type": bool(re.search(r"\btype\b|neotype", r["type_material"] or "type")),
                            "length": len(r["seq"]), "source": "NCBI RefSeq 16S", "reason": r["type_material"]
                            or "type material", "strain": strain.strip("; "),
                            "taxonomy": r["lineage"].strip().rstrip("."), "seq": r["seq"]})
        log("%s: %d sequences" % (dom, len(records) - n0))
        if not args.keep_files:
            os.remove(path)
    ssu16s.write_library(folder, records, "NCBI", stamp, {"min_length": args.min_length}, None, args.blast_bin, log)
    log("NCBI 16S library: %d sequences -> %s" % (len(records), folder))
    return 0


# ====================================================================== custom files
def read_meta(path):
    meta = {}
    with open_text(path) as f:
        head = [h.strip().lower() for h in f.readline().rstrip("\n").split("\t")]
        if "id" not in head:
            raise RuntimeError("%s: the metadata table needs a column 'id'" % path)
        for line in f:
            cols = line.rstrip("\n").split("\t")
            d = dict(zip(head, cols))
            meta[d["id"]] = d
    return meta


def guess_species(desc):
    """'Aerococcus viridans strain ATCC 11563 16S ...' -> 'Aerococcus viridans'; our own format
    'Aerococcus viridans|type|1497' is understood too."""
    d = desc.split("|")[0].strip()
    w = re.sub(r"^(Candidatus|uncultured)\s+", "", d).split()
    if len(w) >= 2 and re.match(r"^[A-Z][a-z]+(_[A-Z]+)?$", w[0]) and re.match(r"^[a-z][a-z0-9-]+(_[A-Z]+)?\.?$", w[1]):
        return " ".join(w[:2])
    return ""


def build_custom(args):
    if not args.input:
        log("ERROR: give FASTA files with -i")
        return 1
    meta = read_meta(args.meta) if args.meta else {}
    groups = [[p] for p in args.input] if args.separate else [args.input]
    for files in groups:
        name = args.name if not args.separate else \
            "%s_%s" % (args.name, re.sub(r"\.(fna|fasta|fa|fas)(\.gz)?$", "", os.path.basename(files[0])))
        name = re.sub(r"[^A-Za-z0-9._-]+", "_", name)
        folder = os.path.join(args.out, name)
        records, seen, short, dup = [], set(), 0, 0
        for path in files:
            src = os.path.basename(path)
            for _, head, seq in fasta(path):
                sid, _, desc = head.partition(" ")
                seq = re.sub(r"[^A-Za-z]", "", seq).upper().replace("U", "T")
                if len(seq) < args.min_length:
                    short += 1
                    continue
                if sid in seen:
                    dup += 1
                    sid = "%s__%s" % (re.sub(r"[^A-Za-z0-9._-]+", "_", src), sid)
                seen.add(sid)
                m = meta.get(head.split()[0], {})
                typ = m.get("type", "").lower() in ("type", "yes", "true", "1", "t") or args.type_all or \
                    bool(re.search(r"\btype strain\b|\(T\)|\bT\b$", desc))
                records.append({"id": sid, "genome": m.get("genome", "") or (genome_of(head) or ""),
                                "species": m.get("species") or guess_species(desc), "type": typ,
                                "length": len(seq), "source": src, "reason": "user file",
                                "strain": m.get("strain", ""), "taxonomy": m.get("taxonomy", ""), "seq": seq})
        log("%s: %d sequences (%d shorter than %d bp skipped, %d duplicate IDs renamed)"
            % (name, len(records), short, args.min_length, dup))
        if not records:
            continue
        params = {"input files": ", ".join(os.path.basename(p) for p in files), "min_length": args.min_length,
                  "metadata table": os.path.basename(args.meta) if args.meta else "none",
                  "all sequences marked as type strains": "yes" if args.type_all else "no"}
        extra = {"description": args.description or "User-provided 16S rRNA gene sequences.",
                 "terms": "Provided by the user."}
        ssu16s.write_library(folder, records, name, datetime.date.today().isoformat(), params, None,
                             args.blast_bin, log, extra)
        log("Library -> %s" % folder)
    return 0


def ltp_fasta(path):
    """ARB export: '>name  1460 bp  rna', RNA in blocks of 10 -> (name, stated length, DNA sequence)."""
    name, stated, parts = None, None, []
    with open_text(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, stated, "".join(parts).upper().replace("U", "T")
                w = line[1:].split()
                name = w[0] if w else ""
                stated = int(w[1]) if len(w) > 1 and w[1].isdigit() else None
                parts = []
            else:
                parts.append(re.sub(r"[^A-Za-z]", "", line))
    if name is not None:
        yield name, stated, "".join(parts).upper().replace("U", "T")


def read_any_text(path):
    """Text of a file in UTF-8, else Windows-1252 / Latin-1 (LTP tables are not always UTF-8)."""
    import gzip
    data = (gzip.open if path.endswith(".gz") else open)(path, "rb").read()
    for enc in ("utf-8-sig", "cp1252", "latin-1"):
        try:
            return data.decode(enc).replace("\xa0", " ")
        except UnicodeDecodeError:
            continue
    return data.decode("utf-8", "replace")


def ltp_table(path):
    import csv
    text = read_any_text(path)
    delim = ";" if text[:5000].count(";") >= text[:5000].count(",") else ","
    rows = {}
    for r in csv.DictReader(text.splitlines(), delimiter=delim):
        r = {(k or "").strip(): (v or "").strip() for k, v in r.items()}
        if r.get("name"):
            rows[r["name"]] = r
    return rows


def ltp_strain(full, species):
    """'Escherichia coli DSM 30083 = JCM 1649 = ATCC 11775' -> 'DSM 30083; JCM 1649; ATCC 11775'."""
    rest = full[len(species):].strip() if species and full.startswith(species) else ""
    rest = re.sub(r"^(subsp\.\s+\S+|strain|str\.)\s*", "", rest).strip()
    return "; ".join(x.strip() for x in rest.split("=") if x.strip()) if re.search(r"\d", rest) else ""


def ltp_kind(acc, full):
    if re.match(r"^GC[AF]_", acc):
        return "genome assembly"
    if re.match(r"^(uncultured|metagenome|unidentified|environmental)", full.lower()):
        return "environmental / uncultured"
    return "other strain"


def ltp_version(path):
    m = re.search(r"(\d{1,2})[_-](\d{4})", os.path.basename(path))
    return "%s_%s" % (m.group(1), m.group(2)) if m else datetime.date.today().strftime("%m_%Y")


def build_ltp(args):
    """LTPlus (All-Species Living Tree Project 'plus'): FASTA (ARB export) + CSV table (name;full_name;acc;
    taxonomy LTP;fullname_ltp;tax_ltp;type species;type strain;nuc). All entries are kept; the type flag
    comes from the column 'type strain'. The two files are checked against each other first."""
    if not (args.fasta and args.csv):
        log("ERROR: give the LTPlus FASTA (--fasta) and its table (--csv)")
        return 1
    log("Reading %s ..." % args.csv)
    table = ltp_table(args.csv)
    log("Reading %s ..." % args.fasta)
    seqs = list(ltp_fasta(args.fasta))
    names = {n for n, _, _ in seqs}
    only_fa = [n for n, _, _ in seqs if n not in table]
    only_cs = [n for n in table if n not in names]
    diff = [(n, st, table[n].get("nuc")) for n, st, _ in seqs if n in table and st and
            table[n].get("nuc", "").isdigit() and abs(st - int(table[n]["nuc"])) > 20]
    log("Check: FASTA %d entries, table %d rows, in both %d; only in FASTA %d, only in table %d, "
        "length differs by > 20 bp: %d" % (len(seqs), len(table), len(names & set(table)), len(only_fa),
                                            len(only_cs), len(diff)))
    for lab, lst in (("only in FASTA", only_fa), ("only in table", only_cs)):
        if lst:
            log("  %s (first 10): %s" % (lab, ", ".join(lst[:10])))
    for n, st, nuc in diff[:10]:
        log("  length %s: FASTA %s bp, table %s bp" % (n, st, nuc))
    bad = len(only_fa) + len(only_cs) + len(diff)
    if args.check_only:
        return 0 if not bad else 1
    if bad > 0.01 * max(1, len(seqs)) and not args.force:
        log("ERROR: more than 1 % of the entries do not match - are the two files of the same release? "
            "Use --force to build anyway (only entries found in both files are used).")
        return 1
    version = args.version or ltp_version(args.fasta)
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", args.name or "LTPlus_%s" % version)
    folder = os.path.join(args.out, name)
    records, report, used = [], [], {}
    short = 0
    for n, st, seq in seqs:
        r = table.get(n)
        if r is None:
            report.append((n, "only in the FASTA file"))
            continue
        if len(seq) < args.min_length:
            short += 1
            report.append((n, "shorter than %d bp" % args.min_length))
            continue
        acc = r.get("acc", "")
        sid = acc or n
        if sid in used:                     # several 16S copies of one genome / sequence entry
            sid = "%s__%s" % (sid, n)
        used[sid] = True
        full = r.get("full_name", "")
        species = r.get("fullname_ltp") or guess_species(full)
        tax = (r.get("tax_ltp") or "").replace(";", "; ") or \
            re.sub(r"~\d+", "", r.get("taxonomy LTP", "")).replace("/", "; ")
        typ = r.get("type strain", "").upper() == "T"
        records.append({"id": sid, "genome": acc if re.match(r"^GC[AF]_\d+\.\d+$", acc) else "",
                        "species": species, "type": typ, "length": len(seq), "source": "LTPlus",
                        "reason": ("type strain" + (", type species" if r.get("type species", "").upper() == "T"
                                                    else "")) if typ else ltp_kind(acc, full),
                        "strain": ltp_strain(full, species), "taxonomy": tax, "seq": seq,
                        "name": "" if species else full})
    for nm in only_cs:
        report.append((nm, "only in the table (no sequence)"))
    params = {"FASTA": os.path.basename(args.fasta), "table": os.path.basename(args.csv),
              "min_length": args.min_length, "entries": "all (type strains flagged from 'type strain')",
              "files checked": "%d only in FASTA, %d only in table, %d length differences > 20 bp" % (
                  len(only_fa), len(only_cs), len(diff))}
    extra = {"description": "LTPlus of the All-Species Living Tree Project (LTP): 16S rRNA gene sequences of the "
                            "type strains of all validly published species plus further sequences (genomes, "
                            "isolates, environmental). Type strains are flagged.",
             "terms": "LTP / LTPlus: see https://bioinfo.uib.es/ltp/ for terms of use and citation "
                      "(Ludwig W. et al. 2021, Syst Appl Microbiol 44:126218)."}
    ssu16s.write_library(folder, records, "LTPlus", version, params, report, args.blast_bin, log, extra)
    log("LTPlus library: %d sequences (%d type strains, %d shorter than %d bp skipped) -> %s" % (
        len(records), sum(1 for r in records if r["type"]), short, args.min_length, folder))
    return 0


def describe_cmd(args):
    from lib import describe
    folders = args.folders or []
    if not folders:
        log("Writing DESCRIPTION.md of all local data in %s ..." % args.datadir)
        describe.describe_all(args.datadir, log)
        if os.path.abspath(args.out) != os.path.abspath(db_dir(args.datadir, "16S")):
            for lib in ssu16s.find_libraries(args.out):
                log("  " + describe.describe_16s(lib))
        return 0
    for f in folders:
        if ssu16s.is_library(f):
            log("  " + describe.describe_16s(f))
        else:
            log("  %s: not a 16S library folder" % f)
    return 0


def dedup_cmd(args):
    from lib import nearest
    nearest.dedup_genomes(args.datadir, args.blast_bin, log)
    return 0


def after_build(args):
    from lib import nearest
    if ssu16s.is_library(os.path.join(args.out, nearest.NEW_LIB)):
        log("Checking %s for sequences now in the stable libraries ..." % nearest.NEW_LIB)
        nearest.dedup_new_library(args.datadir, args.blast_bin, log)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="TGH_Build16S.py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version="TG-hunter %s (build %s)" % (VERSION, BUILD))
    ap.add_argument("--datadir", default=DEFAULT_DATA, help="TG-hunter data folder (default: %(default)s)")
    ap.add_argument("--out", help="folder for the libraries (default: <datadir>/databases/16S)")
    ap.add_argument("--min-length", type=int, default=400, help="shortest 16S rRNA gene sequence used (default: 400)")
    ap.add_argument("--blast-bin", help="folder of the BLAST+ programs (default: search PATH)")
    ap.add_argument("--keep-files", action="store_true", help="keep downloaded files")
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("gtdb", help="GTDB library (one 16S per species)")
    g.add_argument("--full-length", type=int, default=1200,
                   help="a representative's 16S shorter than this is replaced if possible (default: 1200)")
    g.add_argument("--ssu-file", help="ssu_all FASTA (.fna or .fna.gz) you already have")
    g.add_argument("--gtdb-index", help="GTDB index (default: <datadir>/databases/GTDB/gtdb.sqlite)")
    g.add_argument("--mirror", choices=["au", "dk"], default="au", help="GTDB server (default: au)")
    g.set_defaults(func=build_gtdb)
    n = sub.add_parser("ncbi", help="NCBI RefSeq 16S rRNA gene sequences of type material")
    n.set_defaults(func=build_ncbi)
    c = sub.add_parser("custom", help="library from your own 16S FASTA file(s)")
    c.add_argument("-i", "--input", action="append", help="FASTA file (.gz allowed); repeat for several")
    c.add_argument("--name", required=True, help="library name (folder name)")
    c.add_argument("--separate", action="store_true", help="one library per input file (<name>_<file>)")
    c.add_argument("--meta", help="TSV table with column id and any of species, type, genome, strain, taxonomy")
    c.add_argument("--type-all", action="store_true", help="mark all sequences as type strains")
    c.add_argument("--description", help="one sentence describing the data (written to DESCRIPTION.md)")
    c.set_defaults(func=build_custom)
    lt = sub.add_parser("ltp", help="LTPlus (FASTA + CSV table; all entries, type strains flagged)")
    lt.add_argument("--fasta", help="LTPlus FASTA (ARB export, e.g. ltplus_10_2026_compressed.fasta; .gz ok)")
    lt.add_argument("--csv", help="LTPlus table (e.g. ltplus_10_2022.csv)")
    lt.add_argument("--name", help="library name (default LTPlus_<release from the FASTA file name>)")
    lt.add_argument("--version", help="release written to the manifest (default: from the FASTA file name)")
    lt.add_argument("--check-only", action="store_true", help="only check that FASTA and table match")
    lt.add_argument("--force", action="store_true", help="build even if many entries do not match")
    lt.set_defaults(func=build_ltp)
    de = sub.add_parser("describe", help="write the DESCRIPTION.md files again")
    de.add_argument("folders", nargs="*", help="16S library folders (default: all local data)")
    de.set_defaults(func=describe_cmd)
    dd = sub.add_parser("dedup", help="remove sequences now in GTDB / NCBI type strains from NCBI_new_genomes")
    dd.set_defaults(func=dedup_cmd)
    args = ap.parse_args(argv)
    args.out = args.out or os.path.join(db_dir(args.datadir, "16S"))
    log("TG-hunter %s (build %s) - 16S library: %s" % (VERSION, BUILD, args.cmd))
    try:
        rc = args.func(args)
        if rc == 0 and args.cmd in ("gtdb", "ncbi"):
            after_build(args)
        return rc
    except Exception as e:
        log("ERROR: %s" % e)
        return 1


if __name__ == "__main__":
    sys.exit(main())
