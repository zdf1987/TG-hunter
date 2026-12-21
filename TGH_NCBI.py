#!/usr/bin/env python3
"""TG-hunter - NCBI module: which taxa have genomes in NCBI (NCBI is used as a genome repository).

local:           build or update the local NCBI database. Two modes:
                   type   = genomes from type material + reference genomes (API, ~85,000, all fields; default)
                   refseq = all RefSeq genomes (assembly summary, ~250 MB) + GenBank type-material genomes
                 Without --full only genomes released since the last update are added (fast); a full rebuild
                 also removes suppressed genomes and picks up changed type-material flags (every few months).
Task 1 (fetch):  match taxa (results of the LPSN / SeqCode / GTDB modules, or names) to NCBI genomes:
                 by accession (SeqCode / GTDB), by name or synonym, by type-strain number (LPSN).
Task 2 (export): filter the genomes (type material, quality, assembly level ...) and write a table.
download:        download the genome FASTA files of an exported selection (NCBI Datasets).

Examples
  python3 TGH_NCBI.py local                          (first time: type-material + reference genomes)
  python3 TGH_NCBI.py local --mode refseq --full      (all RefSeq genomes)
  python3 TGH_NCBI.py fetch -r LPSN:Aerococcaceae -r GTDB:Aerococcaceae
  python3 TGH_NCBI.py fetch -t "Aerococcus viridans,Abiotrophia defectiva" --genomes all
  python3 TGH_NCBI.py export -i Aerococcaceae -o out/A.tsv --min-completeness 95 --exclude-atypical
  python3 TGH_NCBI.py download -i Aerococcaceae -o genomes/ --rep-only --min-completeness 95
"""
import argparse
import datetime
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from lib.common import VERSION, BUILD, ask, interactive, log, migrate_layout, res_dir, write_tsv, write_xlsx  # noqa: E402,E501
from lib import ncbi                                                                           # noqa: E402

DEFAULT_DATA = os.path.join(HERE, "data")
MODULES = ("LPSN", "SeqCode", "GTDB")


def split_list(values):
    out = []
    for v in values or []:
        if v.startswith("@") and os.path.exists(v[1:]):
            with open(v[1:], encoding="utf-8") as f:
                out += [x.strip() for x in f if x.strip() and not x.startswith("#")]
        else:
            out += [x.strip() for x in v.split(",") if x.strip()]
    return out


def find_module_result(datadir, text):
    """'LPSN:Aerococcaceae', a result folder or a lpsn_records.json file."""
    if os.path.exists(text):
        return text
    mod, _, name = text.partition(":")
    if not name or mod not in MODULES:
        sys.exit("ERROR: '%s': give a result folder or MODULE:NAME (MODULE = %s)" % (text, ", ".join(MODULES)))
    base = res_dir(datadir, mod)
    dirs = sorted(os.listdir(base)) if os.path.isdir(base) else []
    t = name.lower().replace(" ", "_")
    hits = [d for d in dirs if d.lower() == t] or [d for d in dirs if d.lower().startswith(t + "_")]
    if len(hits) != 1:
        sys.exit("ERROR: %s result '%s': %s" % (mod, name, "not found" if not hits else
                                                 "several: " + ", ".join(hits)))
    return os.path.join(base, hits[0])


def find_result(datadir, text):
    if os.path.exists(text):
        return text
    t = text.lower().replace(" ", "_")
    results = ncbi.list_results(datadir)
    hits = [d for d in results if os.path.basename(d).lower() == t] or \
           [d for d in results if os.path.basename(d).lower().startswith(t)]
    if len(hits) != 1:
        sys.exit("ERROR: NCBI result '%s': %s" % (text, "not found (see: TGH_NCBI.py list)" if not hits else
                                                  "several: " + ", ".join(os.path.basename(h) for h in hits)))
    return hits[0]


def cmd_local(args):
    log("TG-hunter %s (build %s) - local NCBI database" % (VERSION, BUILD))
    if args.save_key is not None:
        ncbi.save_api_key(args.save_key)
        log("NCBI API key saved (%s)." % ncbi.api_key_file())
        if not args.update:
            return 0
    try:
        info = ncbi.update(args.datadir, mode=args.mode, full=args.full, api_key=args.api_key,
                           keep_files=args.keep_files)
    except Exception as e:
        log("ERROR: %s" % e)
        return 1
    log("Local NCBI: %d genomes, mode %s, built %s, updated %s" % (info["genomes"], info["mode"], info["built"],
                                                                 info["updated"]))
    return 0


def ask_many(count):
    if not interactive():
        log("%d genomes would be fetched; use --yes to allow more than %d." % (count, ncbi.CONFIRM_LIMIT))
        return False
    a = ask("%d genomes will be fetched from NCBI. Continue? [y/N] " % count)
    return a.strip().lower() in ("y", "yes")


def cmd_fetch(args):
    log("TG-hunter %s (build %s) - NCBI fetch" % (VERSION, BUILD))
    if not ncbi.local_info(args.datadir):
        log("ERROR: no local NCBI database (run: TGH_NCBI.py local)")
        return 1
    srcs = [find_module_result(args.datadir, r) for r in split_list(args.results)]
    names = split_list(args.taxon)
    if not srcs and not names:
        log("ERROR: give results (-r) and/or names (-t)")
        return 1
    targets = ncbi.targets_from_results(srcs) + ncbi.targets_from_names(names)
    seen, uniq = set(), []
    for t in targets:
        k = ncbi.name_key(t["name"])
        if k not in seen:
            seen.add(k)
            uniq.append(t)
    targets = uniq
    log("%d taxa (species / subspecies) from %d result(s) and %d name(s)." % (len(targets), len(srcs), len(names)))
    try:
        targets = ncbi.match(args.datadir, targets, genomes=args.genomes, online=not args.offline,
                             api_key=args.api_key, confirm=(lambda n: True) if args.yes else ask_many)
    except Exception as e:
        log("ERROR: %s" % e)
        return 1
    label = args.label or "+".join(sorted({os.path.basename(s).split("_")[0] for s in srcs} |
                                          ({names[0]} if names else set())))[:60]
    out = ncbi.result_dir(args.datadir, label)
    info = ncbi.local_info(args.datadir)
    meta = {"module": "NCBI", "label": label, "sources": srcs, "names": names, "genomes": args.genomes,
            "taxa": len(targets), "with_genome": sum(1 for t in targets if t["genomes"]),
            "local_mode": info.get("mode"), "local_updated": info.get("updated"),
            "date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M")}
    ncbi.save_result(out, targets, meta)
    log("Result: %s" % out)
    return 0


def genome_options(args):
    return {"genomes": args.genomes, "type_kinds": split_list(args.type_kind) or None,
            "levels": split_list(args.level) or None, "min_completeness": args.min_completeness,
            "max_contamination": args.max_contamination, "exclude_atypical": args.exclude_atypical,
            "exclude_mag": args.exclude_mag, "ani_ok": args.ani_ok,
            "pairs": "keep" if args.keep_pairs else "dedup", "rep_only": args.rep_only}


def cmd_export(args):
    meta, targets = ncbi.load_result(find_result(args.datadir, args.input))
    cols = split_list(args.columns) or ncbi.DEFAULT_COLUMNS
    if cols == ["all"]:
        cols = ncbi.COLUMN_KEYS
    bad = [c for c in cols if c not in ncbi.COLUMN_KEYS]
    if bad:
        sys.exit("ERROR: unknown column(s) %s. Available: %s" % (", ".join(bad), ", ".join(ncbi.COLUMN_KEYS)))
    head, rows, styles = ncbi.table(targets, cols, genome_options(args), hide_empty=args.hide_empty)
    fmt = args.format or ("xlsx" if (args.out or "").lower().endswith(".xlsx") else "tsv")
    out = args.out or "NCBI_%s.%s" % (meta["label"], fmt)
    if os.path.dirname(out):
        os.makedirs(os.path.dirname(out), exist_ok=True)
    if fmt == "xlsx":
        write_xlsx(out, head, rows, sheet="NCBI", row_style=styles)
    else:
        write_tsv(out, head, rows)
    accs = [r[cols.index("accession")] for r in rows if "accession" in cols and r[cols.index("accession")].startswith("GC")]
    if accs:
        with open(os.path.splitext(out)[0] + "_accessions.txt", "w") as f:
            f.write("\n".join(accs) + "\n")
    n_gen = len(accs)
    log("%d rows (%d genomes) written to %s" % (len(rows), n_gen, out))
    return 0


def cmd_download(args):
    if os.path.isfile(args.input) and not args.input.endswith(".json"):
        accs = split_list(["@" + args.input])
        names = {}
    else:
        meta, targets = ncbi.load_result(find_result(args.datadir, args.input))
        cols = ["accession", "organism"]
        _, rows, _ = ncbi.table(targets, cols, genome_options(args), hide_empty=True)
        accs = [r[0] for r in rows if r[0].startswith("GC")]
        names = {r[0]: r[1] for r in rows}
    if not accs:
        log("No genome selected.")
        return 1
    log("Downloading %d genomes to %s ..." % (len(accs), args.out))
    done, failed = ncbi.download_genomes(accs, args.out, api_key=args.api_key,
                                         names=names if args.with_names else None)
    log("%d genomes downloaded%s." % (done, "; failed: " + ", ".join(failed) if failed else ""))
    return 0 if not failed else 2


def cmd_list(args):
    info = ncbi.local_info(args.datadir)
    print("# local NCBI database: %s" % ("%d genomes, mode %s, built %s, updated %s"
                                         % (info["genomes"], info["mode"], info["built"], info["updated"])
                                         if info else "none (run: TGH_NCBI.py local)"))
    for d in ncbi.list_results(args.datadir):
        meta, targets = ncbi.load_result(d)
        print("%s\t%d taxa, %d with genomes\tgenomes: %s\t%s" % (os.path.basename(d), meta["taxa"],
                                                                 meta["with_genome"], meta["genomes"], meta["date"]))
    return 0


def add_genome_filters(p):
    p.add_argument("--genomes", choices=["type", "type+ref", "all"], default="all",
                   help="type material only, + reference genomes, or all collected (default: all)")
    p.add_argument("--type-kind", action="append",
                   help="type-material relations to keep: %s" % ", ".join(ncbi.TYPE_KINDS))
    p.add_argument("--level", action="append", help="assembly levels: %s" % ", ".join(ncbi.ASSEMBLY_LEVELS))
    p.add_argument("--min-completeness", type=float, help="lowest CheckM completeness (%%)")
    p.add_argument("--max-contamination", type=float, help="highest CheckM contamination (%%)")
    p.add_argument("--exclude-atypical", action="store_true", help="exclude atypical genomes")
    p.add_argument("--exclude-mag", action="store_true", help="exclude metagenome-assembled genomes")
    p.add_argument("--ani-ok", action="store_true", help="only genomes passing NCBI's ANI taxonomy check")
    p.add_argument("--keep-pairs", action="store_true", help="keep both GCA and GCF of an assembly")
    p.add_argument("--rep-only", action="store_true", help="only the best genome of each taxon")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="TGH_NCBI.py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version="TG-hunter %s (build %s)" % (VERSION, BUILD))
    ap.add_argument("--datadir", default=DEFAULT_DATA, help="TG-hunter data folder (default: %(default)s)")
    ap.add_argument("--api-key", help="NCBI API key (optional: 10 instead of 3 requests per second); "
                                      "default: saved key or $NCBI_API_KEY")
    sub = ap.add_subparsers(dest="cmd", required=True)

    lc = sub.add_parser("local", help="build / update the local NCBI database")
    lc.add_argument("--mode", choices=ncbi.MODES,
                    help="type = type-material + reference genomes (default for a new database); "
                         "refseq = all RefSeq genomes + GenBank type material. Changing the mode rebuilds.")
    lc.add_argument("--full", action="store_true", help="full rebuild (default: add newly released genomes)")
    lc.add_argument("--keep-files", action="store_true", help="keep downloaded assembly summaries")
    lc.add_argument("--save-key", metavar="KEY", help="save an NCBI API key for later runs ('' removes it)")
    lc.add_argument("--update", action="store_true", help="with --save-key: also update the database")
    lc.set_defaults(func=cmd_local)

    f = sub.add_parser("fetch", help="Task 1: match taxa to NCBI genomes")
    f.add_argument("-r", "--results", action="append",
                   help="results of other modules: MODULE:NAME (e.g. LPSN:Aerococcaceae) or a result folder; "
                        "several with commas or repeated")
    f.add_argument("-t", "--taxon", action="append", help="species names; several with commas, or @file")
    f.add_argument("--genomes", choices=["type", "type+ref", "all"], default="type",
                   help="genomes to collect: type material (default), + reference genomes, or all (asks "
                        "before fetching more than %d genomes)" % ncbi.CONFIRM_LIMIT)
    f.add_argument("--offline", action="store_true", help="only the local database (no online name lookup)")
    f.add_argument("--yes", action="store_true", help="do not ask before fetching many genomes")
    f.add_argument("--label", help="name of the result folder")
    f.set_defaults(func=cmd_fetch)

    e = sub.add_parser("export", help="Task 2: filter the genomes and write a table")
    e.add_argument("-i", "--input", required=True, help="NCBI result (name or folder)")
    e.add_argument("-o", "--out", help="output file (default: ./NCBI_<label>.tsv); also <out>_accessions.txt")
    e.add_argument("--format", choices=["tsv", "xlsx"])
    e.add_argument("--hide-empty", action="store_true", help="do not show taxa without genome")
    e.add_argument("--columns", action="append",
                   help="columns or 'all' (default: %s). Available: %s"
                        % (",".join(ncbi.DEFAULT_COLUMNS), ", ".join(ncbi.COLUMN_KEYS)))
    add_genome_filters(e)
    e.set_defaults(func=cmd_export)

    d = sub.add_parser("download", help="download genome FASTA files")
    d.add_argument("-i", "--input", required=True, help="NCBI result (name or folder) or a file of accessions")
    d.add_argument("-o", "--out", required=True, help="output folder")
    d.add_argument("--with-names", action="store_true", help="file names <accession>_<organism>.fna")
    add_genome_filters(d)
    d.set_defaults(func=cmd_download)

    li = sub.add_parser("list", help="list the stored NCBI results and the local database")
    li.set_defaults(func=cmd_list)

    args = ap.parse_args(argv)
    migrate_layout(args.datadir)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
