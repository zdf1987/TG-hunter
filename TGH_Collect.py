#!/usr/bin/env python3
"""TG-hunter - Collect genomes: integrate the GTDB / LPSN / SeqCode results pushed for identified inputs and the
new NCBI genomes of step 2 into one table (one row per genome).

  python3 TGH_Collect.py list                                   input groups of all identification analyses
  python3 TGH_Collect.py files -g "job_x|isoA"                  result files of their pushes
  python3 TGH_Collect.py merge -g "job_x|isoA" [-g ...] [--add exported.tsv] [--skip FILE]
                         [--format xlsx] [-o out.tsv]
      all rows and columns, arranged by classification; filters in the GUI table window; genomes of type strains
      that no source file holds are looked up in NCBI (cached 30 days; --no-type-lookup: no network)
  python3 TGH_Collect.py ani -g "job_x|isoA" [--min-16s 400] [--genome isoA=genome.fna] [--threads 2]
  python3 TGH_Collect.py download -t table.tsv [--name NAME] [--types genome,protein,gff,cds,gbff]
  python3 TGH_Collect.py datasets                               downloaded genome datasets
"""
import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib.common import VERSION, BUILD, log, write_tsv, write_xlsx                    # noqa: E402
from lib import collect                                                               # noqa: E402

DEFAULT_DATA = os.path.join(HERE, "data")


def selected_files(args, groups):
    files = [f for f in collect.group_files(args.datadir, groups)
             if f["exists"] and f["path"] not in (args.skip or [])]
    for p in args.add or []:
        src = args.source
        m = re.match(r"^(GTDB|LPSN|SeqCode)=(.+)$", p)
        if m:
            src, p = m.group(1), m.group(2)
        src = src or collect.guess_source(p)
        if not src:
            sys.exit("source of %s unknown: use --source GTDB|LPSN|SeqCode" % p)
        files.append({"path": os.path.abspath(p), "source": src, "label": "%s: %s" % (src, os.path.basename(p)),
                      "kind": "table", "exists": True})
    return files


def pick_groups(datadir, wanted):
    groups = collect.list_groups(datadir)
    out = []
    for w in wanted:
        hit = [g for g in groups if g["id"] == w or g["label"] == w]
        if not hit:
            sys.exit("unknown input group: %s (see: TGH_Collect.py list)" % w)
        out += hit
    return out


def cmd_list(args):
    for g in collect.list_groups(args.datadir):
        print("%s\t%s" % (g["id"], "pushed" if g["pushed"] else "not pushed yet"))
    return 0


def cmd_files(args):
    for f in collect.group_files(args.datadir, pick_groups(args.datadir, args.group)):
        print("%s\t%s\t%s" % (f["source"], f["path"] if f.get("kind") != "ncbi" else f["label"],
                              "" if f["exists"] else "MISSING (fetch it on its page)"))
    return 0


def cmd_merge(args):
    log("TG-hunter %s (build %s) - Collect genomes" % (VERSION, BUILD))
    groups = pick_groups(args.datadir, args.group)
    files = selected_files(args, groups)
    h, rows, notes, cmeta, rmeta = collect.collect(args.datadir, groups, files, args.blast_bin,
                                                   type_lookup=not args.no_type_lookup,
                                                   api_key=getattr(args, "api_key", None),
                                                   primary=args.primary.upper())
    if args.out:
        (write_xlsx(args.out, h, rows, sheet="merged") if args.out.endswith(".xlsx") else write_tsv(args.out, h, rows))
        p = args.out
    else:
        p = collect.save(args.datadir, groups, files, h, rows, notes, cmeta, rmeta, args.format)
    log("Written: %s" % p)
    return 0


def cmd_download(args):
    log("TG-hunter %s (build %s) - genome dataset" % (VERSION, BUILD))
    name = args.name or os.path.basename(args.table).rsplit(".", 1)[0].replace("_merged", "")
    out, man = collect.download_dataset(args.datadir, args.table, name, args.types.split(","), args.api_key)
    return 0 if man["done"] + man["local"] else 1


def cmd_ani(args):
    log("TG-hunter %s (build %s) - ANI for genomes without 16S rRNA gene" % (VERSION, BUILD))
    groups = pick_groups(args.datadir, args.group)
    for item in args.genome or []:
        if "=" not in item:
            sys.exit("--genome INPUT=FILE")
        inp, path = item.split("=", 1)
        if not os.path.exists(path):
            sys.exit("genome file not found: %s" % path)
        for g in groups:
            if inp in g["members"]:
                an = collect.nearest.Analysis.load(g["analysis"])
                collect.set_input_genome(args.datadir, an, inp, path)
    n = collect.run_ani(args.datadir, groups, selected_files(args, groups), args.min_16s, args.threads,
                        args.blast_bin, args.api_key)
    log("%d ANI values calculated" % n)
    return 0


def cmd_datasets(args):
    for d in collect.list_datasets(args.datadir):
        print("%s\t%s\t%d genomes, %d downloaded, %d already local\t%s" % (
            d["name"], d["date"], d["genomes"], d.get("done", 0), d.get("local", 0), ",".join(d["types"])))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datadir", default=DEFAULT_DATA, help="TG-hunter data folder (default: %(default)s)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list")
    p = sub.add_parser("files")
    p.add_argument("-g", "--group", action="append", required=True, help="input group id (see list)")
    p = sub.add_parser("merge")
    p.add_argument("-g", "--group", action="append", required=True, help="input group id (see list)")
    p.add_argument("--add", action="append", help="exported table of a page (.tsv / .csv / .xlsx); SOURCE=path to give its source")
    p.add_argument("--source", choices=["GTDB", "LPSN", "SeqCode"], help="source of the --add files")
    p.add_argument("--skip", action="append", help="pushed result file not to use")
    p.add_argument("--format", choices=["tsv", "xlsx"], default="tsv")
    p.add_argument("--blast-bin")
    p.add_argument("-o", "--out")
    p.add_argument("--no-type-lookup", action="store_true",
                   help="do not look up in NCBI the genomes of type strains that no source file holds (no network)")
    p.add_argument("--primary", choices=["gtdb", "lpsn"], default="lpsn", type=str.lower,
                   help="classification the table follows: gtdb = genomes in their GTDB species, species "
                        "names of GTDB first; lpsn (default) = species names of LPSN first, every LPSN name (synonyms too) "
                        "with the genome of its type strain, other genomes in the species of their GTDB cluster")
    p = sub.add_parser("download", help="download the genomes of a (merged / filtered) table")
    p.add_argument("-t", "--table", required=True, help="table with a 'Genome accession' column")
    p.add_argument("--name", help="dataset name (default: table name)")
    p.add_argument("--types", default="genome", help="genome,protein,gff,cds,gbff (default genome)")
    p.add_argument("--api-key")
    sub.add_parser("datasets", help="list the genome datasets")
    p = sub.add_parser("ani", help="ANI between input genomes and genomes without a 16S rRNA gene")
    p.add_argument("-g", "--group", action="append", required=True, help="input group id (see list)")
    p.add_argument("--add", action="append", help="imported table (as for merge)")
    p.add_argument("--source", choices=["GTDB", "LPSN", "SeqCode"])
    p.add_argument("--skip", action="append", help="file not to use (as for merge)")
    p.add_argument("--min-16s", type=int, default=400,
                   help="genomes without a 16S rRNA gene of at least this length (bp; default 400)")
    p.add_argument("--genome", action="append", help="INPUT=FILE: genome of an input given as 16S or name")
    p.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 2) - 1),
                   help="pairs calculated at the same time (default: number of processors - 1)")
    p.add_argument("--blast-bin")
    p.add_argument("--api-key")
    args = ap.parse_args(argv)
    return {"list": cmd_list, "files": cmd_files, "merge": cmd_merge, "download": cmd_download,
            "datasets": cmd_datasets, "ani": cmd_ani}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
