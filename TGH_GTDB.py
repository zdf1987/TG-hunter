#!/usr/bin/env python3
"""TG-hunter - GTDB module (Genome Taxonomy Database, https://gtdb.ecogenomic.org).

local:           download the latest GTDB release (metadata of all genomes, species clusters, synonyms;
                 about 330 MB) and build the local index. Run again to update (only when a new release is out).
Task 1 (fetch):  collect a taxon from a chosen highest rank down to a chosen lowest rank ('genome' = every
                 genome of each species cluster), from the local index.
Task 2 (export): select taxa / genomes (type-strain genomes, representatives, all; Latin names only;
                 quality), choose columns and write the table to a folder of your choice.

Examples
  python3 TGH_GTDB.py local
  python3 TGH_GTDB.py fetch -t f__Aerococcaceae                    (down to every genome)
  python3 TGH_GTDB.py fetch -t g__Bacillus --bottom species        (Bacillus, Bacillus_A, Bacillus_B ...)
  python3 TGH_GTDB.py fetch -t p__Bacillota --bottom family --rep quality
  python3 TGH_GTDB.py export -i Aerococcaceae -o out/A.tsv --genomes type --min-completeness 95 --latin
"""
import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from lib.common import GTDB_RANKS as RANKS, VERSION, BUILD, log, migrate_layout      # noqa: E402
from lib import lpsn_core as core                                    # noqa: E402
from lib import gtdb                                                 # noqa: E402

DEFAULT_DATA = os.path.join(HERE, "data")
MODULE = "GTDB"


def split_list(values):
    out = []
    for v in values or []:
        if v.startswith("@") and os.path.exists(v[1:]):
            with open(v[1:], encoding="utf-8") as f:
                out += [x.strip() for x in f if x.strip()]
        else:
            out += [x.strip() for x in v.split(",") if x.strip()]
    return out


def cmd_local(args):
    log("TG-hunter %s (build %s) - local GTDB index" % (VERSION, BUILD))
    try:
        info = gtdb.update(args.datadir, mirror=args.mirror, force=args.force, keep_files=args.keep_files)
    except Exception as e:
        log("ERROR: %s" % e)
        return 1
    log("Local GTDB: release %s, %d genomes (%s)" % (info["version"], info["genomes"], info["date"]))
    return 0


def cmd_fetch(args):
    log("TG-hunter %s (build %s) - GTDB fetch" % (VERSION, BUILD))
    try:
        b = gtdb.GtdbBackend(args.datadir, rep_mode=args.rep)
    except Exception as e:
        log("ERROR: %s" % e)
        return 1
    log("Local GTDB index: release %s" % b.version)
    done = []
    for q in split_list(args.taxon):
        log("== %s" % q)
        try:
            nodes, failures, ntop = core.fetch_many(b, q, top_rank=args.top, bottom_rank=args.bottom,
                                                    fuzzy=args.fuzzy)
        except Exception as e:
            log("ERROR: %s" % e)
            continue
        meta = core.make_meta(b, q, nodes, failures, args.top, args.bottom, module=MODULE)
        meta.update(release=b.version, rep_mode=args.rep)
        if ntop > 1 or args.fuzzy:
            meta["top"] = core.split_prefix(q)[1]
        out = core.result_dir_many(args.datadir, q, nodes, ntop, args.bottom, MODULE, args.fuzzy)
        if args.label:
            # result folder named by the caller (e.g. the Identification page: <analysis>_<input>_<taxon>)
            out = os.path.join(os.path.dirname(out), re.sub(r"[^A-Za-z0-9._-]+", "_", args.label).strip("_"))
            meta["label"] = args.label
        meta["taxa"] = len(nodes)
        core.save_result(out, nodes, failures, meta, profile=gtdb.GTDB)
        n_gen = sum(1 for n in nodes if n["rank"] == "genome")
        log("Collected %d taxa%s (%s)." % (len(nodes) - n_gen, " and %d genomes" % n_gen if n_gen else "", b.stats()))
        log("Result: %s" % out)
        done.append(out)
    return 0 if done else 1


def find_result(datadir, text):
    if os.path.exists(text):
        return text
    t = text.lower().replace(" ", "_")
    results = core.list_results(datadir, MODULE)
    exact = [d for d in results if os.path.basename(d).lower() == t]
    if exact:
        return exact[0]
    hits = [d for d in results if os.path.basename(d).lower().startswith(t + "_")]
    if len(hits) == 1:
        return hits[0]
    if not hits:
        sys.exit("ERROR: no stored GTDB result for '%s' (see: TGH_GTDB.py list)" % text)
    sys.exit("ERROR: several results for '%s':\n  %s" % (text, "\n  ".join(hits)))


GENOME_CHOICE = {"type": ["type"], "rep": ["rep"], "all": ["type", "rep", "other"]}


def cmd_export(args):
    prof = gtdb.GTDB
    meta, nodes = core.load_result(find_result(args.datadir, args.input))
    cols = split_list(args.columns) if args.columns else prof.default_columns
    if cols == ["all"]:
        cols = prof.column_keys
    bad = [c for c in cols if c not in prof.column_keys]
    if bad:
        sys.exit("ERROR: unknown column(s) %s. Available: %s" % (", ".join(bad), ", ".join(prof.column_keys)))
    keep = gtdb.quality_filter(args.min_completeness, args.max_contamination,
                               split_list(args.level) or None, split_list(args.kind) or None)
    sel = core.select(nodes, nom=["latin"] if args.latin else None, tax=GENOME_CHOICE[args.genomes],
                      top_rank=args.top, bottom_rank=args.bottom, exclude=split_list(args.exclude),
                      renumber=True, profile=prof, keep=keep, hide_empty=args.hide_empty)
    fmt = args.format or ("xlsx" if (args.out or "").lower().endswith(".xlsx") else "tsv")
    out = args.out or "GTDB_%s.%s" % (meta["top"].replace(" ", "_"), fmt)
    if os.path.dirname(out):
        os.makedirs(os.path.dirname(out), exist_ok=True)
    n = core.export(sel, out, cols, fmt, profile=prof)
    log("%d of %d rows written to %s" % (n, len(nodes), out))
    return 0


def cmd_list(args):
    info = gtdb.local_info(args.datadir)
    print("# local GTDB index: %s" % ("release %s, %d genomes (%s)" % (info["version"], info["genomes"], info["date"])
                                      if info else "none (run: TGH_GTDB.py local)"))
    for d in core.list_results(args.datadir, MODULE):
        meta, nodes = core.load_result(d)
        print("%s\t%s %s -> %s\t%d rows\trelease %s\t%s" % (os.path.basename(d), meta["top_rank"], meta["top"],
                                                           meta["bottom_rank"], meta["taxa"], meta.get("release", ""),
                                                           meta["date"]))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="TGH_GTDB.py", description=__doc__ + "\nRANK: " + ", ".join(RANKS),
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version="TG-hunter %s (build %s)" % (VERSION, BUILD))
    ap.add_argument("--datadir", default=DEFAULT_DATA, help="TG-hunter data folder (default: %(default)s)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    lc = sub.add_parser("local", help="download / update the local GTDB index (latest release)")
    lc.add_argument("--mirror", choices=sorted(gtdb.MIRRORS), default="au",
                    help="au = University of Queensland (default), dk = Aalborg University")
    lc.add_argument("--force", action="store_true", help="download and index again even if up to date")
    lc.add_argument("--keep-files", action="store_true", help="keep the downloaded metadata files")
    lc.set_defaults(func=cmd_local)

    f = sub.add_parser("fetch", help="Task 1: collect a taxon from the local index")
    f.add_argument("-t", "--taxon", action="append", required=True,
                   help="GTDB name, case-insensitive, with or without rank prefix (d__ ... s__; needed only if "
                        "the name exists at several ranks): Bacillus finds Bacillus, Bacillus_A, Bacillus_B ...; "
                        "Bacillus_A only that genus; * and ? are wildcards; or a genome accession (its species). "
                        "Several with commas, or @file")
    f.add_argument("--top", choices=RANKS[:-1], metavar="RANK", help="highest rank (default: rank of the taxon)")
    f.add_argument("--bottom", choices=RANKS, metavar="RANK", default="genome",
                   help="lowest rank (default: genome = every genome)")
    f.add_argument("--label", help="name of the result folder (default: from the taxon and ranks)")
    f.add_argument("--fuzzy", action="store_true",
                   help="fuzzy search: every taxon whose name contains the text (rank from the prefix, from the "
                        "name's ending, else genus); all go into one table")
    f.add_argument("--rep", choices=["name", "quality"], default="name",
                   help="representative of taxa above genus: 'name' = type species of the type genus (found from "
                        "the name; falls back to quality), 'quality' = genome of the highest quality (default: name)")
    f.set_defaults(func=cmd_fetch)

    e = sub.add_parser("export", help="Task 2: filter the collected information and write a table")
    e.add_argument("-i", "--input", required=True, help="result folder, lpsn_records.json or taxon name")
    e.add_argument("-o", "--out", help="output file (default: ./GTDB_<taxon>.tsv)")
    e.add_argument("--format", choices=["tsv", "xlsx"], help="default: tsv (xlsx needs openpyxl)")
    e.add_argument("--genomes", choices=["type", "rep", "all"], default="all",
                   help="genome rows: type-strain genomes, GTDB representatives, or all (default: all)")
    e.add_argument("--latin", action="store_true", help="only taxa with Latin names (no placeholder names)")
    e.add_argument("--hide-empty", action="store_true",
                   help="do not show taxa without any genome left after the genome filters")
    e.add_argument("--min-completeness", type=float, help="genomes: lowest CheckM2 completeness (%%)")
    e.add_argument("--max-contamination", type=float, help="genomes: highest CheckM2 contamination (%%)")
    e.add_argument("--level", action="append", help="genomes: assembly levels to keep: %s" % ", ".join(gtdb.ASSEMBLY_LEVELS))
    e.add_argument("--kind", action="append", help="genomes: kinds to keep: %s" % ", ".join(gtdb.KINDS))
    e.add_argument("--columns", action="append",
                   help="columns, or 'all' (default: %s). Available: %s"
                        % (",".join(gtdb.GTDB.default_columns), ", ".join(gtdb.GTDB.column_keys)))
    e.add_argument("--top", choices=RANKS, metavar="RANK", help="highest rank to show")
    e.add_argument("--bottom", choices=RANKS, metavar="RANK", help="lowest rank to show")
    e.add_argument("--exclude", action="append", help="numbers, names or @file of rows to delete (with child rows)")
    e.set_defaults(func=cmd_export)

    li = sub.add_parser("list", help="list the stored GTDB results and the local index")
    li.set_defaults(func=cmd_list)

    args = ap.parse_args(argv)
    migrate_layout(args.datadir)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
