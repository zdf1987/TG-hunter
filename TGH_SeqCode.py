#!/usr/bin/env python3
"""TG-hunter - SeqCode module (SeqCode Registry, https://registry.seqco.de; no account needed).

Task 1 (fetch):  collect the complete registry information of a taxon (from a chosen highest rank down to a
                 chosen lowest rank), with the type genomes, and store it in the SeqCode data folder.
Task 2 (export): select taxa by status, choose columns and write the table to a folder of your choice.
local:           download all names validly published under the SeqCode (with their type genomes) once,
                 so that later fetches are fast and work offline; run again to update.

Examples
  python3 TGH_SeqCode.py fetch -t Tangaroaeota
  python3 TGH_SeqCode.py fetch -t https://seqco.de/i:49689 --bottom species
  python3 TGH_SeqCode.py local                      (local copy of the SeqCode names; again = update)
  python3 TGH_SeqCode.py list
  python3 TGH_SeqCode.py export -i Tangaroaeota -o out/Tangaroaeota.tsv --status seqcode
"""
import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from lib.common import SEQCODE_RANKS as RANKS, VERSION, BUILD, log, db_dir, migrate_layout                # noqa: E402
from lib import lpsn_core as core                               # noqa: E402
from lib import seqcode as sc                                   # noqa: E402

DEFAULT_DATA = os.path.join(HERE, "data")
MODULE = "SeqCode"


def split_list(values):
    out = []
    for v in values or []:
        if v.startswith("@") and os.path.exists(v[1:]):
            with open(v[1:], encoding="utf-8") as f:
                out += [x.strip() for x in f if x.strip()]
        else:
            out += [x.strip() for x in v.split(",") if x.strip()]
    return out


def backend(args):
    return sc.SeqCodeBackend(os.path.join(db_dir(args.datadir, MODULE), "cache"), delay=args.delay,
                             refresh=args.refresh, offline=getattr(args, "offline", False),
                             genomes=not getattr(args, "no_genomes", False))


def cmd_fetch(args):
    b = backend(args)
    log("TG-hunter %s (build %s) - SeqCode fetch" % (VERSION, BUILD))
    info = sc.mirror_info(args.datadir)
    if info:
        log("Local copy of the SeqCode names: %d names (%s)" % (info["names"], info["date"]))
    done = []
    for q in split_list(args.taxon):
        log("== %s" % q)
        try:
            nodes, failures, ntop = core.fetch_many(b, q, top_rank=args.top, bottom_rank=args.bottom,
                                                    fuzzy=args.fuzzy, rank_hint=args.rank)
        except Exception as e:
            log("ERROR: %s" % e)
            continue
        meta = core.make_meta(b, q, nodes, failures, args.top, args.bottom, module=MODULE)
        if ntop > 1 or args.fuzzy:
            meta["top"] = core.split_prefix(q)[1]
        out = core.result_dir_many(args.datadir, q, nodes, ntop, args.bottom, MODULE, args.fuzzy)
        if args.label:
            # result folder named by the caller (e.g. the Identification page: <analysis>_<input>_<taxon>)
            out = os.path.join(os.path.dirname(out), re.sub(r"[^A-Za-z0-9._-]+", "_", args.label).strip("_"))
            meta["label"] = args.label
        core.save_result(out, nodes, failures, meta, profile=sc.SEQCODE)
        log("Collected %d taxa (%s)." % (len(nodes), b.stats()))
        if failures:
            log("WARNING: %d taxa could not be retrieved (see failures.txt). Run the same command again to "
                "retry them; data already downloaded are taken from the local cache." % len(failures))
        log("Result: %s" % out)
        done.append(out)
    return 0 if done else 1


def cmd_local(args):
    b = backend(args)
    log("TG-hunter %s (build %s) - local copy of the SeqCode Registry names" % (VERSION, BUILD))
    statuses = split_list(args.status) or ["SeqCode"]
    info = sc.mirror(b, args.datadir, statuses=statuses)
    log("Done: %d names, %d failed (%s)." % (info["names"], info["failed"], b.stats()))
    return 0 if not info["failed"] else 1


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
        sys.exit("ERROR: no stored SeqCode result for '%s' (see: TGH_SeqCode.py list)" % text)
    sys.exit("ERROR: several results for '%s':\n  %s" % (text, "\n  ".join(hits)))


def cmd_export(args):
    prof = sc.SEQCODE
    meta, nodes = core.load_result(find_result(args.datadir, args.input))
    cols = split_list(args.columns) if args.columns else prof.default_columns
    if cols == ["all"]:
        cols = prof.column_keys
    bad = [c for c in cols if c not in prof.column_keys]
    if bad:
        sys.exit("ERROR: unknown column(s) %s. Available: %s" % (", ".join(bad), ", ".join(prof.column_keys)))
    nom, tax = split_list(args.status) or None, split_list(args.tax) or None
    for v, allowed in ((nom, prof.nom_cats), (tax, prof.tax_cats)):
        for x in v or []:
            if x not in allowed:
                sys.exit("ERROR: unknown status '%s'. Allowed: %s" % (x, ", ".join(allowed)))
    sel = core.select(nodes, nom=nom, tax=tax, top_rank=args.top, bottom_rank=args.bottom,
                      exclude=split_list(args.exclude), renumber=not args.keep_codes, profile=prof)
    fmt = args.format or ("xlsx" if (args.out or "").lower().endswith(".xlsx") else "tsv")
    out = args.out or "SeqCode_%s.%s" % (meta["top"].replace(" ", "_"), fmt)
    if os.path.dirname(out):
        os.makedirs(os.path.dirname(out), exist_ok=True)
    n = core.export(sel, out, cols, fmt, profile=prof)
    log("%d of %d taxa written to %s" % (n, len(nodes), out))
    return 0


def cmd_list(args):
    info = sc.mirror_info(args.datadir)
    if info:
        print("# local copy: %d names (%s), %s" % (info["names"], ", ".join(info["statuses"]), info["date"]))
    for d in core.list_results(args.datadir, MODULE):
        meta, nodes = core.load_result(d)
        print("%s\t%s %s -> %s\t%d taxa\t%s" % (os.path.basename(d), meta["top_rank"], meta["top"],
                                               meta["bottom_rank"], meta["taxa"], meta["date"]))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="TGH_SeqCode.py", description=__doc__ + "\nRANK: " + ", ".join(RANKS),
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version="TG-hunter %s (build %s)" % (VERSION, BUILD))
    ap.add_argument("--datadir", default=DEFAULT_DATA, help="TG-hunter data folder (default: %(default)s)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fetch", help="Task 1: collect the complete information of a taxon")
    f.add_argument("-t", "--taxon", action="append", required=True,
                   help="Latin name (any rank) or registry link (https://seqco.de/i:<number>); several with "
                        "commas, or @file")
    f.add_argument("--top", choices=RANKS, metavar="RANK", help="highest rank (default: rank of the taxon)")
    f.add_argument("--bottom", choices=RANKS, metavar="RANK", default="species", help="lowest rank (default: species)")
    f.add_argument("--rank", choices=RANKS, metavar="RANK", help="rank of the name, if it exists at several ranks")
    f.add_argument("--label", help="name of the result folder (default: from the taxon and ranks)")
    f.add_argument("--fuzzy", action="store_true",
                   help="fuzzy search: every taxon whose name contains the text (rank from the prefix g__ ..., "
                        "from the name's ending, else genus); all go into one table")
    f.add_argument("--delay", type=float, default=0.5, help="seconds between requests (default: 0.5)")
    f.add_argument("--refresh", action="store_true", help="download again, ignore the local cache")
    f.add_argument("--offline", action="store_true", help="use only the local cache / local copy")
    f.add_argument("--no-genomes", action="store_true", help="do not download the type-genome details")
    f.set_defaults(func=cmd_fetch)

    lc = sub.add_parser("local", help="download / update the local copy of the SeqCode names")
    lc.add_argument("--status", action="append",
                    help="registry status(es) to copy: SeqCode (default), ICNP, ICNafp, automated, valid, public")
    lc.add_argument("--delay", type=float, default=0.5, help="seconds between requests (default: 0.5)")
    lc.add_argument("--refresh", action="store_true", help="download all names again (default: only new ones)")
    lc.set_defaults(func=cmd_local)

    e = sub.add_parser("export", help="Task 2: filter the collected information and write a table")
    e.add_argument("-i", "--input", required=True, help="result folder, lpsn_records.json or taxon name")
    e.add_argument("-o", "--out", help="output file (default: ./SeqCode_<taxon>.tsv)")
    e.add_argument("--format", choices=["tsv", "xlsx"], help="default: tsv (xlsx needs openpyxl)")
    e.add_argument("--status", action="append",
                   help="status to keep: %s (default: all)" % ", ".join(sc.NOM_CATS))
    e.add_argument("--tax", action="append", help="correct, not_correct (default: both)")
    e.add_argument("--columns", action="append",
                   help="columns, or 'all' (default: %s). Available: %s"
                        % (",".join(sc.SEQCODE.default_columns), ", ".join(sc.SEQCODE.column_keys)))
    e.add_argument("--top", choices=RANKS, metavar="RANK", help="highest rank to show")
    e.add_argument("--bottom", choices=RANKS, metavar="RANK", help="lowest rank to show")
    e.add_argument("--exclude", action="append", help="numbers, names or @file of taxa to delete (with child taxa)")
    e.add_argument("--keep-codes", action="store_true", help="keep the original numbers")
    e.set_defaults(func=cmd_export)

    li = sub.add_parser("list", help="list the stored SeqCode results and the local copy")
    li.set_defaults(func=cmd_list)

    args = ap.parse_args(argv)
    migrate_layout(args.datadir)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
