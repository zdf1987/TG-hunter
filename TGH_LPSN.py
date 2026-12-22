#!/usr/bin/env python3
"""TG-hunter - LPSN module.

Task 1 (fetch):  collect the complete LPSN information of a taxon (from a chosen highest
                 rank down to a chosen lowest rank) and store it in the LPSN data folder.
Task 2 (export): select taxa by nomenclatural / taxonomic status, choose columns and
                 write the table to a folder of your choice.

Examples
  python3 TGH_LPSN.py fetch -t Aerococcaceae --bottom species
  python3 TGH_LPSN.py fetch -t https://lpsn.dsmz.de/genus/abiotrophia
  python3 TGH_LPSN.py fetch -t Abiotrophia --top family --bottom genus
  python3 TGH_LPSN.py fetch -t Bacillota --bottom family --source api --user me@mail.org
  python3 TGH_LPSN.py csv --user me@mail.org            (download / update the LPSN CSV file)
  python3 TGH_LPSN.py fetch -t Bacillaceae --csv auto   (use the newest downloaded CSV file)
  python3 TGH_LPSN.py list
  python3 TGH_LPSN.py export -i Aerococcaceae -o ./out/Aerococcaceae.tsv --nom valid --tax correct
"""
import argparse
import getpass
import datetime
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from lib.common import RANKS, VERSION, BUILD, interactive, log, saved_password, db_dir, migrate_layout  # noqa: E402,E501
from lib import lpsn_core as core                               # noqa: E402
from lib.lpsn_csv import LpsnCsv                                # noqa: E402
from lib import lpsn_download                                   # noqa: E402

DEFAULT_DATA = os.path.join(HERE, "data")


def split_list(values):
    out = []
    for v in values or []:
        if v.startswith("@") and os.path.exists(v[1:]):
            with open(v[1:], encoding="utf-8") as f:
                out += [x.strip() for x in f if x.strip()]
        else:
            out += [x.strip() for x in v.split(",") if x.strip()]
    return out


def credentials(args):
    user = args.user or os.environ.get("LPSN_USER", "")
    pw = args.password or os.environ.get("LPSN_PASSWORD", "")
    if args.credentials:
        with open(args.credentials, encoding="utf-8") as f:
            lines = [x.strip() for x in f if x.strip()]
        user, pw = lines[0], lines[1] if len(lines) > 1 else pw
    if user and not pw:
        pw = saved_password(user)          # saved with 'remember the password' in the GUI
    if user and not pw and interactive():
        pw = getpass.getpass("LPSN password for %s: " % user)
    return user, pw


def cmd_fetch(args):
    cache = os.path.join(db_dir(args.datadir, "LPSN"), "cache")
    source = args.source
    user, pw = credentials(args)
    if source == "auto":
        source = "api" if (user and pw) else "web"
    if source == "api":
        if not (user and pw):
            sys.exit("ERROR: the LPSN API needs an account: --user and --password (or LPSN_USER / LPSN_PASSWORD).")
        csv = None
        if not args.api_only:
            # names that are not validly published: from the LPSN download file (an access LPSN allows)
            path = args.csv if args.csv and args.csv != "auto" else lpsn_download.newest_local(csv_folder(args.datadir))
            m = re.search(r"(\d{4}-\d{2}-\d{2})", os.path.basename(path or ""))
            old = not m or (datetime.date.today() - datetime.date.fromisoformat(m.group(1))).days > 30
            if not args.offline and (not path or (old and not (args.csv and args.csv != "auto"))):
                try:
                    path = lpsn_download.update(user, pw, csv_folder(args.datadir)) or path
                except Exception as e:
                    log("note: LPSN download file not updated (%s)" % e)
            if path:
                csv = LpsnCsv(path)
                log("LPSN download file %s: %d names" % (os.path.basename(path), len(csv)))
            else:
                log("WARNING: no LPSN download file: names that are not validly published will be missing")
        backend = core.ApiBackend(cache, user, pw, refresh=args.refresh, web_supplement=args.web_supplement,
                                  delay=args.delay, offline=args.offline, csv=csv)
    else:
        csv = None
        if args.csv == "auto":
            args.csv = lpsn_download.newest_local(csv_folder(args.datadir))
            if not args.csv:
                log("No downloaded LPSN CSV file found (see: TGH_LPSN.py csv); continuing without it.")
        if args.csv:
            csv = LpsnCsv(args.csv)
            log("LPSN CSV file: %d names" % len(csv))
        backend = core.WebBackend(cache, delay=args.delay, refresh=args.refresh, offline=args.offline,
                                  csv=csv, bottom=args.bottom)
    log("TG-hunter %s (build %s) - LPSN fetch (source: %s)" % (VERSION, BUILD, source))
    if (source == "web" or (source == "api" and args.web_supplement)) and not os.environ.get("TGH_NO_LPSN_NOTICE"):
        log("NOTE: TG-hunter has not (yet) obtained LPSN's permission for automated access to its web pages; "
            "LPSN's terms allow automated download only through the API and the download file, or with the "
            "maintainers' permission (https://lpsn.dsmz.de/text/copyright). Use the web pages sparingly, for your "
            "own research, and cite LPSN (CC BY-SA 4.0).")
    done = []
    for q in split_list(args.taxon):
        log("== %s" % q)
        try:
            nodes, failures, ntop = core.fetch_many(backend, q, top_rank=args.top, bottom_rank=args.bottom,
                                                    fuzzy=args.fuzzy, rank_hint=args.rank,
                                                    rep_fetch=not args.no_rep)
        except Exception as e:
            log("ERROR: %s" % e)
            continue
        meta = core.make_meta(backend, q, nodes, failures, args.top, args.bottom)
        if ntop > 1 or args.fuzzy:
            meta["top"] = core.split_prefix(q)[1]
        out = core.result_dir_many(args.datadir, q, nodes, ntop, args.bottom, "LPSN", args.fuzzy)
        if args.label:
            # result folder named by the caller (e.g. the Identification page: <analysis>_<input>_<taxon>)
            out = os.path.join(os.path.dirname(out), re.sub(r"[^A-Za-z0-9._-]+", "_", args.label).strip("_"))
            meta["label"] = args.label
        core.save_result(out, nodes, failures, meta)
        log("Collected %d taxa (%s)." % (len(nodes), backend.stats()))
        if failures:
            log("WARNING: %d taxa could not be retrieved (see failures.txt). Run the same command again "
                "to retry them; pages already downloaded are taken from the local cache." % len(failures))
        log("Result: %s" % out)
        done.append(out)
    return 0 if done else 1


def csv_folder(datadir):
    return os.path.join(db_dir(datadir, "LPSN"), "download")


def cmd_csv(args):
    folder = csv_folder(args.datadir)
    local = lpsn_download.local_files(folder)
    if local:
        log("Local LPSN download file(s): " + ", ".join(os.path.basename(p) for _, p in sorted(local.items())))
    if args.list:
        return 0
    user, pw = credentials(args)
    if not (user and pw):
        sys.exit("ERROR: the LPSN download needs your LPSN account: --user and --password "
                 "(or LPSN_USER / LPSN_PASSWORD).")
    try:
        path = lpsn_download.update(user, pw, folder, force=args.force)
    except Exception as e:
        log("ERROR: %s" % e)
        return 1
    print(path)
    return 0


def find_result(datadir, text):
    if os.path.exists(text):
        return text
    t = text.lower().replace(" ", "_")
    results = core.list_results(datadir)
    exact = [d for d in results if os.path.basename(d).lower() == t]
    if exact:
        return exact[0]
    hits = [d for d in results if os.path.basename(d).lower().startswith(t + "_")]
    if len(hits) == 1:
        return hits[0]
    if not hits:
        sys.exit("ERROR: no stored LPSN result for '%s' (see: TGH_LPSN.py list)" % text)
    sys.exit("ERROR: several results for '%s':\n  %s" % (text, "\n  ".join(hits)))


def cmd_export(args):
    path = find_result(args.datadir, args.input)
    meta, nodes = core.load_result(path)
    cols = split_list(args.columns) if args.columns else core.DEFAULT_COLUMNS
    if cols == ["all"]:
        cols = core.COLUMN_KEYS
    bad = [c for c in cols if c not in core.COLUMN_KEYS]
    if bad:
        sys.exit("ERROR: unknown column(s) %s. Available: %s" % (", ".join(bad), ", ".join(core.COLUMN_KEYS)))
    nom = split_list(args.nom) or None
    tax = split_list(args.tax) or None
    for v, allowed in ((nom, core.NOM_CATS), (tax, core.TAX_CATS)):
        for x in v or []:
            if x not in allowed:
                sys.exit("ERROR: unknown status '%s'. Allowed: %s" % (x, ", ".join(allowed)))
    sel = core.select(nodes, nom=nom, tax=tax, top_rank=args.top, bottom_rank=args.bottom,
                      exclude=split_list(args.exclude), renumber=not args.keep_codes, dedup=args.dedup)
    fmt = args.format or ("xlsx" if (args.out or "").lower().endswith(".xlsx") else "tsv")
    out = args.out or "LPSN_%s.%s" % (meta["top"].replace(" ", "_"), fmt)
    if os.path.dirname(out):
        os.makedirs(os.path.dirname(out), exist_ok=True)
    n = core.export(sel, out, cols, fmt)
    log("%d of %d taxa written to %s" % (n, len(nodes), out))
    return 0


def cmd_list(args):
    for d in core.list_results(args.datadir):
        meta, nodes = core.load_result(d)
        print("%s\t%s %s -> %s\t%d taxa\t%s\t%s" % (os.path.basename(d), meta["top_rank"], meta["top"],
                                                   meta["bottom_rank"], meta["taxa"], meta["source"], meta["date"]))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="TGH_LPSN.py", description=__doc__ + "\nRANK: " + ", ".join(RANKS),
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version="TG-hunter %s (build %s)" % (VERSION, BUILD))
    ap.add_argument("--datadir", default=DEFAULT_DATA, help="TG-hunter data folder (default: %(default)s)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fetch", help="Task 1: collect the complete information of a taxon")
    f.add_argument("-t", "--taxon", action="append", required=True,
                   help="Latin name (any rank, from species up to domain; a rank prefix such as g__ may be added) "
                        "or LPSN URL; repeat or use commas for several taxa, or @file with one per line")
    f.add_argument("--top", choices=RANKS, metavar="RANK", help="highest rank (default: rank of the given taxon)")
    f.add_argument("--bottom", choices=RANKS, metavar="RANK", default="species", help="lowest rank (default: species)")
    f.add_argument("--rank", choices=RANKS, metavar="RANK", help="rank of the given name, if the name exists at several ranks")
    f.add_argument("--label", help="name of the result folder (default: from the taxon and ranks)")
    f.add_argument("--fuzzy", action="store_true",
                   help="fuzzy search: every taxon whose name contains the text (rank from the prefix g__ ..., "
                        "from the name's ending, else genus); all go into one table")
    f.add_argument("--source", choices=["auto", "web", "api"], default="auto",
                   help="web pages (no account) or LPSN API (account); auto = api if an account is given")
    f.add_argument("--user", help="LPSN API account (e-mail); or environment variable LPSN_USER")
    f.add_argument("--password", help="LPSN API password; or LPSN_PASSWORD; asked for if missing")
    f.add_argument("--credentials", help="file with the API e-mail on line 1 and the password on line 2")
    f.add_argument("--api-only", action="store_true",
                   help="API source: only the API (validly published names); no names from the download file")
    f.add_argument("--web-supplement", action="store_true",
                   help="API source: also read the child lists of higher taxa from the LPSN web pages (adds names "
                        "that are not validly published above species; automated access to the web pages needs "
                        "LPSN's permission)")
    f.add_argument("--csv", help="LPSN download file (lpsn_gss_*.csv) to save web requests for species; "
                                 "'auto' = the newest file downloaded with the 'csv' command")
    f.add_argument("--delay", type=float, default=1.0, help="seconds between web requests (default: 1)")
    f.add_argument("--refresh", action="store_true", help="download again, ignore the local cache")
    f.add_argument("--offline", action="store_true", help="use only the local cache (web source)")
    f.add_argument("--no-rep", action="store_true",
                   help="do not download type taxa to find representative type species")
    f.set_defaults(func=cmd_fetch)

    e = sub.add_parser("export", help="Task 2: filter the collected information and write a table")
    e.add_argument("-i", "--input", required=True, help="result folder, lpsn_records.json or taxon name")
    e.add_argument("-o", "--out", help="output file (default: ./LPSN_<taxon>.tsv)")
    e.add_argument("--format", choices=["tsv", "xlsx"], help="default: tsv (xlsx needs openpyxl)")
    e.add_argument("--nom", action="append",
                   help="nomenclatural status to keep: %s (default: all)" % ", ".join(core.NOM_CATS))
    e.add_argument("--tax", action="append",
                   help="taxonomic status to keep: %s (default: all)" % ", ".join(core.TAX_CATS))
    e.add_argument("--columns", action="append",
                   help="columns, or 'all' (default: %s). Available: %s"
                        % (",".join(core.DEFAULT_COLUMNS), ", ".join(core.COLUMN_KEYS)))
    e.add_argument("--top", choices=RANKS, metavar="RANK", help="highest rank to show")
    e.add_argument("--bottom", choices=RANKS, metavar="RANK", help="lowest rank to show")
    e.add_argument("--exclude", action="append",
                   help="numbers (e.g. 1.2), names or @file of taxa to delete (with their child taxa)")
    e.add_argument("--dedup", action="store_true",
                   help="remove synonyms and misspellings whose correct name is also in the table "
                        "(their child taxa are kept)")
    e.add_argument("--keep-codes", action="store_true", help="keep the original numbers instead of renumbering")
    e.set_defaults(func=cmd_export)

    c = sub.add_parser("csv", help="download / update the LPSN download file (needs your LPSN account)")
    c.add_argument("--user", help="LPSN account (e-mail); or LPSN_USER")
    c.add_argument("--password", help="password; or LPSN_PASSWORD; asked for if missing")
    c.add_argument("--credentials", help="file with the e-mail on line 1 and the password on line 2")
    c.add_argument("--force", action="store_true", help="download again even if the newest file is there")
    c.add_argument("--list", action="store_true", help="only list the local files")
    c.set_defaults(func=cmd_csv)

    l = sub.add_parser("list", help="list the stored LPSN results")
    l.set_defaults(func=cmd_list)

    args = ap.parse_args(argv)
    migrate_layout(args.datadir)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
