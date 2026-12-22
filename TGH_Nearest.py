#!/usr/bin/env python3
"""TG-hunter - Identification: find the closest type strains of new genomes or 16S rRNA gene sequences.
Only 16S rRNA gene sequences are compared (BLAST+ needed); libraries are built with TGH_Build16S.py.

Round 1 (run): 16S genes are located in genomes (>= 400 bp), all 16S rRNA gene sequences are searched in the selected
       libraries (top 100 hits per library kept; the results file shows, per input, the conclusion and
       the top 30 hits), the overlap of hits between the inputs is computed. Conclusions:
         >= 99.8 %      probably this species (confirm with ANI)
         98.65-99.8 %   this species with some probability (ANI needed)
         94.5-98.65 %   undescribed species (phylogenetic analysis)
         < 94.5 %       possibly a new genus (phylogenetic analysis)
       Inputs given as "name, identity" (accession, Latin name or GTDB placeholder) get the conclusion only.
merge: merge inputs whose hits overlap (they are handled together in round 2).
Round 2 (round2): NCBI genomes of the same taxon that are not in GTDB; their 16S genes are extracted and compared.
       Search scope by the identity to the closest species with a standing name:
         >= 99.8 % species (--strict: genus); 98.65-99.8 % genus (family); 94.5-98.65 % family (order);
         < 94.5 % only with --distant-rank family|order|class|phylum. More than 100 new genomes: only with --yes.
       Inputs without a 16S rRNA gene sequence (name + identity) are not used in round 2.
       Every genome checked is recorded (data/databases/genomes/genome_info.tsv, with its longest 16S) and not
       downloaded again; --keep-genomes also keeps the genome FASTA files.
       The extracted 16S rRNA gene sequences are kept apart; addlib adds them to the library NCBI_new_genomes.

Output: data/results/Identification/<prefix>/<prefix>_NN_<keyword>.<ext>; prefix = input file name, or
job_<n>taxa_<date> for several inputs.

Examples
  python3 TGH_Nearest.py run -i my_genome.fna
  python3 TGH_Nearest.py run -i g1.fna -i g2.fna -i isolates_16S.fasta
  python3 TGH_Nearest.py run -t "GCF_000160075.2, 98.7" -t "Granulicatella sp900000002: 97.5"
  python3 TGH_Nearest.py merge -i job_3taxa_20261216 --threshold 75 --all
  python3 TGH_Nearest.py round2 -i job_3taxa_20261216 [--strict]
  python3 TGH_Nearest.py addlib -i job_3taxa_20261216
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from lib.common import VERSION, BUILD, ask, interactive, log, db_dir, migrate_layout     # noqa: E402
from lib import nearest, ssu16s                                         # noqa: E402

DEFAULT_DATA = os.path.join(HERE, "data")


def libraries(args):
    found = ssu16s.find_libraries(db_dir(args.datadir, "16S"))
    if not args.library:
        return found
    out = []
    for name in args.library:
        for part in name.split(","):
            part = part.strip()
            if os.path.isdir(part) and ssu16s.is_library(part):
                out.append(part)
                continue
            hits = [f for f in found if os.path.basename(f).lower().startswith(part.lower())]
            if len(hits) != 1:
                sys.exit("ERROR: library '%s': %s. Available: %s" % (part, "not found" if not hits else "ambiguous",
                                                                    ", ".join(os.path.basename(f) for f in found)))
            out.append(hits[0])
    return out


def find_analysis(datadir, text):
    if os.path.exists(text):
        return text
    hits = [d for d in nearest.list_analyses(datadir) if os.path.basename(d) == text] or \
           [d for d in nearest.list_analyses(datadir) if os.path.basename(d).startswith(text)]
    if len(hits) != 1:
        sys.exit("ERROR: analysis '%s': %s" % (text, "not found (see: TGH_Nearest.py list)" if not hits else
                                               "several: " + ", ".join(os.path.basename(h) for h in hits)))
    return hits[0]


def cmd_run(args):
    log("TG-hunter %s (build %s) - Identification, round 1" % (VERSION, BUILD))
    texts = []
    for t in args.text or []:
        texts.append(open(t[1:], encoding="utf-8").read() if t.startswith("@") else t)
    for t in args.text_file or []:
        with open(t, encoding="utf-8", errors="replace") as f:
            texts.append(f.read())
    units, problems = nearest.parse_inputs(args.input or [], texts)
    for p in problems:
        log("WARNING: " + p)
    if not units:
        log("ERROR: no input (give FASTA files / tables with -i or 'name, identity' with -t)")
        return 1
    libs = libraries(args)
    if not libs and any(u["kind"] != "name" for u in units):
        log("ERROR: no 16S library (build one: TGH_Build16S.py gtdb / ncbi)")
        return 1
    try:
        an = nearest.round1(args.datadir, units, libs, args.blast_bin, args.threads)
    except Exception as e:
        log("ERROR: %s" % e)
        return 1
    print_summary(an)
    return 0


def print_summary(an):
    log("")
    for u in an.state["units"]:
        c = u.get("closest") or {}
        log("%-28s %s" % (u["id"], u["conclusion"]["en"] + (" [%.2f %%]" % c["identity"]
                                                             if c.get("identity") is not None else "")))
    if an.state.get("overlap"):
        pairs = nearest.overlap_pairs(an.state["overlap"], 25)
        if pairs:
            log("")
            log("Inputs with overlapping hits (merge with: TGH_Nearest.py merge -i %s ...):" % an.state["prefix"])
            for a, b, v, lib in pairs[:20]:
                log("  %-24s %-24s %5.1f %%  (%s)" % (a, b, v, lib))
    log("")
    for f in an.state["files"]:
        log("  %s" % f["file"])


def cmd_merge(args):
    an = nearest.Analysis.load(find_analysis(args.datadir, args.input))
    mats = an.state.get("overlap")
    if not mats:
        log("Nothing to merge (fewer than two inputs with hits).")
        return 0
    pairs = nearest.overlap_pairs(mats, args.threshold)
    if args.list or not (args.all or args.pairs):
        for a, b, v, lib in pairs:
            print("%s\t%s\t%.1f\t%s" % (a, b, v, lib))
        if not pairs:
            log("No pair reaches %d %% overlap." % args.threshold)
        return 0
    chosen = [(a, b) for a, b, _, _ in pairs] if args.all else \
        [tuple(x.strip() for x in p.split(",")) for p in args.pairs]
    groups = nearest.merge_groups(an, chosen)
    for i, g in enumerate(groups, 1):
        log("group %d: %s" % (i, ", ".join(g)))
    for k, v in (an.state.get("group_warnings") or {}).items():
        log("WARNING %s: %s" % (k, v))
    return 0


def cmd_round2(args):
    log("TG-hunter %s (build %s) - Identification, round 2" % (VERSION, BUILD))
    an = nearest.Analysis.load(find_analysis(args.datadir, args.input))

    def confirm(kind, res):
        if not interactive():
            return False
        who = ", ".join(res["members"])
        if kind == "distant":
            a = ask("%s: closest %s %.2f %% (< 94.5 %%): large search, uncertain result. Search anyway by "
                      "family, order, class or phylum? [family/order/class/phylum/N] " % (who, res.get("closest"),
                                                                          res.get("identity") or 0))
            a = a.strip().lower()
            if a in nearest.DISTANT_RANKS:
                res["rank"] = a
                return True
            return False
        a = ask("%s: %d new genomes (> %d): large analysis, uncertain result. Continue? [y/N] "
                  % (who, res["new"], nearest.MAX_NEW))
        return a.strip().lower() in ("y", "yes")
    try:
        results = nearest.round2(args.datadir, an, strict=args.strict, distant=args.distant_rank, force=args.yes,
                                 api_key=args.api_key, blast_bin=args.blast_bin, threads=args.threads,
                                 confirm=confirm, keep_genomes=args.keep_genomes,
                                 only=[x.strip() for g in args.groups or [] for x in g.split(",") if x.strip()] or None)
    except Exception as e:
        log("ERROR: %s" % e)
        return 1
    log("")
    for res in results:
        log("%-30s %s" % (", ".join(res["members"]), res["conclusion"]["en"]))
    st = an.state["round2"]
    if st.get("staged"):
        log("")
        log("16S of %d new genomes kept in %s" % (st["staged"], st["staging"]))
        log("Add them to the library %s with: TGH_Nearest.py addlib -i %s" % (nearest.NEW_LIB, an.state["prefix"]))
    log("")
    for f in an.state["files"]:
        log("  %s" % f["file"])
    return 0


def cmd_addlib(args):
    an = nearest.Analysis.load(find_analysis(args.datadir, args.input))
    st = (an.state.get("round2") or {}).get("staging")
    if not st or not os.path.isdir(st):
        log("Nothing to add (no staged 16S rRNA gene sequences for %s)." % an.state["prefix"])
        return 1
    lib, n, total = nearest.add_to_library(args.datadir, st, args.blast_bin)
    an.state["round2"]["staging"] = None
    an.state["round2"]["added_to"] = lib
    an.save()
    log("%d sequences added; %s now has %d sequences." % (n, lib, total))
    return 0


def cmd_related(args):
    an = nearest.Analysis.load(find_analysis(args.datadir, args.input))
    rel = nearest.related_taxa(an)
    p = nearest.write_related(an, rel)
    for r in rel:
        log("%-28s %-7s GTDB: %-22s LPSN: %-18s SeqCode: %-18s %s" % (
            ", ".join(r["members"]), r.get("rank") or "-", r.get("gtdb") or "-", r.get("latin") or "-",
            r.get("seqcode") or "-", r.get("note") or ""))
    plan = nearest.push_plan(an, rel)
    rec = nearest.write_push_record(an, plan)
    log("")
    script = {"GTDB": "TGH_GTDB.py", "LPSN": "TGH_LPSN.py", "SeqCode": "TGH_SeqCode.py"}
    for row in plan:
        if row["status"] in ("search", "refresh"):
            log("python3 %s fetch -t %s%s" % (script[row["database"]], quote_arg(row["taxon"]),
                                             "  (%s)" % row["note"] if row["status"] == "refresh" else ""))
    log("")
    log("Written: %s" % p)
    log("Push record: %s" % rec)
    return 0


def quote_arg(a):
    import shlex
    return shlex.quote(a)


def cmd_list(args):
    libs = ssu16s.find_libraries(db_dir(args.datadir, "16S"))
    print("# 16S libraries")
    for lib in libs:
        m = ssu16s.manifest(lib)
        print("%s\t%s %s\t%d sequences\t%s" % (os.path.basename(lib), m.get("source"), m.get("version"),
                                              m.get("count", 0), m.get("date")))
    print("# analyses")
    for d in nearest.list_analyses(args.datadir):
        an = nearest.Analysis.load(d)
        print("%s\tround %d\t%d inputs\t%s" % (an.state["prefix"], an.state["round"], len(an.state["units"]),
                                              an.state["created"]))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="TGH_Nearest.py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version="TG-hunter %s (build %s)" % (VERSION, BUILD))
    ap.add_argument("--datadir", default=DEFAULT_DATA, help="TG-hunter data folder (default: %(default)s)")
    ap.add_argument("--blast-bin", help="folder of the BLAST+ programs (default: search PATH)")
    ap.add_argument("--threads", type=int, default=max(1, min(4, os.cpu_count() or 1)), help="BLAST threads")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="round 1: search the 16S libraries")
    r.add_argument("-i", "--input", action="append",
                   help="genome FASTA (> 500 kb), 16S FASTA, or a table of entries (lines 'name<tab|,|:>identity', "
                        "genome accessions GCF_/GCA_, nucleotide accessions NR_/...); repeat for several")
    r.add_argument("-t", "--text", action="append",
                   help="an entry: 'name, identity' (genome / 16S accession, Latin name or GTDB placeholder), a genome "
                        "accession (downloaded) or a nucleotide accession such as NR_025863.1 (downloaded); repeat")
    r.add_argument("-T", "--text-file", action="append",
                   help="file with pasted input (FASTA sequences, 'name, identity' lines or accessions), read like -t")
    r.add_argument("-l", "--library", action="append",
                   help="16S libraries (folder name prefix or path; default: all in <data>/databases/16S)")
    r.set_defaults(func=cmd_run)
    m = sub.add_parser("merge", help="merge inputs with overlapping hits (before round 2)")
    m.add_argument("-i", "--input", required=True, help="analysis (prefix or folder)")
    m.add_argument("--threshold", type=float, default=75, help="overlap (%%) to list / merge (default 75)")
    m.add_argument("--all", action="store_true", help="merge all pairs reaching the threshold")
    m.add_argument("--pairs", action="append", help="'id1,id2' pairs to merge")
    m.add_argument("--list", action="store_true", help="only list the pairs")
    m.set_defaults(func=cmd_merge)
    r2 = sub.add_parser("round2", help="round 2: NCBI genomes of the same taxon that are not in GTDB")
    r2.add_argument("-i", "--input", required=True, help="analysis (prefix or folder)")
    r2.add_argument("--strict", action="store_true", help="search one rank higher (严谨搜索)")
    r2.add_argument("--distant-rank", choices=nearest.DISTANT_RANKS,
                    help="rank to search when the identity is below 94.5 %% (otherwise skipped / asked)")
    r2.add_argument("--yes", action="store_true", help="also analyse more than %d new genomes" % nearest.MAX_NEW)
    r2.add_argument("--keep-genomes", action="store_true",
                    help="keep the downloaded genome FASTA files (data/databases/genomes/fasta); their features and "
                         "16S are always kept")
    r2.add_argument("--api-key", help="NCBI API key (default: saved key)")
    r2.add_argument("--groups", action="append",
                    help="only the groups containing these inputs (comma-separated ids); the other groups keep their "
                         "earlier round-2 results")
    r2.set_defaults(func=cmd_round2)
    al = sub.add_parser("addlib", help="add the 16S of the new genomes (round 2) to the library %s" % nearest.NEW_LIB)
    al.add_argument("-i", "--input", required=True, help="analysis (prefix or folder)")
    al.set_defaults(func=cmd_addlib)
    rl = sub.add_parser("related", help="related taxa to search in GTDB, LPSN and SeqCode: identity >= 97 %% genus "
                                        "(family if < 20 species with Latin names), 94.5-97 %% family (none if < 10 "
                                        "species); < 94.5 %% none; Candidatus best genome: SeqCode one rank higher")
    rl.add_argument("-i", "--input", required=True, help="analysis (prefix or folder)")
    rl.set_defaults(func=cmd_related)
    li = sub.add_parser("list", help="list 16S libraries and analyses")
    li.set_defaults(func=cmd_list)
    args = ap.parse_args(argv)
    migrate_layout(args.datadir)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
