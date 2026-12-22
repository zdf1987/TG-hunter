#!/usr/bin/env python3
"""TG-hunter (Taxonomy-based Genome Hunter) - Toolbox.

  python3 TGH_Tools.py ani -i g1.fna g2.fna.gz -d genomes/ [-a GCF_000160075.2 ...] -o out/ [--prefix ANI]
                       [--one NAME [--one NAME ...]] [--threads 4] [--format xlsx] [--list]
      two-way ANI (enveomics ani.rb method) of all pairs (matrix) or of the --one genomes against all others
      (one vs. many; the other side is always the whole list). Output: <prefix>_pairs.tsv (raw results) and
      <prefix>_matrix.tsv (upper half ANI, lower half AF = matching fragments / fragments of the smaller genome).
      Pairs are cached (data/databases/genomes/ani_pairs.tsv, by file content) and never calculated twice.
      --list only shows the genomes and their names (for --one).

  python3 TGH_Tools.py genomes -t table.tsv [-t result_folder ...] [-n "Abiotrophia, GCF_000160075.2"]
                       -o out/ [--name species,strain,accession | --template "Species-Strain"] [--sep _]
                       [--types genome,protein,gff,cds,gbff] [--no-lpsn]
      genome files of the rows (local copies, else downloaded). Higher taxa: type genus > type species >
      type strain > its genome (type species from the table, else LPSN); GTDB tables: the representative genome
      in the table. Output: <name><suffix> files, manifest.tsv, failed.tsv.

  python3 TGH_Tools.py 16s -t table.tsv [-n "Aerococcus viridans"] -o out/16S.fasta [--name ... | --template ...]
                       [--all-copies] [--separate] [--no-lpsn] [--no-genomes]
      16S rRNA gene sequences: 16S accession in the table, page-3.0 16S list, local 16S libraries, LPSN type strain 16S
      (higher taxa: type genus > type species > type strain), else extracted from the genome.

  python3 TGH_Tools.py rename -t names.tsv --from "Genome accession" --to "Species-Strain" -f tree.nwk [-f ...]
                       [--format auto|newick|nexus|phyloxml|fasta|phylip|clustal|stockholm|table|itol|svg|text]
                       [--exact] [--sep _] [--sep-old _] [-o folder] [--dry-run]
      new files <name>_renamed<ext> + _report.tsv; the originals are not changed. Fuzzy by default (case,
      space/_ and accession versions ignored; a name in the file matches if it contains the old name or the
      other way round; the longest old name wins).
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib.common import VERSION, BUILD, log                                           # noqa: E402
from lib import toolbox                                                              # noqa: E402

DEFAULT_DATA = os.path.join(HERE, "data")


def read_list(path):
    with open(path, encoding="utf-8-sig") as f:
        return [x.strip() for x in f if x.strip()]


def cmd_ani(args):
    log("TG-hunter %s (build %s) - ANI" % (VERSION, BUILD))
    paths = []
    for p in args.input or []:
        paths += read_list(p[1:]) if p.startswith("@") else [p]
    accs = []
    for a in args.accession or []:
        accs += read_list(a[1:]) if a.startswith("@") else [x for x in a.replace(",", " ").split() if x]
    genomes = toolbox.gather_genomes(paths, args.dir or [], accs, args.datadir, args.api_key)
    if len(genomes) < 2:
        sys.exit("at least two genomes are needed (found %d)" % len(genomes))
    if args.list:
        for g in genomes:
            print("%s\t%s" % (g["name"], g["path"]))
        return 0
    names = {g["name"] for g in genomes}
    bad = [x for x in args.one or [] if x not in names]
    if bad:
        sys.exit("--one: not in the genome list: %s (names: see --list)" % ", ".join(bad))
    toolbox.run(genomes, args.one, args.out, args.prefix, args.threads, args.blast_bin, args.datadir, args.format)
    return 0


def name_fields(args):
    from lib import toolbox as tb
    if args.template:
        return tb.parse_template(args.template)
    return [x.strip() for x in (args.name or "species,strain,accession").split(",") if x.strip()]


def cmd_genomes(args):
    log("TG-hunter %s (build %s) - genome sequence retrieval" % (VERSION, BUILD))
    es = toolbox.read_entries(args.table or [], "\n".join(args.names or []).replace(",", "\n"))
    if not es:
        sys.exit("nothing to extract (no table rows / names)")
    try:
        toolbox.extract_genomes(es, args.out, args.datadir, name_fields(args), args.sep,
                                [t.strip() for t in args.types.split(",")], args.api_key, not args.no_lpsn)
    except ValueError as e:
        sys.exit("ERROR: %s" % e)
    return 0


def cmd_16s(args):
    log("TG-hunter %s (build %s) - 16S rRNA gene sequence retrieval" % (VERSION, BUILD))
    es = toolbox.read_entries(args.table or [], "\n".join(args.names or []).replace(",", "\n"))
    if not es:
        sys.exit("nothing to extract (no table rows / names)")
    try:
        toolbox.extract_16s(es, args.out, args.datadir, name_fields(args), args.sep, args.all_copies, args.separate,
                            not args.no_lpsn, not args.no_genomes, args.blast_bin, args.api_key)
    except ValueError as e:
        sys.exit("ERROR: %s" % e)
    return 0


def cmd_rename(args):
    log("TG-hunter %s (build %s) - name replacement" % (VERSION, BUILD))
    try:
        toolbox.rename_files(args.table, args.file, toolbox.parse_template(getattr(args, "from")),
                             toolbox.parse_template(args.to), args.format, args.sep_old, args.sep, not args.exact,
                             args.out, args.suffix, args.dry_run)
    except ValueError as e:
        sys.exit("ERROR: %s" % e)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version="TG-hunter %s (build %s)" % (VERSION, BUILD))
    ap.add_argument("--datadir", default=DEFAULT_DATA, help="TG-hunter data folder (default: %(default)s)")
    ap.add_argument("--api-key", help="NCBI API key (default: saved key or $NCBI_API_KEY)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("ani", help="ANI matrix or one vs. many")
    p.add_argument("-i", "--input", nargs="+", help="genome files or folders (@file = list of paths)")
    p.add_argument("-d", "--dir", nargs="+", help="folders: all FASTA files in them (not in subfolders)")
    p.add_argument("-a", "--accession", nargs="+", help="genome accessions (local copy or downloaded; @file)")
    p.add_argument("--one", action="append", help="genome name of the 'one' side (repeat for several); "
                                                  "default: all = matrix")
    p.add_argument("-o", "--out", default=".", help="output folder")
    p.add_argument("--prefix", default="ANI")
    p.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    p.add_argument("--format", choices=["tsv", "xlsx"], default="tsv", help="xlsx: also a coloured Excel file")
    p.add_argument("--blast-bin")
    p.add_argument("--list", action="store_true", help="only list the genomes and their names")
    p.set_defaults(func=cmd_ani)
    for cmd, fn, out_help in (("genomes", cmd_genomes, "output folder"), ("16s", cmd_16s, "output FASTA file")):
        p = sub.add_parser(cmd, help="genome sequence retrieval" if cmd == "genomes" else "16S rRNA gene sequence retrieval")
        p.add_argument("-t", "--table", nargs="+", help="tables, page result folders or lists")
        p.add_argument("-n", "--names", nargs="+", help="names / accessions (commas allowed)")
        p.add_argument("-o", "--out", required=True, help=out_help)
        p.add_argument("--name", help="parts of the names: species, strain, accession (default: all three)")
        p.add_argument("--template", help="column headers 'Header1-Header2-…' (instead of --name)")
        p.add_argument("--sep", default="_", help="separator in names (default _)")
        p.add_argument("--no-lpsn", action="store_true", help="do not ask LPSN for type taxa / type strains")
        p.set_defaults(func=fn)
        if cmd == "genomes":
            p.add_argument("--types", default="genome", help="genome,protein,gff,cds,gbff")
        else:
            p.add_argument("--all-copies", action="store_true", help="all 16S copies (default: the longest)")
            p.add_argument("--separate", action="store_true", help="also one FASTA file per entry")
            p.add_argument("--no-genomes", action="store_true", help="do not extract 16S from genomes")
            p.add_argument("--blast-bin")
    p = sub.add_parser("rename", help="replace names in trees, alignments, tables …")
    p.add_argument("-t", "--table", required=True, help="table with the old and new names")
    p.add_argument("--from", required=True, help="current names: column headers 'Header1-Header2'")
    p.add_argument("--to", required=True, help="new names: column headers 'Header1-Header2'")
    p.add_argument("-f", "--file", nargs="+", required=True, help="files to change (new files are written)")
    p.add_argument("--format", default="auto", choices=[f[0] for f in toolbox.RENAME_FORMATS])
    p.add_argument("--exact", action="store_true", help="no fuzzy matching")
    p.add_argument("--sep", default="_", help="separator in the new names")
    p.add_argument("--sep-old", default="_", help="separator joining several 'from' columns")
    p.add_argument("-o", "--out", help="output folder (default: next to each file)")
    p.add_argument("--suffix", default="_renamed")
    p.add_argument("--dry-run", action="store_true", help="only report what would be replaced")
    p.set_defaults(func=cmd_rename)
    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
