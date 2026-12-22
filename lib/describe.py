"""DESCRIPTION.md files: a short, readable description of each local data folder of TG-hunter (source, version,
date, contents, numbers, files, terms of use). Written whenever the data are downloaded / built / updated;
the GUI shows them in a pop-up window. Regenerate all: python3 TGH_Build16S.py describe"""
import csv
import datetime
import os
import sqlite3
import statistics

from .common import VERSION, BUILD, db_dir, read_json

NAME = "DESCRIPTION.md"


def human(n):
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return ("%d %s" % (n, unit)) if unit == "B" else ("%.1f %s" % (n, unit))
        n /= 1024.0


def files_table(folder):
    rows = []
    for fn in sorted(os.listdir(folder)):
        p = os.path.join(folder, fn)
        if fn == NAME or fn.endswith(".part"):
            continue
        if os.path.isfile(p):
            rows.append("| %s | %s |" % (fn, human(os.path.getsize(p))))
        elif os.path.isdir(p):
            size = sum(os.path.getsize(os.path.join(r, f)) for r, _, fs in os.walk(p) for f in fs)
            rows.append("| %s/ | %s |" % (fn, human(size)))
    return ["| File | Size |", "|---|---|"] + rows if rows else ["(no files)"]


def table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    return out


def write(folder, title, summary, sections, source=None, terms=None):
    """summary: list of (label, value); sections: list of (heading, list of lines)."""
    lines = ["# " + title, ""]
    lines += ["- **%s:** %s" % (k, v) for k, v in summary if v not in (None, "")]
    lines.append("- **Description written:** %s by TG-hunter %s (build %s)"
                 % (datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), VERSION, BUILD))
    lines.append("")
    for head, body in sections:
        if body:
            lines += ["## " + head, ""] + list(body) + [""]
    if source or terms:
        lines += ["## Source and terms of use", ""]
        if source:
            lines.append(source)
        if terms:
            lines += ["", terms]
        lines.append("")
    lines += ["## Files", ""] + files_table(folder) + [""]
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, NAME), "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    return os.path.join(folder, NAME)


def read(folder):
    p = os.path.join(folder, NAME)
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            return f.read()
    return None


# ====================================================================== 16S libraries
SOURCES_16S = {
    "GTDB": ("Genome Taxonomy Database (GTDB), file ssu_all of the release: 16S rRNA genes identified in all "
             "GTDB genomes. https://gtdb.ecogenomic.org",
             "GTDB data are released under the Creative Commons Attribution-ShareAlike 4.0 licence; cite GTDB "
             "as indicated on its website."),
    "NCBI": ("NCBI RefSeq Targeted Loci: curated 16S rRNA gene sequences of type material of Bacteria and Archaea. "
             "https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/",
             "NCBI places no restrictions on the use of these data; cite NCBI RefSeq."),
}


def describe_16s(folder):
    m = read_json(os.path.join(folder, "manifest.json"))
    rows = []
    with open(os.path.join(folder, "16S_index.tsv"), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append(r)
    lens = [int(r["length"]) for r in rows if r.get("length", "").isdigit()]
    species = {r["species"] for r in rows if r["species"]}
    n_type = sum(1 for r in rows if r.get("type") == "type")
    summary = [("Source", m.get("source")), ("Version", m.get("version")), ("Built", m.get("date")),
               ("Sequences", "{:,}".format(len(rows))), ("Species names", "{:,}".format(len(species))),
               ("Type-strain sequences", "{:,}".format(n_type)),
               ("BLAST database", "yes" if m.get("blast") else "no (made when the library is first used)")]
    sections = []
    if lens:
        lens.sort()
        bins = [(400, 800), (800, 1200), (1200, 1400), (1400, 1600), (1600, 10 ** 9)]
        sections.append(("Sequence lengths", [
            "min %d, median %d, mean %.0f, max %d bp" % (lens[0], statistics.median(lens), statistics.mean(lens),
                                                        lens[-1]), ""] +
            table(["Length (bp)", "Sequences"],
                  [("%d-%s" % (a, (b - 1) if b < 10 ** 9 else "") if b < 10 ** 9 else ">= %d" % a,
                    "{:,}".format(sum(1 for x in lens if a <= x < b))) for a, b in bins])))
    reasons = {}
    for r in rows:
        k = r.get("reason") or ""
        if m.get("source") == "NCBI":
            k = "type material" if r.get("type") == "type" else "other (e.g. reference strain)"
        reasons[k] = reasons.get(k, 0) + 1
    if reasons:
        sections.append(("Origin of the sequences", table(["Selected as", "Sequences"],
                                                          sorted(((k or "-", "{:,}".format(v)) for k, v in
                                                                  reasons.items()), key=lambda x: x[0]))))
    srcs = {}
    for r in rows:
        srcs[r.get("source", "")] = srcs.get(r.get("source", ""), 0) + 1
    if len(srcs) > 1:
        sections.append(("Input files", table(["File / source", "Sequences"],
                                              [(k, "{:,}".format(v)) for k, v in sorted(srcs.items())])))
    p = m.get("params") or {}
    rules = []
    if m.get("source") == "GTDB":
        rules = ["- One 16S rRNA gene sequence per GTDB species.",
                 "- The representative genome's longest 16S is used if it is at least %s bp; otherwise the "
                 "longest 16S of another genome of the species (genomes with a sequence of that length first, "
                 "then type strain, quality = completeness - 5 x contamination, length)." % p.get("full_length"),
                 "- Sequences shorter than %s bp are not used. Species without such a sequence are listed in "
                 "build_report.tsv." % p.get("min_length")]
        rep = os.path.join(folder, "build_report.tsv")
        if os.path.exists(rep):
            n = sum(1 for _ in open(rep, encoding="utf-8")) - 1
            rules.append("- Species without a usable 16S rRNA gene sequence: {:,}.".format(n))
    elif p:
        rules = ["- %s: %s" % (k.replace("_", " "), v) for k, v in p.items()]
    sections.append(("How it was built", rules))
    sections.append(("Format", [
        "- 16S.fna: header `>ID species|type|length` (type = `type` or `-`).",
        "- 16S_index.tsv: id, genome accession, species, type, length, source, reason, strain, taxonomy.",
        "- manifest.json: machine-readable summary used by TG-hunter."]))
    src, terms = SOURCES_16S.get(m.get("source"), (m.get("description"), m.get("terms")))
    return write(folder, "16S rRNA gene library: %s %s" % (m.get("source"), m.get("version")), summary, sections,
                 src, terms)


# ====================================================================== GTDB index
GTDB_RAW = {"bac120_metadata": "metadata of all bacterial genomes (GTDB and NCBI taxonomy, CheckM, assembly "
                               "statistics, type material ...); deleted after indexing unless --keep-files",
            "ar53_metadata": "metadata of all archaeal genomes; deleted after indexing unless --keep-files",
            "sp_clusters": "GTDB species clusters: representative genome, species name, ANI radius, members",
            "synonyms": "species names considered synonyms in the GTDB taxonomy",
            "VERSION.txt": "release number and date (GTDB)",
            "FILE_DESCRIPTIONS.txt": "GTDB's description of all files of the release",
            "RELEASE_NOTES.txt": "GTDB's notes on changes in this release",
            "METHODS.txt": "GTDB's description of the methods"}


def describe_gtdb_release(datadir, info):
    """DESCRIPTION.md of the folder with the downloaded GTDB files (release_<version>)."""
    version = info.get("version")
    folder = os.path.join(db_dir(datadir, "GTDB"), "release_" + str(version))
    if not os.path.isdir(folder):
        return None
    if not os.path.exists(os.path.join(folder, "FILE_DESCRIPTIONS.txt")):
        try:
            from .gtdb import fetch_docs
            fetch_docs(datadir, version, info.get("mirror") or "au", lambda *a: None)
        except Exception:
            pass
    rows = []
    for fn in sorted(os.listdir(folder)):
        if fn == NAME:
            continue
        what = next((v for k, v in GTDB_RAW.items() if fn.startswith(k)), "")
        rows.append((fn, what))
    ver = ""
    vp = os.path.join(folder, "VERSION.txt")
    if os.path.exists(vp):
        with open(vp, encoding="utf-8", errors="replace") as f:
            ver = " ".join(f.read().split())[:200]
    docs = [fn for fn in ("FILE_DESCRIPTIONS.txt", "RELEASE_NOTES.txt", "METHODS.txt")
            if os.path.exists(os.path.join(folder, fn))]
    summary = [("Source", "GTDB, folder releases/latest/ of the server %s" % (info.get("mirror") or "")),
               ("Release", version), ("GTDB version file", ver), ("Downloaded", info.get("date"))]
    sections = [("Contents", table(["File", "Content"], rows)),
                ("GTDB documentation", ["The official description of the release files is in " +
                                        ", ".join(docs) + " (downloaded from GTDB)."] if docs else
                 ["GTDB's FILE_DESCRIPTIONS.txt could not be downloaded; see "
                  "https://gtdb.ecogenomic.org/downloads"]),
                ("Use in TG-hunter", ["These files were read into ../gtdb.sqlite (see ../DESCRIPTION.md)."])]
    return write(folder, "GTDB release %s: downloaded files" % version, summary, sections,
                 "Genome Taxonomy Database (GTDB): https://gtdb.ecogenomic.org", SOURCES_16S["GTDB"][1])


def describe_gtdb(datadir):
    folder = db_dir(datadir, "GTDB")
    info = read_json(os.path.join(folder, "local_release.json"))
    try:
        describe_gtdb_release(datadir, info)
    except Exception:
        pass
    con = sqlite3.connect(os.path.join(folder, "gtdb.sqlite"))
    q = lambda sql: con.execute(sql).fetchall()   # noqa: E731
    dom = q("SELECT domain, COUNT(*), SUM(is_rep='t'), COUNT(DISTINCT species) FROM genomes GROUP BY domain")
    n_type = q("SELECT COUNT(*) FROM genomes WHERE type_designation LIKE 'type strain%'")[0][0]
    cats = q("SELECT genome_category, COUNT(*) FROM genomes GROUP BY genome_category ORDER BY 2 DESC")
    con.close()
    summary = [("Source", "GTDB (Genome Taxonomy Database)"), ("Release", info.get("version")),
               ("Downloaded", info.get("date")), ("Server", info.get("mirror")),
               ("Genomes", "{:,}".format(info.get("genomes", 0))),
               ("Genomes of type strains", "{:,}".format(n_type))]
    sections = [("Contents", table(["Domain", "Genomes", "Representative genomes (= species)", "Species"],
                                   [(d or "-", "{:,}".format(a), "{:,}".format(b or 0), "{:,}".format(c))
                                    for d, a, b, c in dom])),
                ("Genome categories", table(["Category", "Genomes"], [(c or "-", "{:,}".format(n))
                                                                     for c, n in cats])),
                ("Notes", ["- gtdb.sqlite is an index of bac120/ar53 metadata, species clusters and GTDB "
                           "synonyms, built by TG-hunter (TGH_GTDB.py local).",
                           "- The downloaded GTDB files and GTDB's own description of them (FILE_DESCRIPTIONS.txt"
                           ") are in release_%s/ (see its DESCRIPTION.md)." % info.get("version"),
                           "- The release is checked against VERSION.txt of the GTDB server."])]
    return write(folder, "GTDB local index, release %s" % info.get("version"), summary, sections,
                 "Genome Taxonomy Database (GTDB): https://gtdb.ecogenomic.org", SOURCES_16S["GTDB"][1])


# ====================================================================== NCBI database
def describe_ncbi(datadir):
    folder = db_dir(datadir, "NCBI")
    info = read_json(os.path.join(folder, "local_ncbi.json"))
    con = sqlite3.connect(os.path.join(folder, "ncbi.sqlite"))
    q = lambda sql: con.execute(sql).fetchall()   # noqa: E731
    src = q("SELECT source, COUNT(*) FROM genomes GROUP BY source")
    tm = q("SELECT COUNT(*) FROM genomes WHERE type_material != ''")[0][0]
    ref = q("SELECT COUNT(*) FROM genomes WHERE refseq_category != ''")[0][0]
    full = q("SELECT COUNT(*) FROM genomes WHERE full = 1")[0][0]
    lv = q("SELECT assembly_level, COUNT(*) FROM genomes GROUP BY assembly_level ORDER BY 2 DESC")
    names = q("SELECT COUNT(*) FROM names")[0][0]
    con.close()
    mode = info.get("mode")
    summary = [("Source", "NCBI Datasets / RefSeq"), ("Mode", mode), ("Built (full)", info.get("built")),
               ("Last update", info.get("updated")), ("Genomes", "{:,}".format(info.get("genomes", 0))),
               ("Genomes from type material", "{:,}".format(tm)), ("Reference genomes", "{:,}".format(ref)),
               ("With CheckM / ANI check", "{:,}".format(full)),
               ("Names fetched on demand (cached)", "{:,}".format(names))]
    what = {"type": "all genomes from type material and all reference genomes of Bacteria and Archaea "
                    "(NCBI Datasets API).",
            "refseq": "all RefSeq genomes of Bacteria and Archaea (assembly summaries) and the GenBank genomes "
                      "from type material (NCBI Datasets API). CheckM / ANI check are added for matched "
                      "genomes."}.get(mode, "")
    sections = [("Contents", ["Mode `%s`: %s" % (mode, what), "",
                              "Other GenBank genomes are fetched by name when needed and kept here."]),
                ("Databases", table(["Database", "Genomes"], [(s, "{:,}".format(n)) for s, n in src])),
                ("Assembly levels", table(["Level", "Genomes"], [(a or "-", "{:,}".format(n)) for a, n in lv])),
                ("Updates", ["- `TGH_NCBI.py local` adds genomes released since the last update.",
                             "- `TGH_NCBI.py local --full` rebuilds (removes suppressed genomes, updates "
                             "type-material flags); recommended every few months."])]
    return write(folder, "NCBI local genome database (%s)" % mode, summary, sections,
                 "NCBI Datasets: https://www.ncbi.nlm.nih.gov/datasets ; RefSeq: "
                 "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/",
                 "NCBI places no restrictions on the use or distribution of these data; cite NCBI Datasets / "
                 "RefSeq.")


# ====================================================================== SeqCode local copy
def describe_seqcode(datadir):
    folder = db_dir(datadir, "SeqCode")
    info = read_json(os.path.join(folder, "local_copy.json"))
    summary = [("Source", "SeqCode Registry (https://registry.seqco.de)"), ("Downloaded", info.get("date")),
               ("Name statuses", ", ".join(info.get("statuses", []))),
               ("Names", "{:,}".format(info.get("names", 0))), ("Failed downloads", info.get("failed"))]
    sections = [("Contents", ["Local copy of the SeqCode Registry records (names, type genomes, publications) "
                              "used instead of the online API.",
                              "Failed downloads, if any, are listed in local_copy_failures.txt."])]
    return write(folder, "SeqCode Registry local copy", summary, sections,
                 "SeqCode Registry API: https://api.seqco.de/v1",
                 "SeqCode Registry data are available under the Creative Commons Attribution 4.0 licence.")


# ====================================================================== LPSN CSV download
def describe_lpsn_csv(folder, path):
    ranks, status = {}, {}
    n = 0
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        for r in csv.DictReader(f):
            n += 1
            rank = "subspecies" if r.get("subsp_epithet") else "species" if r.get("sp_epithet") else "genus"
            ranks[rank] = ranks.get(rank, 0) + 1
            s = (r.get("status") or "").split(";")[0].strip() or "-"
            status[s] = status.get(s, 0) + 1
    summary = [("Source", "LPSN (List of Prokaryotic names with Standing in Nomenclature), download file"),
               ("File", os.path.basename(path)), ("Names", "{:,}".format(n))]
    sections = [("Names by rank", table(["Rank", "Names"], [(k, "{:,}".format(v)) for k, v in sorted(ranks.items())])),
                ("Nomenclatural status", table(["Status", "Names"],
                                               [(k, "{:,}".format(v)) for k, v in
                                                sorted(status.items(), key=lambda x: -x[1])][:15])),
                ("Notes", ["- Requires a free LPSN account; downloaded by TG-hunter (TGH_LPSN.py csv).",
                           "- Ranks above genus (family, order ...) come from the LPSN website / API, not from "
                           "this file."])]
    return write(folder, "LPSN download file %s" % os.path.basename(path), summary, sections,
                 "LPSN: https://lpsn.dsmz.de", "See the LPSN website for the terms of use and how to cite LPSN.")


# ====================================================================== genomes checked in round 2
def describe_genomes(folder):
    rows = []
    p = os.path.join(folder, "genome_info.tsv")
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    n16 = sum(1 for r in rows if r.get("status") == "extracted")
    kept = sum(1 for r in rows if r.get("file"))
    mag = sum(1 for r in rows if r.get("mag"))
    summary = [("Source", "NCBI genomes downloaded in round 2 of the Identification module"),
               ("Genomes checked", "{:,}".format(len(rows))), ("With a 16S gene >= 400 bp", "{:,}".format(n16)),
               ("Without", "{:,}".format(len(rows) - n16)), ("MAGs", "{:,}".format(mag)),
               ("Genome FASTA files kept", "{:,}".format(kept)),
               ("Now included in the local GTDB release", "{:,}".format(sum(1 for r in rows if r.get("in_gtdb"))))]
    datadir = os.path.dirname(os.path.dirname(folder))
    try:
        from .nearest import genome_batches
        batches = genome_batches(datadir)
    except Exception:
        batches = []
    sections = [("Batches (analyses)", table(["Analysis", "Date", "Genomes", "Downloaded first here", "With 16S",
                                               "Files kept"],
                                              [(b["analysis"], b["date"], b["genomes"], b["downloaded"],
                                                b["with_16S"], b["kept"]) for b in batches]) if batches else []),
                ("Contents", [
        "- genome_info.tsv: every genome checked (organism, strain, type material, assembly level, MAG, release "
        "date, 16S status, length of the longest 16S, number of copies, kept file, date checked, analysis that "
        "downloaded it first, analyses that used it).",
        "- 16S_longest.fna: the longest 16S gene of each genome with one.",
        "- fasta/: genome FASTA files (gzip), only when 'keep downloaded genomes' was chosen.",
        "- These genomes were not included in the local GTDB release when they were checked; after a GTDB update, "
        "'Remove genomes now in GTDB' (TGH_Build16S.py dedup) marks those now included (column in_gtdb) and removes "
        "their 16S from the library NCBI_new_genomes.",
        "- Genomes listed here are not downloaded again by later analyses."])]
    return write(folder, "Genomes checked by the Identification module", summary, sections,
                 "NCBI Datasets: https://www.ncbi.nlm.nih.gov/datasets",
                 "NCBI places no restrictions on the use or distribution of these data.")


def describe_all(datadir, progress=print):
    """Regenerate the descriptions of all local data in datadir."""
    from . import ssu16s
    done = []
    for name, fn in (("GTDB", describe_gtdb), ("NCBI", describe_ncbi), ("SeqCode", describe_seqcode)):
        try:
            done.append(fn(datadir))
        except Exception as e:
            progress("  %s: no local data (%s)" % (name, e.__class__.__name__))
    lp = os.path.join(db_dir(datadir, "LPSN"), "download")
    if os.path.isdir(lp):
        csvs = sorted(f for f in os.listdir(lp) if f.startswith("lpsn_gss_") and f.endswith(".csv"))
        if csvs:
            done.append(describe_lpsn_csv(lp, os.path.join(lp, csvs[-1])))
    for lib in ssu16s.find_libraries(db_dir(datadir, "16S")):
        done.append(describe_16s(lib))
    if os.path.isdir(db_dir(datadir, "genomes")):
        done.append(describe_genomes(db_dir(datadir, "genomes")))
    for p in done:
        progress("  " + p)
    return done
