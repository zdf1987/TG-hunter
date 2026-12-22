"""Collect genomes (page 3.0): integrate the GTDB / LPSN / SeqCode results pushed for identified inputs and the
new NCBI genomes of step 2 into one table (one row per genome; species without genome keep one row).

Conflicting values: nomenclature / taxon information LPSN > SeqCode > GTDB; genome information NCBI > GTDB > SeqCode.
"""
import csv
import datetime
import glob
import json
import os
import re
import tempfile

from .common import res_dir, db_dir, log, write_tsv, write_xlsx, read_json, write_json, SORT_RANKS
from . import nearest

SOURCES = ("GTDB", "LPSN", "SeqCode", "NCBI")
SOURCE_HEADERS = {"GTDB": "GTDB", "LPSN": "LPSN", "SeqCode": "SeqCode", "NCBI": "NCBI new genomes"}
TAXON_PRIORITY = ("LPSN", "SeqCode", "GTDB", "NCBI")
PRIMARY = ("GTDB", "LPSN")          # classification the merged table follows (names and placement of species)


def name_priority(primary):
    """Source order for species names and placement: the primary classification first, the others fill gaps."""
    return ("GTDB", "LPSN", "SeqCode", "NCBI") if (primary or "GTDB").upper() == "GTDB" else TAXON_PRIORITY


def _is_synonym(r):
    return r["source"] == "LPSN" and "synonym" in (r["values"].get("taxonomic_status") or "").lower()
GENOME_PRIORITY = ("NCBI", "GTDB", "SeqCode")
LINEAGE_RANKS = ["domain", "phylum", "class", "order", "family", "genus"]
ROW_RANKS = [r for r in SORT_RANKS if r not in ("kingdom",)]       # rank range of the rows
NEW_GENOME_IDENTITY = 98.65

# canonical columns: key -> (header, level, {source: key in that source's record values})
COMMON = [
    ("nomenclatural_status", "Nomenclatural status", "taxon", {"LPSN": "nomenclatural_status", "SeqCode": "nomenclatural_status"}),
    ("taxonomic_status", "Taxonomic status", "taxon", {"LPSN": "taxonomic_status", "SeqCode": "taxonomic_status"}),
    ("type_species", "Type species (representative)", "taxon", {"LPSN": "type_species", "SeqCode": "type_species", "GTDB": "type_species"}),
    ("type_strains", "Type strains", "taxon", {"LPSN": "type_strains", "SeqCode": "type_strains", "GTDB": "type_strains"}),
    ("authors", "Authors", "taxon", {"LPSN": "authors", "SeqCode": "authors"}),
    ("year", "Year", "taxon", {"LPSN": "year", "SeqCode": "year"}),
    ("pub_title", "Publication title", "taxon", {"LPSN": "pub_title", "SeqCode": "pub_title"}),
    ("pub_link", "Publication link", "taxon", {"LPSN": "pub_link", "SeqCode": "pub_link"}),
    ("publication", "Publication", "taxon", {"LPSN": "publication", "SeqCode": "publication"}),
    ("type_name", "Nomenclatural type", "taxon", {"LPSN": "type_name", "SeqCode": "type_name"}),
    ("accession", "Genome accession", "genome", {"GTDB": "accession", "SeqCode": "genome_accession", "NCBI": "accession"}),
    ("ncbi_name", "NCBI organism", "genome", {"GTDB": "ncbi_name", "NCBI": "organism"}),
    ("strain", "Strain", "genome", {"GTDB": "strain", "NCBI": "strain"}),
    ("type_material", "Type material", "genome", {"GTDB": "type_material", "NCBI": "type_material"}),
    ("genome_kind", "Genome kind", "genome", {"GTDB": "kind", "SeqCode": "genome_kind", "NCBI": "kind"}),
    ("assembly_level", "Assembly level", "genome", {"GTDB": "assembly_level", "NCBI": "assembly_level"}),
    ("completeness", "Completeness (%)", "genome", {"GTDB": "completeness", "NCBI": "completeness"}),
    ("contamination", "Contamination (%)", "genome", {"GTDB": "contamination", "NCBI": "contamination"}),
    ("genome_size", "Genome size (bp)", "genome", {"GTDB": "genome_size", "SeqCode": "assembly_length", "NCBI": "genome_size"}),
    ("gc", "GC (%)", "genome", {"GTDB": "gc", "SeqCode": "gc_content", "NCBI": "gc"}),
    ("contigs", "Contigs", "genome", {"GTDB": "contigs", "SeqCode": "contigs", "NCBI": "contigs"}),
    ("n50", "N50", "genome", {"GTDB": "n50", "SeqCode": "n50", "NCBI": "n50"}),
    ("ssu_count", "16S rRNA genes", "genome", {"GTDB": "ssu_count", "SeqCode": "number_of_16s", "NCBI": "copies"}),
    ("refseq_category", "RefSeq category", "genome", {"GTDB": "refseq_category", "NCBI": "refseq_category"}),
    ("biosample", "BioSample", "genome", {"GTDB": "biosample", "NCBI": "biosample"}),
]
COMMON_KEYS = [c[0] for c in COMMON]
# columns of the new NCBI genomes: genome_info.tsv of step 2 + NCBI Datasets genome report (cached)
NCBI_COLUMNS = [("accession", "Genome accession"), ("organism", "NCBI organism"), ("strain", "Strain"),
                ("type_material", "Type material"), ("kind", "Genome kind"), ("assembly_level", "Assembly level"),
                ("completeness", "Completeness (%)"), ("contamination", "Contamination (%)"),
                ("genome_size", "Genome size (bp)"), ("gc", "GC (%)"), ("contigs", "Contigs"), ("n50", "N50"),
                ("refseq_category", "RefSeq category"), ("biosample", "BioSample"),
                ("release_date", "Release date"), ("assembly_status", "Assembly status"),
                ("taxcheck", "NCBI taxonomy check (ANI)"), ("atypical", "Atypical genome"), ("submitter", "Submitter"),
                ("status", "16S status"), ("16S_length", "16S length (bp)"), ("copies", "16S copies"),
                ("first_analysis", "First found in"), ("in_gtdb", "Now in GTDB")]
GENOME_KEYS = {"GTDB": {"accession", "kind", "is_rep", "type_material", "ncbi_name", "strain", "completeness",
                        "contamination", "genome_size", "gc", "contigs", "n50", "assembly_level", "quality",
                        "ssu_count", "refseq_category", "biosample", "flag"},
               "SeqCode": {"genome_accession", "genome_database", "genome_kind", "assembly_length", "gc_content",
                           "contigs", "n50", "number_of_16s", "most_complete_16s", "number_of_23s", "number_of_trnas",
                           "coding_density", "seq_depth", "sample"},
               "NCBI": {c[0] for c in NCBI_COLUMNS}}
def profiles():
    from . import lpsn_core, gtdb, seqcode
    return {"LPSN": lpsn_core.LPSN, "GTDB": gtdb.GTDB, "SeqCode": seqcode.SEQCODE}


# ====================================================================== what can be selected
def list_groups(datadir):
    """Input groups of all identification analyses: [{id, analysis, prefix, members, label, pushed}]."""
    out = []
    for folder in nearest.list_analyses(datadir):
        try:
            an = nearest.Analysis.load(folder)
        except Exception:
            continue
        pushed = {k[0] for k in nearest.latest_pushes(an)}
        for g in nearest.group_units(an):
            members = [u["id"] for u in g]
            key = ", ".join(members)
            out.append({"id": "%s|%s" % (an.state["prefix"], key), "analysis": folder, "prefix": an.state["prefix"],
                        "members": members, "label": "%s: %s" % (an.state["prefix"], key),
                        "pushed": key in pushed})
    return out


def group_files(datadir, groups):
    """Result files of the pushes of the selected groups: [{path, source, label, inputs, status}]."""
    files, seen = [], {}
    for g in groups:
        an = nearest.Analysis.load(g["analysis"])
        key = ", ".join(g["members"])
        ncbi_accs = []
        for (inputs, db), row in sorted(nearest.latest_pushes(an).items()):
            if inputs != key:
                continue
            if db in ("GTDB", "LPSN", "SeqCode"):
                if not row.get("result"):
                    continue
                p = os.path.join(res_dir(datadir, db), row["result"], "lpsn_records.json")
                if p in seen:
                    seen[p]["inputs"].append(g["label"])
                    continue
                f = {"path": p, "source": db, "label": "%s: %s" % (db, row["result"]), "inputs": [g["label"]],
                     "exists": os.path.exists(p), "kind": "result"}
                seen[p] = f
                files.append(f)
            elif db.startswith("NCBI") and row.get("result") and row.get("status") == "listed":
                ncbi_accs += [a for a in row["result"].split(",") if a and a not in ncbi_accs]
        # new NCBI genomes of step 2: those compared by 16S and those without a 16S (placed by ANI later)
        for a in round2_genomes(an, g["members"]):
            if a not in ncbi_accs:
                ncbi_accs.append(a)
        if ncbi_accs:
            files.append({"path": "ncbi:%s|%s" % (g["analysis"], key), "source": "NCBI", "inputs": [g["label"]],
                          "exists": True, "kind": "ncbi", "accessions": ncbi_accs,
                          "label": "NCBI new genomes: %s (%d)" % (g["label"], len(ncbi_accs))})
        rows = [r for r in read_ani(os.path.join(an.folder, an.state.get("ani_file") or "-"))
                if r["input"] in g["members"]]
        if rows:
            p = os.path.join(an.folder, an.state["ani_file"])
            files.append({"path": p, "source": "ANI", "inputs": [g["label"]], "exists": True, "kind": "ani",
                          "members": g["members"], "label": "ANI: %s (%d genomes)" % (
                              g["label"], len({r["accession"] for r in rows}))})
    return files


def round2_genomes(an, members):
    """Accessions of the new NCBI genomes of step 2 for this input group: with a 16S identity, or without any 16S
    (these can only be placed by ANI)."""
    out = []
    for r in (an.state.get("round2") or {}).get("results", []):
        if list(r.get("members") or []) != list(members):
            continue
        for x in r.get("genomes", []):
            if x.get("identity") or (x.get("16S_status") or "").lower().startswith("no 16s"):
                out.append(x["accession"])
    return out


def guess_source(path):
    """Source of an exported table: file name prefix or typical headers."""
    base = os.path.basename(path)
    for s in ("GTDB", "LPSN", "SeqCode"):
        if base.lower().startswith(s.lower()):
            return s
    header = read_table(path)[0]
    if "LPSN link" in header or "LPSN record number" in header:
        return "LPSN"
    if "SeqCode link" in header or "Registry number" in header:
        return "SeqCode"
    if "GTDB representative" in header or "Genome accession" in header:
        return "GTDB"
    return None


def read_table(path):
    """Header and rows of an exported table (.tsv / .csv / .xlsx)."""
    if path.lower().endswith(".xlsx"):
        from openpyxl import load_workbook
        ws = load_workbook(path, read_only=True, data_only=True).active
        rows = [["" if v is None else str(v) for v in r] for r in ws.iter_rows(values_only=True)]
    else:
        with open(path, encoding="utf-8-sig", newline="") as f:
            text = f.read()
        delim = "\t" if text.count("\t") >= text.count(",") else ","
        rows = list(csv.reader(text.splitlines(), delimiter=delim))
    rows = [r for r in rows if any(x.strip() for x in r)]
    return (rows[0], rows[1:]) if rows else ([], [])


# ====================================================================== records
def _rec(source, rank, name, lineage, values, file):
    if rank in ("species", "subspecies") and "genus" not in lineage and is_binomial(name):
        lineage = dict(lineage, genus=name.replace("Candidatus ", "").split()[0])
    return {"source": source, "rank": rank, "name": name, "lineage": lineage, "values": values, "file": file}


def records_from_result(path, source):
    prof = profiles()[source]
    nodes = read_json(path)["nodes"]
    by_code = {n.get("code"): n for n in nodes}
    out = []
    for n in nodes:
        lin = dict(n.get("lineage") or {})
        if not lin:          # LPSN: lineage from the parent codes inside the result
            c = n.get("parent_code")
            while c and c in by_code:
                p = by_code[c]
                lin[p["rank"]] = p["name"]
                c = p.get("parent_code")
            lin[n["rank"]] = n["name"]
        vals = {}
        for c in prof.columns:
            try:
                v = c[2](n)
            except Exception:
                v = ""
            vals[c[0]] = "" if v is None else str(v)
        out.append(_rec(source, n["rank"], n["name"], lin, vals, path))
    return out


def records_from_table(path, source):
    """Exported table (No., rank columns, column headers of the page)."""
    prof = profiles()[source]
    header, rows = read_table(path)
    by_header = {c[1]: c[0] for c in prof.columns}
    rank_cols = {i: h.lower() for i, h in enumerate(header) if h.lower() in SORT_RANKS}
    code_col = header.index("No.") if "No." in header else None
    parsed, by_code = [], {}
    for r in rows:
        r = r + [""] * (len(header) - len(r))
        rank = name = None
        for i, rk in rank_cols.items():
            if r[i].strip():
                rank, name = rk, r[i].strip()
        if not rank:
            continue
        vals = {by_header[h]: r[i] for i, h in enumerate(header) if h in by_header}
        code = r[code_col].strip() if code_col is not None else ""
        item = (rank, name, vals, code)
        parsed.append(item)
        if code:
            by_code[code] = item
    out = []
    for rank, name, vals, code in parsed:
        lin = {rank: name}
        c = code
        while c and c != "0":
            c = c.rsplit(".", 1)[0] if "." in c else "0"      # exported codes: top taxon 0, then 1, 1.1 ...
            if c in by_code:
                lin.setdefault(by_code[c][0], by_code[c][1])
        if source == "GTDB" and rank == "genome":
            name = vals.get("accession") or name
        out.append(_rec(source, rank, name, lin, vals, path))
    return out


REPORT_KEYS = {"type_material": "type_material", "assembly_level": "assembly_level", "completeness": "completeness",
               "contamination": "contamination", "genome_size": "genome_size", "gc": "gc", "contigs": "contigs",
               "n50": "n50", "refseq_category": "refseq_category", "biosample": "biosample",
               "release_date": "release_date", "assembly_status": "status", "ani_status": "ani_status",
               "ani_best": "ani_best", "ani_value": "ani_value", "atypical": "atypical", "submitter": "submitter",
               "organism": "organism", "strain": "strain", "culture_collection": "culture_collection"}


def ncbi_reports(datadir, accessions, api_key=None, progress=log):
    """NCBI Datasets genome reports of step-2 genomes (assembly statistics, CheckM, ANI check ...), saved by
    round 2 in databases/genomes/ncbi_reports.json. No network access here. {accession: flat record}."""
    cache = nearest.read_ncbi_reports(datadir)
    out = {a: cache[a]["rec"] for a in accessions if a in cache}
    if len(out) < len(set(accessions)):
        progress("NOTE: no NCBI genome report (quality etc.) for %d new genomes - step 2 of builds before "
                 "2026-12-17 13:10 did not keep them; run step 2 again to add them" % (len(set(accessions)) - len(out)))
    return out


def _num(v):
    if v in (None, ""):
        return ""
    try:
        f = float(v)
    except (TypeError, ValueError):
        return str(v)
    return str(int(f)) if f.is_integer() else "%g" % f


def records_from_ncbi(datadir, accessions, label, reports=None):
    info = nearest.read_genome_info(datadir)
    reports = reports or {}
    out = []
    for acc in accessions:
        g = info.get(acc) or {"accession": acc}
        vals = {k: g.get(k, "") for k, _ in NCBI_COLUMNS}
        vals["accession"] = acc
        vals["kind"] = "MAG" if (g.get("mag") or "").lower() in ("yes", "true", "1") else "isolate"
        rep = reports.get(acc)
        if rep:
            for k, rk in REPORT_KEYS.items():
                v = rep.get(rk)
                if v not in (None, ""):
                    vals[k] = _num(v) if isinstance(v, float) else str(v)
            if rep.get("mag"):
                vals["kind"] = "MAG"
        if rep and rep.get("ani_status"):
            best = rep.get("ani_best") or ""
            vals["taxcheck"] = rep["ani_status"] + ("; best match %s" % best if best else "") + \
                (", ANI %s %%" % _num(rep["ani_value"]) if rep.get("ani_value") not in (None, "") else "")
        org = vals.get("organism") or ""
        lin = {"genome": acc}
        if is_binomial(org):
            lin["species"] = " ".join(org.split()[:2])
            lin["genus"] = org.split()[0]
        out.append(_rec("NCBI", "genome", acc, lin, vals, label))
    return out


# ---------------------------------------------------------------- type-strain genomes missing from the sources
TYPE_LOOKUP_DAYS = 30
TYPE_LOOKUP_NONE_DAYS = 7
TYPE_LOOKUP_VERSION = 2       # answers of older lookup methods (before genus / long-designation search) are redone      # a "no genome" answer is checked again after a week
GENUS_LOOKUP_MAX = 5000        # genomes read per genus when the species name is not in NCBI


def type_lookup_path(datadir):
    return os.path.join(nearest.genome_dir(datadir), "type_strain_lookup.json")


def missing_type_species(records):
    """Species of LPSN / SeqCode (not synonyms) whose type strain matches no genome of the records:
    [(name, type-strain text)]. A SeqCode type genome counts as found."""
    have = set()
    for r in records:
        if r["rank"] == "genome" or (r["source"] == "GTDB" and r["rank"] == "species"):
            for k in ("strain", "culture_collection"):
                have |= {x for _, x in strain_keys(r["values"].get(k))}
    out = {}
    for r in records:
        if r["rank"] != "species" or r["source"] not in ("LPSN", "SeqCode"):
            continue
        v = r["values"]
        if "synonym" in (v.get("taxonomic_status") or "").lower() or not v.get("type_strains"):
            continue
        if r["source"] == "SeqCode" and v.get("genome_accession"):
            continue
        keys = {x for _, x in strain_keys(v["type_strains"])}
        if keys & have:
            continue
        k = norm_name(r["name"])
        if k not in out:
            out[k] = (r["name"], v["type_strains"])
        else:
            out[k] = (out[k][0], out[k][1] + "; " + v["type_strains"])
    return list(out.values())


def lookup_type_genomes(datadir, records, api_key=None, progress=log):
    """Online (NCBI Datasets): genomes of the type strains that no source file holds. By name first (type material
    or a shared culture-collection number), else by the culture-collection numbers of the type strain. Results are
    cached for TYPE_LOOKUP_DAYS days (databases/genomes/type_strain_lookup.json). Returns NCBI genome records."""
    from . import ncbi
    targets = missing_type_species(records)
    if not targets:
        return []
    try:
        with open(type_lookup_path(datadir), encoding="utf-8") as f:
            cache = json.load(f)
    except (OSError, ValueError):
        cache = {}
    today = datetime.date.today()
    todo = [t for t in targets if not (norm_name(t[0]) in cache and
                                       cache[norm_name(t[0])].get("v", 1) >= TYPE_LOOKUP_VERSION and (
        today - datetime.date.fromisoformat(cache[norm_name(t[0])]["date"])).days <
        cache[norm_name(t[0])].get("days", TYPE_LOOKUP_DAYS if cache[norm_name(t[0])].get("recs") else
                                   TYPE_LOOKUP_NONE_DAYS))]
    progress("Type strains without a genome in the source files: %d species (%d to look up in NCBI)" % (
        len(targets), len(todo)))
    if todo:
        api = ncbi.Api(api_key, progress)
        genus_recs = {}                       # genus -> NCBI genome records (one query per genus)

        def of_genus(genus):
            if genus not in genus_recs:
                lst = []
                for r in api.taxon_reports([genus], {}):
                    lst.append(ncbi.from_report(r, "type-strain lookup"))
                    if len(lst) >= GENUS_LOOKUP_MAX:
                        break
                genus_recs[genus] = lst
            return genus_recs[genus]
        for k, (name, strains) in enumerate(todo, 1):
            tokens = ncbi.strain_tokens(strains)
            plain = {x for _, x in strain_keys(strains)}

            def fits(rec):
                st = ncbi.strain_tokens(rec["strain"]) | ncbi.strain_tokens(rec["culture_collection"])
                pl = {x for _, x in strain_keys(rec["strain"])} | {x for _, x in strain_keys(rec["culture_collection"])}
                return bool(st & tokens or pl & plain)
            found = []
            failed = False
            try:
                n = 0
                for r in api.taxon_reports([name], {}):
                    rec = ncbi.from_report(r, "type-strain lookup")
                    n += 1
                    if fits(rec) or (ncbi.is_type(rec["type_material"]) and
                                     norm_name(ncbi.short_name(rec["organism"])) == norm_name(name)):
                        found.append(rec)
                    if n >= 2000:
                        break
            except IOError as e:
                if not str(e).startswith("NCBI: "):   # 'NCBI: ...' = name unknown to NCBI; else no connection
                    failed = True
                    progress("  %s: NCBI not reachable (%s)" % (name, e))
            if not found and not failed:
                # the species name is not (yet) in NCBI: genomes of the same genus with a designation of the type
                # strain (NCBI often lists new species as 'Genus sp. <strain>')
                genus = name.split()[0]
                try:
                    for rec in of_genus(genus):
                        org = re.sub(r"^(uncultured|Candidatus)\s+", "", rec.get("organism") or "").split()
                        if org and org[0].lower() == genus.lower() and fits(rec):
                            # only a plain designation (E5, T2 ...) without a culture-collection number: check it
                            if not (ncbi.strain_tokens(rec["strain"]) | ncbi.strain_tokens(rec["culture_collection"])) & tokens:
                                rec = dict(rec, lookup_check="genus %s + strain designation %s only" % (
                                    genus, ", ".join(sorted({x for _, x in strain_keys(rec["strain"])} & plain)) or
                                    rec["strain"]))
                            found.append(rec)
                except IOError as e:
                    if not str(e).startswith("NCBI: "):
                        failed = True
            if not found and not failed:          # by the culture-collection numbers of the type strain
                for tok in sorted(tokens)[:6]:
                    m = ncbi._STRAIN.match(tok)
                    if not m:
                        continue
                    for taxid, _ in ncbi.DOMAINS:
                        try:
                            for r in api.taxon_reports([taxid], {"filters.search_text": m.group(2)}):
                                rec = ncbi.from_report(r, "type-strain lookup")
                                if fits(rec):
                                    found.append(rec)
                        except IOError as e:
                            if not str(e).startswith("NCBI: "):
                                failed = True
                    if found or failed:
                        break
            if not found and not failed:
                # a long, specific strain designation (>= LONG_DESIGNATION characters, e.g. 23ND18S-11) in any
                # genome, whatever its name: new genera not yet in NCBI's taxonomy. Marked CHECK.
                longs = sorted({x for kind, x in strain_keys(strains) if kind != "cc" and len(x) >= LONG_DESIGNATION})
                for x in longs[:4]:
                    raw = next((p.strip() for p in re.split(r"[;,=]", strains)
                                if re.sub(r"[^A-Za-z0-9]", "", ncbi.strain_prefix(p.strip())).upper() == x), x)
                    for taxid, _ in ncbi.DOMAINS:
                        try:
                            for r in api.taxon_reports([taxid], {"filters.search_text": raw}):
                                rec = ncbi.from_report(r, "type-strain lookup")
                                if x in ({y for _, y in strain_keys(rec["strain"])} |
                                         {y for _, y in strain_keys(rec["culture_collection"])}):
                                    found.append(dict(rec, lookup_check="strain designation %s only (NCBI: %s)" % (
                                        raw, rec.get("organism") or "?")))
                        except IOError as e:
                            if not str(e).startswith("NCBI: "):
                                failed = True
                    if found or failed:
                        break
            found = ncbi.dedup_pairs(found)
            if failed and not found:              # not cached: looked up again at the next merge
                progress("[%3d%%] %s: not looked up (no connection to NCBI)" % (100 * k // len(todo), name))
                continue
            cache[norm_name(name)] = {"date": today.isoformat(), "name": name, "recs": found,
                                      "v": TYPE_LOOKUP_VERSION}
            if not found:                         # 'no genome' is checked again sooner (new genomes appear)
                cache[norm_name(name)]["days"] = TYPE_LOOKUP_NONE_DAYS
            progress("[%3d%%] %s: %s" % (100 * k // len(todo), name, ", ".join(
                "%s (%s)" % (r["accession"], r["strain"] or r["type_material"]) for r in found) or "no genome"))
        os.makedirs(os.path.dirname(type_lookup_path(datadir)), exist_ok=True)
        with open(type_lookup_path(datadir), "w", encoding="utf-8") as f:
            json.dump(cache, f)
    out, seen = [], set()
    for name, _ in targets:
        for rec in cache.get(norm_name(name), {}).get("recs", []):
            if rec["accession"] in seen:
                continue
            seen.add(rec["accession"])
            vals = {k: "" for k, _ in NCBI_COLUMNS}
            for k, rk in REPORT_KEYS.items():
                v = rec.get(rk)
                if v not in (None, ""):
                    vals[k] = _num(v) if isinstance(v, float) else str(v)
            vals.update(accession=rec["accession"], kind="MAG" if rec.get("mag") else "isolate",
                        type_lookup="yes", lookup_check=rec.get("lookup_check", ""))
            org = rec.get("organism") or ""
            lin = {"genome": rec["accession"]}
            if is_binomial(org) and norm_name(org.replace("Candidatus ", "")).split(" ")[0] == \
                    norm_name(name).split(" ")[0]:
                lin["species"] = " ".join(org.replace("Candidatus ", "").split()[:2])
                lin["genus"] = lin["species"].split()[0]
            else:       # 'Genus sp. E5', or NCBI files it in another genus: the species whose type strain it is
                lin["species"] = name
                lin["genus"] = name.split()[0]
            out.append(_rec("NCBI", "genome", rec["accession"], lin, vals, "NCBI type-strain lookup"))
    progress("Type-strain genomes found in NCBI: %d" % len(out))
    return out


def load_file(datadir, f, api_key=None, progress=log):
    if f.get("kind") == "ani":
        return []
    if f.get("kind") == "ncbi":
        return records_from_ncbi(datadir, f["accessions"], f["label"],
                                 ncbi_reports(datadir, f["accessions"], api_key, progress))
    if f["path"].endswith(".json"):
        return records_from_result(f["path"], f["source"])
    return records_from_table(f["path"], f["source"])


# ====================================================================== matching
def is_binomial(name):
    w = (name or "").replace("Candidatus ", "").split()
    return len(w) >= 2 and w[0][:1].isupper() and w[1].islower() and w[1] not in ("sp.", "bacterium", "archaeon") \
        and not re.search(r"\d", w[1])


def acc_key(acc):
    m = re.search(r"GC[AF]_(\d+)", acc or "")
    return m.group(1) if m else None


def norm_name(n):
    return re.sub(r"\s+", " ", (n or "").replace("Candidatus ", "").replace('"', "")).strip().lower()


LONG_DESIGNATION = 5      # a strain designation this long matches across genera too (marked CHECK)


def lookup_keys(kind, x, genera):
    """Index keys of a strain key: culture-collection numbers alone; other designations with the genus, and also
    alone when they are long enough to be specific (e.g. 23ND18S11, not E5)."""
    if kind == "cc":
        return [x]
    return [gn + "|" + x for gn in genera if gn] + (["*|" + x] if len(x) >= LONG_DESIGNATION else [])


def strain_keys(text):
    """Normalised strain designations; culture-collection numbers (DSM 1234) are marked as such."""
    out = set()
    from .ncbi import strain_prefix
    for s in re.split(r"[;,=]| / ", text or ""):
        s = strain_prefix(s)
        if not s or s.lower() in ("none", "na", "-", "missing", "not applicable"):
            continue
        k = re.sub(r"[^A-Za-z0-9]", "", s).upper()
        k = re.sub(r"(\d)T$", r"\1", k) if len(k) > 4 else k    # type marker: DSM 9849T
        if k:
            out.add(("cc" if re.match(r"^[A-Z]{2,6}\s?-?[A-Z]?\d", s.upper()) else "x", k))
    return out


class UF:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)


def _status_key(v):
    v = v.lower()
    code = next((c for c in ("seqcode", "icnp", "icnafp", "icn") if c in v), "")
    valid = "not" not in v and ("valid" in v or "correct" in v)
    return "%s|%s" % (code, valid)


def _same(a, b, kind=None):
    a, b = str(a).strip(), str(b).strip()
    if a.lower() == b.lower():
        return True
    if kind == "strains":
        ka, kb = {k for _, k in strain_keys(a)}, {k for _, k in strain_keys(b)}
        return bool(ka & kb)
    if kind == "status":
        return _status_key(a) == _status_key(b)
    try:
        fa, fb = float(a), float(b)
        return abs(fa - fb) <= 1e-6 * max(1.0, abs(fa))
    except ValueError:
        pass
    x, y = re.sub(r"\W+", " ", a.lower()).strip(), re.sub(r"\W+", " ", b.lower()).strip()
    return x.startswith(y) or y.startswith(x)


COMPARE = {"type_strains": "strains", "nomenclatural_status": "status", "taxonomic_status": "status"}


def _pick(values, priority, kind=None):
    """First non-empty value by source priority; returns (value, {source: value} if they disagree)."""
    got = [(s, values[s]) for s in priority if values.get(s) not in (None, "")]
    if not got:
        return "", None
    first = got[0][1]
    differ = any(not _same(first, v, kind) for _, v in got[1:])
    return first, (dict(got) if differ else None)


def integrate(records, primary="LPSN"):
    """-> (taxa, genomes): entities with merged records.
    primary GTDB: a genome belongs to the species of its GTDB cluster. primary LPSN: every LPSN name (synonyms
    included, each as a species of its own genus) gets the genomes of its type strain - the same genome may then
    stand under a synonym and under the correct name -, the other genomes go to the species of their GTDB cluster
    (joined with the LPSN species by name or type strain)."""
    lpsn_first = (primary or "GTDB").upper() == "LPSN"
    taxa_recs = [r for r in records if r["rank"] != "genome"]
    uf = UF()
    by_name = {}
    correct_of = {}            # LPSN mode: synonym name -> index of the record of its correct name
    if lpsn_first:
        lp = {norm_name(r["name"]): i for i, r in enumerate(taxa_recs)
              if r["source"] == "LPSN" and r["rank"] == "species" and not _is_synonym(r)}
        for r in taxa_recs:
            if _is_synonym(r) and r["rank"] == "species" and norm_name(r["values"].get("correct_name")) in lp:
                correct_of[norm_name(r["name"])] = lp[norm_name(r["values"].get("correct_name"))]
    for i, r in enumerate(taxa_recs):
        uf.find(i)
    for i, r in enumerate(taxa_recs):
        k = (r["rank"], norm_name(r["name"]))
        if lpsn_first and r["rank"] == "species" and k[1] in correct_of:
            # a synonym is a species of its own; other sources using that name belong to the correct name
            if _is_synonym(r):
                k = ("synonym",) + k
            else:
                uf.union(i, correct_of[k[1]])
                continue
        by_name.setdefault(k, []).append(i)
    for idx in by_name.values():
        for j in idx[1:]:
            uf.union(idx[0], j)
    # species: type strains (between sources; LPSN synonyms excluded) and SeqCode type genomes in GTDB
    strains = {}
    for i, r in enumerate(taxa_recs):
        if r["rank"] != "species" or "synonym" in (r["values"].get("taxonomic_status") or "").lower():
            continue
        genus = norm_name(r["name"]).split(" ")[0]
        for kind, k in strain_keys(r["values"].get("type_strains")):
            strains.setdefault(k if kind == "cc" else genus + "|" + k, []).append(i)
    for idx in strains.values():
        for j in idx[1:]:
            if taxa_recs[j]["source"] != taxa_recs[idx[0]]["source"]:
                uf.union(idx[0], j)
    genome_recs = [r for r in records if r["rank"] == "genome"]
    # genomes from species rows (results down to species, SeqCode type genomes)
    have = {acc_key(r["values"].get("accession") or r["name"]) for r in genome_recs}
    for r in taxa_recs:
        if r["rank"] != "species":
            continue
        acc = r["values"].get("accession") if r["source"] == "GTDB" else \
            r["values"].get("genome_accession") if r["source"] == "SeqCode" else None
        k = acc_key(acc)
        if k and (r["source"] == "SeqCode" or k not in have):
            keys = GENOME_KEYS[r["source"]]
            vals = {x: v for x, v in r["values"].items() if x in keys}
            genome_recs.append(_rec(r["source"], "genome", acc, dict(r["lineage"], species=r["name"]), vals,
                                    r["file"]))
            have.add(k)
    gtdb_species = {}
    for i, r in enumerate(taxa_recs):
        if r["source"] == "GTDB" and r["rank"] == "species":
            gtdb_species[norm_name(r["name"])] = i
    # GTDB placeholder species (g sp012345678) that hold the type strain of an LPSN / SeqCode species of the same
    # genus are that species (GTDB placed the genome before the name was published): joined by the strain number.
    # A GTDB species with a Latin name that holds it is a real disagreement: not joined, noted (type_elsewhere).
    from .gtdb import is_placeholder
    named_type = {}
    for i, r in enumerate(taxa_recs):
        if r["rank"] != "species" or r["source"] not in ("LPSN", "SeqCode"):
            continue
        st = (r["values"].get("taxonomic_status") or "").lower()
        if "synonym" in st or st.startswith("not"):
            continue
        genus = norm_name(r["name"]).split(" ")[0]
        for kind, k in strain_keys(r["values"].get("type_strains")):
            named_type.setdefault((genus, k), set()).add(i)
            if kind == "cc" or len(k) >= LONG_DESIGNATION:     # also in another genus (new genera; CHECK)
                named_type.setdefault(("*", k), set()).add(i)
    type_elsewhere = {}
    for r in genome_recs:
        if r["source"] != "GTDB":
            continue
        sp = r["lineage"].get("species") or ""
        gi = gtdb_species.get(norm_name(sp))
        if gi is None:
            continue
        genus = re.sub(r"_[a-z]+$", "", norm_name(sp).split(" ")[0])
        hits = set()
        for _, k in strain_keys("; ".join(str(r["values"].get(x) or "") for x in ("strain", "culture_collection"))):
            hits |= named_type.get((genus, k), set()) or named_type.get(("*", k), set())
        if not hits:
            continue
        if is_placeholder(sp) and len({norm_name(taxa_recs[i]["name"]) for i in hits}) == 1:
            for i in hits:
                uf.union(i, gi)
        elif not is_placeholder(sp):
            for i in hits:
                if norm_name(taxa_recs[i]["name"]) != norm_name(sp):
                    type_elsewhere.setdefault(i, set()).add("%s (GTDB: %s)" % (r["name"], sp))
    # SeqCode species <-> GTDB species of the same genome
    gtdb_gen_species = {acc_key(r["name"] or r["values"].get("accession")): norm_name(r["lineage"].get("species"))
                        for r in genome_recs if r["source"] == "GTDB"}
    for i, r in enumerate(taxa_recs):
        if r["source"] == "SeqCode" and r["rank"] == "species":
            sp = gtdb_gen_species.get(acc_key(r["values"].get("genome_accession")))
            if sp in gtdb_species:
                uf.union(i, gtdb_species[sp])
    taxa = {}
    for i, r in enumerate(taxa_recs):
        e = taxa.setdefault(uf.find(i), {"rank": r["rank"], "records": [], "genomes": []})
        e["records"].append(r)
        if i in type_elsewhere:
            e.setdefault("type_elsewhere", set()).update(type_elsewhere[i])
    species_index = {}
    strain_index = {}
    for key, e in taxa.items():
        if e["rank"] != "species":
            continue
        for r in e["records"]:
            species_index.setdefault((r["source"], norm_name(r["name"])), key)
            species_index.setdefault(("any", norm_name(r["name"])), key)
            for kind, k in strain_keys(r["values"].get("type_strains")):
                if kind == "cc":
                    strain_index.setdefault(k, key)
    # genomes by accession number
    gu = {}
    for r in genome_recs:
        k = acc_key(r["values"].get("accession") or r["values"].get("genome_accession") or r["name"]) or r["name"]
        gu.setdefault(k, []).append(r)
    # LPSN mode: LPSN species (synonyms included) that have this genome's strain as type strain
    lpsn_ts = {}
    if lpsn_first:
        for key, e in taxa.items():
            if e["rank"] != "species":
                continue
            for r in e["records"]:
                if r["source"] != "LPSN":
                    continue
                genus = norm_name(r["name"]).split(" ")[0]
                for kind, x in strain_keys(r["values"].get("type_strains")):
                    for kk in lookup_keys(kind, x, [genus]):
                        if key not in lpsn_ts.get(kk, []):
                            lpsn_ts.setdefault(kk, []).append(key)
    genomes = []
    for k, recs in gu.items():
        g = {"key": k, "records": recs, "taxon": None}
        if lpsn_first:
            genera = {norm_name(x).split(" ")[0] for r in recs for x in
                      (r["lineage"].get("species"), r["values"].get("organism"), r["values"].get("ncbi_name"))
                      if x} | {re.sub(r"_[a-z]+$", "", norm_name(r["lineage"].get("genus") or "")) for r in recs}
            hits = []
            for r in recs:
                for fld in ("strain", "culture_collection"):
                    for kind, x in strain_keys(r["values"].get(fld)):
                        for kk in lookup_keys(kind, x, genera):
                            hits += [t for t in lpsn_ts.get(kk, []) if t not in hits]
            if hits:
                # the entity of the correct name first (it holds the other sources), then synonyms
                hits.sort(key=lambda t: all(_is_synonym(r) for r in taxa[t]["records"] if r["source"] == "LPSN"))
                g["taxon"], g["also"] = hits[0], hits[1:]
        for src in ("GTDB", "SeqCode"):
            for r in recs:
                if r["source"] == src and g["taxon"] is None:
                    g["taxon"] = species_index.get((src, norm_name(r["lineage"].get("species"))))
        if g["taxon"] is None:
            for r in recs:
                sp = r["lineage"].get("species")
                if sp:
                    g["taxon"] = species_index.get(("any", norm_name(sp)))
                if g["taxon"] is None and r["source"] == "NCBI" and "type" in (r["values"].get("type_material") or "").lower():
                    for kind, s in strain_keys(r["values"].get("strain")):
                        if kind == "cc" and s in strain_index:
                            g["taxon"] = strain_index[s]
                if g["taxon"] is not None:
                    break
        if g["taxon"] is None:          # species of its own (unassigned new genome)
            r = recs[0]
            name = r["lineage"].get("species") or r["values"].get("organism") or r["values"].get("ncbi_name") or r["name"]
            key = ("unassigned", name)
            if key not in taxa:
                taxa[key] = {"rank": "species", "records": [_rec(r["source"], "species", name, dict(r["lineage"]),
                                                                  {}, r["file"])], "genomes": [], "unassigned": True}
            g["taxon"] = key
        taxa[g["taxon"]]["genomes"].append(g)
        for t in g.get("also") or ():
            taxa[t]["genomes"].append(g)
        genomes.append(g)
    if lpsn_first:
        # a GTDB species (no LPSN / SeqCode name of its own) whose type-strain genomes all went to ONE LPSN name is
        # that species: its name becomes an other name there and its other genomes follow (nearest species)
        for key, e in list(taxa.items()):
            if e["rank"] != "species" or e.get("unassigned") or any(r["source"] != "GTDB" for r in e["records"]):
                continue
            names = {norm_name(r["name"]) for r in e["records"]}
            targets = {g["taxon"] for g in genomes if g["taxon"] != key and any(
                r["source"] == "GTDB" and norm_name(r["lineage"].get("species")) in names for r in g["records"])}
            if len(targets) != 1:
                continue
            t = targets.pop()
            taxa[t]["records"] += e["records"]
            for g in e["genomes"]:
                if g["taxon"] == key:
                    g["taxon"] = t
                g["also"] = [x for x in (g.get("also") or ()) if x != key]
                if g not in taxa[t]["genomes"]:
                    taxa[t]["genomes"].append(g)
            del taxa[key]
    return taxa, genomes


# ====================================================================== 16S identity per input
def input_queries(groups):
    """[(label, sequence)] of the inputs with a 16S rRNA gene sequence."""
    out = []
    for g in groups:
        an = nearest.Analysis.load(g["analysis"])
        f = next((x["file"] for x in an.state["files"] if x["keyword"] == "16S_queries"), None)
        if not f:
            continue
        seqs = {h.split()[0]: s for h, s in nearest.read_fasta(os.path.join(an.folder, f))}
        for u in an.state["units"]:
            if u["id"] in g["members"] and u.get("query") in seqs:
                out.append((u["id"], seqs[u["query"]]))
    return out


def subject_16s(datadir, groups, taxa, genomes):
    """16S of genomes (own sequence) and of species (library sequence, type strain first).
    Returns {subject id: seq}, {genome key: subject id}, {taxon key: subject id}."""
    want_species = {norm_name(r["name"]): key for key, e in taxa.items() if e["rank"] == "species"
                    for r in e["records"]}
    want_genomes = {g["key"] for g in genomes}
    libs = set()
    for g in groups:
        an = nearest.Analysis.load(g["analysis"])
        libs |= {lib["folder"] for lib in an.state.get("libraries", [])}
    newlib = os.path.join(db_dir(datadir, "16S"), nearest.NEW_LIB)
    if os.path.isdir(newlib):
        libs.add(newlib)
    take, gen_sub, sp_sub = {}, {}, {}
    sp_rank = {}
    for lib in sorted(libs):
        idx = os.path.join(lib, "16S_index.tsv")
        if not os.path.exists(idx):
            continue
        with open(idx, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                gk = acc_key(r.get("genome"))
                if gk in want_genomes and gk not in gen_sub:
                    gen_sub[gk] = (lib, r["id"])
                tk = want_species.get(norm_name(r.get("species")))
                if tk is not None:
                    score = 1 if r.get("type") == "type" else 0
                    if tk not in sp_rank or score > sp_rank[tk]:
                        sp_rank[tk], sp_sub[tk] = score, (lib, r["id"])
    need = {}
    for lib, sid in list(gen_sub.values()) + list(sp_sub.values()):
        need.setdefault(lib, set()).add(sid)
    for lib, ids in need.items():
        fa = os.path.join(lib, "16S.fna")
        if not os.path.exists(fa):
            continue
        for h, s in nearest.read_fasta(fa):
            i = h.split()[0]
            if i in ids:
                take["%s|%s" % (os.path.basename(lib), i)] = s
    gen = {k: "%s|%s" % (os.path.basename(l), i) for k, (l, i) in gen_sub.items()}
    sp = {k: "%s|%s" % (os.path.basename(l), i) for k, (l, i) in sp_sub.items()}
    # own 16S of the new genomes
    p = os.path.join(nearest.genome_dir(datadir), "16S_longest.fna")
    if os.path.exists(p):
        for h, s in nearest.read_fasta(p):
            k = acc_key(h.split()[0])
            if k in want_genomes:
                take["genome|" + h.split()[0]] = s
                gen[k] = "genome|" + h.split()[0]
    return take, gen, sp


def identities(queries, subjects, blast_bin=None, progress=log):
    """{(query label, subject id): (identity, coverage)} with coverage >= MIN_COVERAGE."""
    if not queries or not subjects:
        return {}
    work = tempfile.mkdtemp(prefix="tghc_")
    qf, sf = os.path.join(work, "q.fna"), os.path.join(work, "s.fna")
    with open(qf, "w") as f:
        for i, (lab, s) in enumerate(queries):
            f.write(">q%d\n%s\n" % (i, s))
    names = list(subjects)
    with open(sf, "w") as f:
        for i, k in enumerate(names):
            f.write(">s%d\n%s\n" % (i, subjects[k]))
    progress("16S identity: %d inputs x %d sequences" % (len(queries), len(names)))
    out = nearest.run([nearest.need_tool("blastn", blast_bin), "-task", "blastn", "-query", qf, "-subject", sf,
                       "-outfmt", "6 " + nearest.BLAST_FIELDS, "-max_hsps", "1", "-max_target_seqs", "100000",
                       "-evalue", "1e-10"])
    res = {}
    for line in out.splitlines():
        d = dict(zip(nearest.BLAST_FIELDS.split(), line.split("\t")))
        cov = min(100.0, 100.0 * int(d["length"]) / max(1, min(int(d["qlen"]), int(d["slen"]))))
        if cov < nearest.MIN_COVERAGE:
            continue
        k = (queries[int(d["qseqid"][1:])][0], names[int(d["sseqid"][1:])])
        if k not in res or float(d["pident"]) > res[k][0]:
            res[k] = (float(d["pident"]), cov)
    for f in (qf, sf):
        os.remove(f)
    os.rmdir(work)
    return res


# ====================================================================== the table
def _values(records, src_key, priority, key=None):
    """{source: value} of one canonical column."""
    vals = {}
    for r in records:
        k = src_key.get(r["source"])
        if k and r["values"].get(k) not in (None, ""):
            vals.setdefault(r["source"], r["values"][k])
    return _pick(vals, priority, COMPARE.get(key))


def _src_values(records, src, key):
    v = [r["values"].get(key) for r in records if r["source"] == src and r["values"].get(key) not in (None, "")]
    return v[0] if v else ""


def _no16s(grecs):
    for r in grecs:
        if r["source"] == "NCBI":
            st = (r["values"].get("status") or "").lower()
            if st.startswith("no 16s"):
                return True
            if st:
                return False
    for r in grecs:
        for k in ("ssu_count", "number_of_16s"):
            v = r["values"].get(k)
            if v not in (None, ""):
                try:
                    return float(v) == 0
                except ValueError:
                    pass
    return False


def _has16s(grecs):
    for r in grecs:
        if r["source"] == "NCBI" and (r["values"].get("status") or "").lower() in ("extracted", "annotated", "found"):
            return True
        for k in ("ssu_count", "number_of_16s", "copies"):
            try:
                if float(r["values"].get(k) or 0) > 0:
                    return True
            except ValueError:
                pass
    return False


def _gtdb_rep_row(rec, grecs):
    """Is this genome the GTDB representative or a type-strain genome of the GTDB species record rec?"""
    accs = {acc_key(r["values"].get("accession") or r["name"]) for r in grecs if r["source"] == "GTDB"} - {None}
    if not accs:
        return False
    if any(r["source"] == "GTDB" and r["values"].get("is_rep") == "yes" for r in grecs):
        return True
    return bool(accs & {acc_key(a) for a in ACC_RE.findall(rec["values"].get("type_genomes") or "")})


def genome_strains(grecs):
    """Strain designations of a genome (GTDB / NCBI strain, NCBI culture collection)."""
    keys = set()
    for r in grecs:
        for k in ("strain", "culture_collection"):
            keys |= {x for _, x in strain_keys(r["values"].get(k))}
    return keys


def _own_name(grecs):
    for r in grecs:
        if r["source"] == "GTDB" and r["lineage"].get("species"):
            return r["lineage"]["species"]
    for r in grecs:
        org = r["values"].get("organism") or r["values"].get("ncbi_name") or ""
        if is_binomial(org):
            return " ".join(org.replace("Candidatus ", "").split()[:2])
    return ""


def genome_genera(grecs):
    """Genus names the sources give a genome (GTDB suffixes _A removed)."""
    out = {norm_name(re.sub(r"^(uncultured|Candidatus)\s+", "", x, flags=re.I)).split(" ")[0] for r in grecs for x in
           (r["lineage"].get("species"), r["values"].get("organism"), r["values"].get("ncbi_name")) if x}
    out |= {re.sub(r"_[a-z]+$", "", norm_name(r["lineage"].get("genus") or "")) for r in grecs}
    return {x for x in out if x}


def match_records(e, g):
    """Taxon records of a species that belong to this genome, and the evidence. Only accession numbers and strain
    designations count: GTDB species record = the genome is in this GTDB species; SeqCode = its type genome
    (accession) or a shared type strain; LPSN = a shared type strain. A genome said to be type material whose strain
    is not among the type strains of LPSN / SeqCode is not merged with them (noted)."""
    grecs = g["records"]
    strains = genome_strains(grecs)
    gtdb_sp = {norm_name(r["lineage"].get("species")) for r in grecs if r["source"] == "GTDB"} - {""}
    out, ev, weak = [], [], []
    for r in e["records"]:
        src = r["source"]
        if src == "GTDB":
            if norm_name(r["name"]) in gtdb_sp:
                out.append(r)
                ev.append("GTDB: accession")
        elif src == "SeqCode" and acc_key(r["values"].get("genome_accession")) == g["key"]:
            out.append(r)
            ev.append("SeqCode: type genome accession")
        elif src in ("LPSN", "SeqCode"):
            tkeys = strain_keys(r["values"].get("type_strains"))
            common = strains & {x for _, x in tkeys}
            if common:
                out.append(r)
                if not common & {x for kind, x in tkeys if kind == "cc"}:
                    # only a plain designation (E5, 23ND18S-11 ...), no culture-collection number: a check is advised
                    # when the genome is not type material in NCBI / GTDB, or its genus is another one
                    other = genome_genera(grecs) and norm_name(r["name"]).split(" ")[0] not in genome_genera(grecs)
                    if other or not _is_type(grecs):
                        weak.append("CHECK: %s type strain of %s matched by strain designation %s only%s" % (
                            src, r["name"], ", ".join(sorted(common)),
                            " (genome named %s)" % _own_name(grecs) if other and _own_name(grecs) else
                            " (another genus)" if other else ""))
                st = (r["values"].get("taxonomic_status") or "").lower()
                if "synonym" in st or st.startswith("not"):
                    # type strain of a (heterotypic) synonym: another strain than the type strain of the name
                    ev.append("%s: type strain of synonym %s %s" % (src, r["name"], ", ".join(sorted(common))))
                else:
                    ev.append("%s: type strain %s" % (src, ", ".join(sorted(common))))
        elif src == "NCBI":
            out.append(r)
    if _is_type(grecs) and not any(r["source"] in ("LPSN", "SeqCode") for r in out):
        if any(r["source"] in ("LPSN", "SeqCode") and r["values"].get("type_strains") for r in e["records"]):
            ev.append("CAUTION: type material, but its strain is not among the LPSN/SeqCode type strains – "
                      "not merged")
    return out, "; ".join(ev + weak)


def group_by_strains(recs):
    """Records combined only when they share a type strain (or a type genome)."""
    uf = UF()
    for i in range(len(recs)):
        uf.find(i)
    keys = {}
    for i, r in enumerate(recs):
        ks = {x for _, x in strain_keys(r["values"].get("type_strains"))}
        k = acc_key(r["values"].get("genome_accession"))
        if k:
            ks.add("acc:" + k)
        for x in ks:
            if x in keys:
                uf.union(i, keys[x])
            else:
                keys[x] = i
    groups = {}
    for i, r in enumerate(recs):
        groups.setdefault(uf.find(i), []).append(r)
    return list(groups.values())


def lpsn_category(r):
    """LPSN name status in three groups (row filter 'LPSN type strains'): correct (validly published, correct
    name), not_valid (not validly published), other (synonyms, misspellings, pro-valid …)."""
    nom = (r["values"].get("nomenclatural_status") or "").lower()
    tax = (r["values"].get("taxonomic_status") or "").lower()
    if nom.startswith("not validly published") or nom.startswith("not pro-validly"):
        return "not_valid"
    if nom.startswith("validly published") and tax.startswith("correct name"):
        return "correct"
    return "other"


def _is_type(grecs):
    from .ncbi import is_type
    return any(is_type(r["values"].get("type_material")) for r in grecs)


# ====================================================================== the merged table (hierarchy)
TREE_RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species", "subspecies", "genome"]
# columns: (id, header, level taxon / genome / both, default shown)
CORE = [("status", "Status", "taxon", True),
        ("other_names", "Other names", "both", True),
        ("type_strains", "Type strains", "taxon", True),
        ("genomes", "Genomes", "taxon", True),
        ("strain", "Strain", "genome", True),
        ("type_material", "Type material", "genome", True),
        ("genome_kind", "Genome kind", "genome", True),
        ("completeness", "Completeness (%)", "genome", True),
        ("contamination", "Contamination (%)", "genome", True),
        ("ssu", "16S rRNA gene", "both", True),
        ("genome_size", "Genome size (bp)", "genome", False),
        ("gc", "GC (%)", "genome", False),
        ("assembly", "Assembly", "genome", False),
        ("publication", "Publication", "taxon", False),
        ("notes", "Notes", "both", True)]
# rarely used columns: one "Others" option per source (off by default)
OTHER_COLS = {"GTDB": [("gtdb_link", "GTDB link"), ("ani_radius", "ANI radius"), ("gtdb_synonyms", "GTDB synonyms")],
              "LPSN": [("lpsn_link", "LPSN link"), ("ijsem_list_link", "IJSEM list link"), ("risk_group", "Risk group"),
                       ("record_no", "LPSN record number"), ("group", "Name group")],
              "SeqCode": [("seqcode_link", "SeqCode link"), ("register", "SeqCode register"),
                          ("record_no", "Registry number"), ("number_of_23s", "23S rRNA genes"),
                          ("number_of_trnas", "tRNAs"), ("coding_density", "Coding density (%)"),
                          ("seq_depth", "Sequencing depth")],
              "NCBI": [("release_date", "Release date"), ("assembly_status", "Assembly status"),
                       ("submitter", "Submitter")]}
OTHER_GENOME_LEVEL = {"SeqCode": {"number_of_23s", "number_of_trnas", "coding_density", "seq_depth"},
                      "NCBI": {"release_date", "assembly_status", "submitter"}}
COMMON_MAP = {c[0]: c[3] for c in COMMON}
UNCLASSIFIED = "Unclassified"


def column_catalog():
    """Options of the table window: [(option id, header, group, default)]."""
    out = [("core:" + k, h, "core", d) for k, h, _, d in CORE]
    out += [("%s:others" % s, "Others", s, False) for s in OTHER_COLS]
    return out, [o[0] for o in out if o[3]]


def _ancestor_map(records):
    """{(rank, norm name): {higher rank: {source: name}}} from all lineages."""
    anc = {}
    for r in records:
        lin = r["lineage"]
        for i, rk in enumerate(TREE_RANKS[:7]):
            if not lin.get(rk):
                continue
            d = anc.setdefault((rk, norm_name(lin[rk])), {})
            for hr in TREE_RANKS[:i]:
                if lin.get(hr):
                    d.setdefault(hr, {}).setdefault(r["source"], lin[hr])
    return anc


def _place(rank, name, recs, anc, priority=TAXON_PRIORITY):
    """Lineage above a taxon (priority LPSN > SeqCode > GTDB > NCBI; gaps filled from the names of the higher
    taxa) and the placements of the other sources that differ."""
    votes = {}
    for r in recs:
        for hr in TREE_RANKS[:TREE_RANKS.index(rank)]:
            if r["lineage"].get(hr):
                votes.setdefault(hr, {}).setdefault(r["source"], r["lineage"][hr])
    own = dict(anc.get((rank, norm_name(name)), {}))
    for hr, d in own.items():
        for s, v in d.items():
            votes.setdefault(hr, {}).setdefault(s, v)
    lin = {}
    for hr in TREE_RANKS[:TREE_RANKS.index(rank)]:
        if hr in votes:
            lin[hr] = _pick(votes[hr], priority)[0]
    changed = True
    while changed:                       # fill gaps from the lineage of the nearest known higher taxon
        changed = False
        for hr in list(lin):
            for hh, d in anc.get((hr, norm_name(lin[hr])), {}).items():
                if hh not in lin and TREE_RANKS.index(hh) < TREE_RANKS.index(rank):
                    lin[hh] = _pick(d, priority)[0]
                    changed = True
    differ = []
    for hr, d in votes.items():
        chosen = lin.get(hr)
        for s, v in d.items():
            if chosen and norm_name(v) != norm_name(chosen) and not norm_name(v).startswith(norm_name(chosen) + "_"):
                differ.append("%s: %s %s" % (s, hr, v))
    return lin, sorted(set(differ))


def _first(recs, src_keys, priority):
    return _values(recs, src_keys, priority)


def _ssu_text(grecs):
    if not grecs:
        return ""
    if _no16s(grecs):
        return "none"
    n = _values(grecs, {"NCBI": "copies", "GTDB": "ssu_count", "SeqCode": "number_of_16s"}, GENOME_PRIORITY)[0]
    ln = _values(grecs, {"NCBI": "16S_length", "SeqCode": "most_complete_16s"}, GENOME_PRIORITY)[0]
    n, ln = _num(n), _num(ln)
    if n and ln:
        return "%s × %s bp" % (n, ln) if n != "1" else "%s bp" % ln
    return ("%s" % n) if n else ("%s bp" % ln if ln else "")


class SsuIndex:
    """Where the 16S rRNA gene sequences are: 16S libraries (data/databases/16S/*: NCBI RefSeq 16S by species + strain,
    GTDB / NCBI_new_genomes by genome accession) and the 16S extracted in step 2 (databases/genomes/
    16S_longest.fna). Paths are kept relative to the data folder."""

    def __init__(self, datadir):
        self.datadir = datadir
        self.by_genome, self.by_strain, self.type_of_species = {}, {}, {}
        base = db_dir(datadir, "16S")
        for idx in sorted(glob.glob(os.path.join(base, "*", "16S_index.tsv"))):
            lib = os.path.dirname(idx)
            if os.path.basename(lib).startswith("."):
                continue
            try:
                man = read_json(os.path.join(lib, "manifest.json"))
            except Exception:
                man = {}
            label = man.get("name") or os.path.basename(lib)
            fasta = os.path.relpath(os.path.join(lib, "16S.fna"), datadir)
            with open(idx, encoding="utf-8") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    e = {"kind": "library", "library": label, "file": fasta, "id": r["id"],
                         "length": r.get("length", ""), "species": r.get("species", ""),
                         "strain": r.get("strain", ""), "type": r.get("type", "")}
                    k = acc_key(r.get("genome"))
                    if k:
                        self.by_genome.setdefault(k, e)
                    elif r.get("strain"):
                        for _, sk in strain_keys(r["strain"]):
                            self.by_strain.setdefault((norm_name(r.get("species")), sk), []).append(e)
                    if not k and r.get("type") == "type":
                        self.type_of_species.setdefault(norm_name(r.get("species")), []).append(e)
        self.extracted = {}
        p = os.path.join(nearest.genome_dir(datadir), "16S_longest.fna")
        if os.path.exists(p):
            rel = os.path.relpath(p, datadir)
            for h, seq in nearest.read_fasta(p):
                acc = h.split()[0]
                self.extracted[acc_key(acc)] = {"kind": "extracted", "library": "step 2 (genome extraction)",
                                                "file": rel, "id": acc, "length": str(len(seq))}

    def for_genome(self, g, grecs, species_name):
        """All 16S rRNA gene sequences known for a genome, best first: RefSeq 16S of the same strain, library sequence of the
        genome, 16S extracted in step 2; else a pointer to the genome itself (copies counted but not extracted)."""
        out = []
        sp = norm_name(species_name)
        for sk in genome_strains(grecs):
            for e in self.by_strain.get((sp, sk), []):
                if e not in out:
                    out.append(e)
        for src in (self.by_genome.get(g["key"]), self.extracted.get(g["key"])):
            if src and not any(x["id"] == src["id"] and x["file"] == src["file"] for x in out):
                out.append(src)
        if not out and not _no16s(grecs):
            n = _num(_values(grecs, {"NCBI": "copies", "GTDB": "ssu_count", "SeqCode": "number_of_16s"},
                             GENOME_PRIORITY)[0])
            if n and n != "0":
                out.append({"kind": "genome", "library": "in the genome (not extracted)",
                            "id": _genome_acc(grecs) or g["key"], "copies": n})
        return out

    def for_species(self, recs):
        """RefSeq 16S of the type strain of a species (by species name + type-strain number)."""
        out = []
        for r in recs:
            sp = norm_name(r["name"])
            for _, sk in strain_keys(r["values"].get("type_strains")):
                for e in self.by_strain.get((sp, sk), []):
                    if e not in out:
                        out.append(e)
        if not out:
            for r in recs:
                for e in self.type_of_species.get(norm_name(r["name"]), []):
                    if e not in out:
                        out.append(e)
        return out


def ssu_text(seqs, grecs=None):
    """Display: a database accession where there is one; for 16S found by us the number of copies."""
    for e in seqs:
        if e["kind"] == "library" and not ACC_RE.fullmatch(e["id"]):          # e.g. NR_025863.1
            return "%s (%s bp)" % (e["id"], e["length"]) if e.get("length") else e["id"]
    copies = _num(_values(grecs or [], {"NCBI": "copies", "GTDB": "ssu_count", "SeqCode": "number_of_16s"},
                          GENOME_PRIORITY)[0]) if grecs else ""
    for e in seqs:
        if e["kind"] in ("library", "extracted"):
            many = copies not in ("", "0", "1") and re.match(r"^\d+$", copies or "")
            return "%s copies, longest %s bp" % (copies, e["length"]) if many else "%s bp" % e["length"]
        if e["kind"] == "genome":
            return "%s copies (not extracted)" % e["copies"]
    if grecs and _no16s(grecs):
        return "none"
    return ""


def build_tree(records, queries=(), ident=None, gen_sub=None, sp_sub=None, ani=None, ssu=None, primary="LPSN"):
    """Merged table arranged like the classification: No. (1, 1.1, 1.1.1 ...), one column per rank (the name in
    the column of its rank), Sources, the columns of CORE / OTHER_COLS, 16S identity and ANI to each input.
    Information of GTDB / LPSN / SeqCode goes on a genome row only with evidence (accession / strain number);
    taxon information is on the taxon's own row. Returns header, rows, notes, column meta, row meta."""
    taxa, genomes = integrate(records, primary)
    npri = name_priority(primary)
    lpsn_first = (primary or "GTDB").upper() == "LPSN"
    lpsn_sp = {norm_name(r["name"]): r for r in records if r["source"] == "LPSN" and r["rank"] == "species"}

    lpsn_ts = {}
    for r in lpsn_sp.values():
        gen = norm_name(r["name"]).split(" ")[0]
        for kind, x in strain_keys(r["values"].get("type_strains")):
            for kk in lookup_keys(kind, x, [gen]):
                lpsn_ts.setdefault(kk, []).append(r)

    def correct_also(trecs, grecs):
        """GTDB primary: other LPSN names whose type strain this genome is too - the correct name of a homotypic
        synonym, or a name GTDB puts in another species -, shown under Other names and seen by the row filter
        'LPSN type strains'."""
        if lpsn_first:
            return []
        genera = {norm_name(x).split(" ")[0] for r in grecs for x in
                  (r["lineage"].get("species"), r["values"].get("organism"), r["values"].get("ncbi_name")) if x}
        genera |= {re.sub(r"_[a-z]+$", "", norm_name(r["lineage"].get("genus") or "")) for r in grecs}
        out = []
        for r in grecs:
            for fld in ("strain", "culture_collection"):
                for kind, x in strain_keys(r["values"].get(fld)):
                    for kk in lookup_keys(kind, x, genera):
                        out += [c for c in lpsn_ts.get(kk, []) if c not in trecs and c not in out]
        return out
    from .gtdb import is_placeholder
    ident, gen_sub, sp_sub, ani = ident or {}, gen_sub or {}, sp_sub or {}, ani or {}
    labels = list(dict.fromkeys(lab for lab, _ in queries))
    ani_inputs = list(dict.fromkeys(inp for inp, _ in ani))
    anc = _ancestor_map(records)
    # ---- tree nodes: (rank, norm name) -> node
    nodes = {}

    def node(rank, name):
        k = (rank, norm_name(name))
        if k not in nodes:
            nodes[k] = {"rank": rank, "name": name, "parent": None, "children": [], "entity": None, "key": k,
                        "genomes": [], "differ": [], "placed": False}
        return nodes[k]

    def link(child, parent):
        child["parent"] = parent["key"]
        parent["children"].append(child["key"])
        child["placed"] = True

    def root_unclassified():
        u = node("unclassified", UNCLASSIFIED)
        u["placed"] = True
        return u

    def attach(child, lin):
        """Hang a taxon under its higher taxa, from the lowest known rank upwards; stops at the first higher
        taxon that is already placed (so a taxon placed differently by another source is merged into the tree
        as it stands, following the priority order)."""
        if child["placed"]:
            return
        prev = child
        for hr in reversed(TREE_RANKS[:TREE_RANKS.index(child["rank"])]):
            if not lin.get(hr):
                continue
            n = node(hr, lin[hr])
            if n is prev:
                continue
            link(prev, n)
            if n["placed"]:
                return
            prev = n
        if prev is child:
            link(child, root_unclassified())
        else:
            prev["placed"] = True             # top of the tree

    def unclassified_under(word):
        """'Unclassified' group under the higher taxon named in a name like 'Abiotrophia sp.' or 'Aerococcaceae
        bacterium'; None if no such taxon is known."""
        w = norm_name(word)
        for rk in ("genus", "family", "order", "class", "phylum", "domain"):
            if (rk, w) in nodes or (rk, w) in anc:
                t = nodes.get((rk, w))
                if t is None:
                    t = node(rk, word)
                    attach(t, _place(rk, word, [], anc)[0])
                k = ("unclassified", t["key"])
                if k not in nodes:
                    nodes[k] = {"rank": "unclassified", "name": UNCLASSIFIED, "parent": None, "children": [],
                                "entity": None, "key": k, "genomes": [], "differ": [], "placed": False,
                                "col_rank": TREE_RANKS[TREE_RANKS.index(rk) + 1]}
                    link(nodes[k], t)
                return nodes[k]
        return None

    order = sorted(taxa.items(), key=lambda kv: TREE_RANKS.index(kv[1]["rank"]) if kv[1]["rank"] in TREE_RANKS
                   else 99)
    ent_node = {}
    for tkey, e in order:
        if e["rank"] not in TREE_RANKS:
            continue
        # name of the primary classification; a GTDB placeholder (sp012345678) only when no other name exists;
        # among LPSN names the correct one (a synonym entity has only its own name)
        cand = {}
        for r in sorted(e["records"], key=_is_synonym):
            if r["source"] == "GTDB" and e["rank"] == "species" and is_placeholder(r["name"]):
                continue
            cand.setdefault(r["source"], r["name"])
        name = _pick(cand, npri if e["rank"] in ("species", "subspecies") else TAXON_PRIORITY)[0] or \
            next((r["name"] for r in e["records"]), "")
        if e.get("unassigned") and not is_binomial(name):
            w = name.replace("Candidatus ", "").replace("[", "").replace("]", "").split()
            u = unclassified_under(w[0]) if w else None
            ent_node[tkey] = u or root_unclassified()
            continue
        n = node(e["rank"], name)
        if n["entity"] is None:
            n["entity"] = (tkey, e)
        else:                               # same name from another grouping: combine
            n["entity"] = (n["entity"][0], {"rank": e["rank"], "records": n["entity"][1]["records"] + e["records"],
                                            "genomes": n["entity"][1]["genomes"] + e["genomes"],
                                            "type_elsewhere": set(n["entity"][1].get("type_elsewhere") or ()) |
                                            set(e.get("type_elsewhere") or ())})
        lin, differ = _place(e["rank"], name, e["records"], anc, npri)
        if e.get("unassigned") and "genus" not in lin and name.split()[0:1]:
            g = name.replace("Candidatus ", "").split()[0]
            if ("genus", norm_name(g)) in nodes or ("genus", norm_name(g)) in anc:
                lin["genus"] = nodes.get(("genus", norm_name(g)), {"name": g})["name"]
                lin.update({hr: v for hr, v in _place("genus", g, [], anc)[0].items() if hr not in lin})
        n["differ"] = sorted(set(n["differ"] + differ))
        attach(n, lin)
        ent_node[tkey] = n
    for g in genomes:
        for t in [g["taxon"]] + list(g.get("also") or ()):
            n = ent_node.get(t)
            if n is None:
                n = root_unclassified()
            if g not in n["genomes"]:
                n["genomes"].append(g)
    # ---- columns
    ranks_used = [r for r in TREE_RANKS if r == "genome" and genomes or
                  any(n["rank"] == r for n in nodes.values())]
    header = ["No."] + [r.capitalize() for r in ranks_used] + ["Sources"]
    cmeta = [{"id": "fixed:" + h, "group": "fixed", "level": "fixed"} for h in header]
    for k, h, level, d in CORE:
        header.append(h)
        cmeta.append({"id": "core:" + k, "option": "core:" + k, "group": "core", "level": level, "default": d})
    for s, cols in OTHER_COLS.items():
        for k, h in cols:
            header.append("%s: %s" % (s, h))
            cmeta.append({"id": "%s:%s" % (s, k), "option": "%s:others" % s, "group": s, "default": False,
                          "level": "genome" if k in OTHER_GENOME_LEVEL.get(s, ()) else "taxon"})
    idh = ["16S identity: %s (%%)" % lab for lab in labels] + (["16S identity max (%)"] if labels else []) + \
        ["ANI to %s (%%, coverage)" % inp for inp in ani_inputs]
    header += idh
    cmeta += [{"id": "identity:" + h, "group": "identity", "level": "fixed"} for h in idh]
    col = {m["id"]: i for i, m in enumerate(cmeta)}
    rows, notes, rmeta = [], [], []

    def new_row(code, rank, name, col_rank=None):
        row = [""] * len(header)
        row[0] = code
        if rank in ranks_used:
            row[1 + ranks_used.index(rank)] = name
        elif rank == "unclassified":
            row[1 + (ranks_used.index(col_rank) if col_rank in ranks_used else 0)] = name
        return row

    def put(row, note, cid, val, conf=None):
        if cid in col:
            row[col[cid]] = "" if val is None else str(val)
            if conf:
                note[col[cid]] = conf

    def ident_vals(sub):
        vals = [ident.get((lab, sub)) if sub else None for lab in labels]
        best = max([v[0] for v in vals if v] or [None]) if any(vals) else None
        return vals, best

    def taxon_row(code, n, n_genomes):
        e = n["entity"][1] if n["entity"] else None
        # the records of the row's own name first: status, type strains … are those of this name, not of a synonym
        recs = sorted(e["records"], key=lambda r: norm_name(r["name"]) != norm_name(n["name"])) if e else []
        row, note = new_row(code, n["rank"], n["name"], n.get("col_rank")), {}
        srcs = sorted({r["source"] for r in recs if r["source"] != "NCBI"}, key=SOURCES.index)
        put(row, note, "fixed:Sources", ", ".join(srcs))
        nom, c1 = _values(recs, {"LPSN": "nomenclatural_status", "SeqCode": "nomenclatural_status"},
                          TAXON_PRIORITY, "nomenclatural_status")
        tax, c2 = _values(recs, {"LPSN": "taxonomic_status", "SeqCode": "taxonomic_status"}, TAXON_PRIORITY,
                          "taxonomic_status")
        put(row, note, "core:status", "; ".join(x for x in (nom, tax) if x),
            dict((c1 or {}), **{k + " (taxonomic)": v for k, v in (c2 or {}).items()}) or None)
        other = []
        for r in recs:
            if r["source"] != "NCBI" and norm_name(r["name"]) != norm_name(n["name"]):
                st = (r["values"].get("taxonomic_status") or "").lower()
                other.append("%s: %s%s" % (r["source"], "synonym " if "synonym" in st else "", r["name"]))
        for key, lab in (("correct_name", "correct name"), ("basonym", "basonym")):
            v = _src_values(recs, "LPSN", key)
            if v and norm_name(v) != norm_name(n["name"]):
                other.append("%s: %s" % (lab, v))
        put(row, note, "core:other_names", "; ".join(dict.fromkeys(other)))
        if n["rank"] in ("species", "subspecies"):
            v, c = _values(recs, COMMON_MAP["type_strains"], TAXON_PRIORITY, "type_strains")
            put(row, note, "core:type_strains", v, c)
        elif n["rank"] == "genus":
            put(row, note, "core:type_strains", "")
        put(row, note, "core:genomes", n_genomes or "")
        au, _ = _values(recs, COMMON_MAP["authors"], TAXON_PRIORITY)
        yr, _ = _values(recs, COMMON_MAP["year"], TAXON_PRIORITY)
        ti, _ = _values(recs, COMMON_MAP["pub_title"], TAXON_PRIORITY)
        li, _ = _values(recs, COMMON_MAP["pub_link"], TAXON_PRIORITY)
        pub = " ".join(x for x in (("%s %s" % (au, yr)).strip() + (":" if ti else ""), ti, li) if x)
        put(row, note, "core:publication", pub)
        nts = []
        if n["differ"]:
            nts.append("placed differently: " + ", ".join(n["differ"]))
        if n["rank"] == "species" and any(r["source"] in ("LPSN", "SeqCode") and r["values"].get("type_strains")
                                          for r in recs) and not n.get("type_found"):
            where = sorted((n["entity"][1] if n["entity"] else {}).get("type_elsewhere") or ())
            nts.append("type-strain genome in another GTDB species: " + ", ".join(where) if where else
                       "no genome of the type strain found")
        put(row, note, "core:notes", "; ".join(nts))
        for s, cols in OTHER_COLS.items():
            for k, _h in cols:
                if k not in OTHER_GENOME_LEVEL.get(s, ()):
                    put(row, note, "%s:%s" % (s, k), _src_values(recs, s, k))
        best = None
        if labels and n["rank"] in ("species", "subspecies") and e is not None:
            vals, best = ident_vals(sp_sub.get(n["entity"][0]))
            for lab, v in zip(labels, vals):
                put(row, note, "identity:16S identity: %s (%%)" % lab, "%.2f" % v[0] if v else "")
            put(row, note, "identity:16S identity max (%)", "%.2f" % best if best is not None else "")
        seqs = ssu.for_species(recs) if ssu and n["rank"] in ("species", "subspecies") and recs else []
        if seqs:
            put(row, note, "core:ssu", ssu_text(seqs))
        # LPSN status group of the row's own name (LPSN decides when the sources differ): row filter
        # 'LPSN type strains' for species rows without genome
        lp = [r for r in recs if r["source"] == "LPSN"]
        own = [r for r in lp if norm_name(r["name"]) == norm_name(n["name"])] or lp
        return row, note, {"rank": n["rank"], "ident": best, "ssu": seqs, "name": n["name"],
                           "lpsn_cat": lpsn_category(own[0]) if own else "",
                           "sc": any(r["source"] == "SeqCode" for r in recs)}

    def genome_row(code, n, g):
        e = n["entity"][1] if n["entity"] else {"records": []}
        grecs = g["records"]
        trecs, ev = match_records(e, g) if n["entity"] else ([], "")
        acc = _genome_acc(grecs) or g["key"]
        row, note = new_row(code, "genome", acc), {}
        srcs = []
        for s in ("GTDB", "SeqCode", "NCBI"):
            rs = [r for r in grecs if r["source"] == s]
            if rs:
                srcs.append("GTDB (representative)" if s == "GTDB" and any(r["values"].get("is_rep") == "yes"
                                                                            for r in rs) else
                            "SeqCode (type genome)" if s == "SeqCode" else
                            ("NCBI (type material)" if all(r["values"].get("type_lookup") for r in rs)
                             else "NCBI new genome") if s == "NCBI" else s)
        syn = sorted({" ".join(x.split("type strain of synonym ", 1)[1].split()[:2])
                      for x in ev.split("; ") if "type strain of synonym" in x})
        if any(r["source"] == "LPSN" for r in trecs):
            srcs.append("LPSN (type strain of synonym %s)" % ", ".join(syn) if syn and not any(
                x.startswith("LPSN: type strain ") and "synonym" not in x for x in ev.split("; "))
                else "LPSN (type strain)")
        if any(r["source"] == "SeqCode" for r in trecs) and "SeqCode (type genome)" not in srcs:
            srcs.append("SeqCode (type strain)")
        put(row, note, "fixed:Sources", ", ".join(srcs))
        # species column of a genome row: the name the sources give this genome (GTDB species, else NCBI)
        own = _own_name(grecs)
        org = _values(grecs, {"NCBI": "organism", "GTDB": "ncbi_name"}, GENOME_PRIORITY)[0]
        shown = own or (" ".join(org.split()[:2]) if org else "") or n["name"]
        if "species" in ranks_used:
            row[1 + ranks_used.index("species")] = shown
        other = []
        org2 = " ".join(org.replace("Candidatus ", "").split()[:2]) if org else ""
        if org2 and norm_name(org2) != norm_name(shown):
            other.append("NCBI: %s" % org)
        also = correct_also(trecs, grecs)
        for c in also:
            other.append("LPSN: type strain of %s (%s)" % (c["name"], c["values"].get("taxonomic_status") or
                                                           c["values"].get("nomenclatural_status") or "?"))
        put(row, note, "core:other_names", "; ".join(other))
        v, c = _values(grecs, COMMON_MAP["strain"], GENOME_PRIORITY, "strain")
        put(row, note, "core:strain", v, c)
        tm, c = _values(grecs, COMMON_MAP["type_material"], GENOME_PRIORITY)
        matched = [x for x in ev.split("; ") if ("type strain" in x or "type genome" in x) and not x.startswith("CHECK")]
        if matched:
            n["type_found"] = True
            tm = "type strain (%s)" % ", ".join(m.replace("type strain ", "").replace("type genome ", "")
                                               for m in matched) + ("; NCBI/GTDB: " + tm if tm else "")
        put(row, note, "core:type_material", tm, c)
        kind = _values(grecs, COMMON_MAP["genome_kind"], GENOME_PRIORITY)[0]
        put(row, note, "core:genome_kind", "MAG" if "mag" in kind.lower() or "metagenom" in kind.lower() else
            ("isolate" if kind else ""))
        for k in ("completeness", "contamination", "genome_size", "gc"):
            v, c = _values(grecs, COMMON_MAP[k], GENOME_PRIORITY, k)
            put(row, note, "core:" + k, _num(v) if v else "", c)
        seqs = ssu.for_genome(g, grecs, shown) if ssu else []
        put(row, note, "core:ssu", ssu_text(seqs, grecs) if ssu else _ssu_text(grecs))
        lvl = _values(grecs, COMMON_MAP["assembly_level"], GENOME_PRIORITY)[0]
        ctg = _num(_values(grecs, COMMON_MAP["contigs"], GENOME_PRIORITY)[0])
        n50 = _num(_values(grecs, COMMON_MAP["n50"], GENOME_PRIORITY)[0])
        put(row, note, "core:assembly", "; ".join(x for x in (lvl, "%s contigs" % ctg if ctg else "",
                                                              "N50 %s" % n50 if n50 else "") if x))
        nts = [x for x in ev.split("; ") if x and x.startswith(("CAUTION", "CHECK"))]
        lc = _src_values(grecs, "NCBI", "lookup_check")
        if lc and not any(x.startswith("CHECK") for x in nts):
            nts.append("CHECK: found in NCBI by %s" % lc)
        tc = _src_values(grecs, "NCBI", "taxcheck")
        if tc and not tc.startswith("OK"):
            nts.append("NCBI ANI check: " + tc)
        at = _src_values(grecs, "NCBI", "atypical")
        if at:
            nts.append("atypical: " + at)
        put(row, note, "core:notes", "; ".join(nts))
        for s, cols in OTHER_COLS.items():
            for k, _h in cols:
                if k in OTHER_GENOME_LEVEL.get(s, ()):
                    put(row, note, "%s:%s" % (s, k), _src_values(grecs, s, k))
        best = None
        if labels:
            vals, best = ident_vals(gen_sub.get(g["key"]))
            for lab, v in zip(labels, vals):
                put(row, note, "identity:16S identity: %s (%%)" % lab, "%.2f" % v[0] if v else "")
            put(row, note, "identity:16S identity max (%)", "%.2f" % best if best is not None else "")
        best_ani = None
        for inp in ani_inputs:
            a = ani.get((inp, g["key"]))
            if a:
                val, cov = a
                try:
                    best_ani = max(best_ani or 0.0, float(val))
                except ValueError:
                    best_ani = best_ani or 0.0
                put(row, note, "identity:ANI to %s (%%, coverage)" % inp,
                    "%s (%s %%)" % (val, cov) if cov and not val.startswith("n.d.") else val)
        rep = any(r["source"] == "GTDB" and r["values"].get("is_rep") == "yes" for r in grecs)
        return row, note, {"rank": "genome", "genome": acc, "ident": best, "ani": best_ani,
                           "new": all(r["source"] == "NCBI" and not r["values"].get("type_lookup") for r in grecs),
                           "no16s": _no16s(grecs),
                           "type": bool(matched) or _is_type(grecs), "head_ok": bool(matched) or rep,
                           "ts": bool(matched), "rep": rep, "ssu": seqs, "name": shown,
                           "ts_lpsn": any(x.startswith("LPSN:") for x in matched) or bool(also),
                           "ts_sc": any(x.startswith("SeqCode:") for x in matched),
                           # LPSN status of the name(s) whose type strain this genome is
                           # LPSN primary: the status of the row's own name (what the Status column shows) when
                           # the genome is its type strain; GTDB primary: every LPSN name it is the type strain of
                           # (Status and Other names together)
                           "ts_lpsn_cat": sorted({lpsn_category(r) for r in (
                               [r for r in trecs if r["source"] == "LPSN" and norm_name(r["name"]) == norm_name(n["name"])]
                               if lpsn_first and any(r["source"] == "LPSN" and norm_name(r["name"]) == norm_name(n["name"])
                                                     for r in trecs)
                               else [r for r in trecs if r["source"] == "LPSN"] + also)}),
                           # whose type strain this genome is (same key in a species = same strain)
                           "ts_key": "; ".join(sorted({("synonym " + " ".join(x.split("synonym ", 1)[1].split()[:2]))
                                                       if "type strain of synonym" in x else "name"
                                                       for x in matched})) or
                                     ("type material" if _is_type(grecs) else "")}

    def genome_sort(g):
        e = None
        recs = g["records"]
        rep = any(r["source"] == "GTDB" and r["values"].get("is_rep") == "yes" for r in recs)
        sub = gen_sub.get(g["key"])
        best = max([ident[(lab, sub)][0] for lab in labels if (lab, sub) in ident] or [0])
        a = max([float(v[0]) for (inp, k), v in ani.items() if k == g["key"] and re.match(r"^[\d.]+$", v[0])]
                or [0])
        del e
        # copies of the same strain: the one named by a culture-collection number, then the better assembly
        st = _values(recs, COMMON_MAP["strain"], GENOME_PRIORITY, "strain")[0]
        cc = any(k == "cc" for k, _ in strain_keys(st))
        lv = " ".join(str(r["values"].get("assembly_level") or "") for r in recs).lower()
        level = 0 if "complete" in lv else 1 if "chromosome" in lv else 2 if "scaffold" in lv else 3
        typ = _is_type(recs)
        return (not typ, not rep, typ and not cc, -max(best, a), level, g["key"])

    def count(n):
        return len(n["genomes"]) + sum(count(nodes[c]) for c in n["children"])

    def merge_rows(tr, tn, gr, gn):
        """Species row + its type-strain / representative genome row -> one row."""
        out, nt = list(tr), dict(tn)
        for c, m in enumerate(cmeta):
            if m["id"] == "fixed:Sources":
                parts = [x for x in gr[c].split(", ") if x]
                for x in tr[c].split(", "):
                    if x and not any(p.startswith(x) for p in parts):
                        parts.append(x)
                out[c] = ", ".join(parts)
            elif m["id"] == "core:notes":
                out[c] = "; ".join(x for x in (tr[c], gr[c]) if x)
            elif m["group"] == "identity":
                out[c] = gr[c] or tr[c]
            elif m["id"].startswith("fixed:") and m["id"] != "fixed:Genome":
                continue
            elif not out[c]:
                out[c] = gr[c]
                if c in gn:
                    nt[c] = gn[c]
        return out, nt

    def emit(n, code):
        kids = sorted({c: nodes[c] for c in n["children"]}.values(),
                      key=lambda x: (x["name"] == UNCLASSIFIED, norm_name(x["name"])))
        gs = sorted(n["genomes"], key=genome_sort)
        start = len(rows)
        rows.append(None)
        notes.append(None)
        rmeta.append(None)
        head = None
        if n["rank"] in ("species", "subspecies") and gs:
            hr, hn, hm = genome_row(code, n, gs[0])
            if hm["head_ok"]:                 # species information on the row of its type strain / representative
                head = (hr, hn, hm)
                gs = gs[1:]
        i = 0
        for k in kids:
            i += 1
            emit(k, "%s.%d" % (code, i))
        for g in gs:
            i += 1
            r, nt, m = genome_row("%s.%d" % (code, i), n, g)
            rows.append(r)
            notes.append(nt)
            rmeta.append(dict(m, code="%s.%d" % (code, i)))
        r, nt, m = taxon_row(code, n, count(n))     # after its genomes: knows whether the type strain was found
        m = dict(m, code=code, children=len(kids) + len(gs), known=n["entity"] is not None)
        if head:
            hr, hn, hm = head
            r, nt = merge_rows(r, nt, hr, hn)
            m.update(genome=hm["genome"], ani=hm["ani"], new=hm["new"], no16s=hm["no16s"], type=True,
                     ts=hm["ts"], rep=hm["rep"], ts_lpsn=hm["ts_lpsn"], ts_sc=hm["ts_sc"], ts_key=hm["ts_key"],
                     ts_lpsn_cat=hm["ts_lpsn_cat"],
                     ssu=hm["ssu"] + [x for x in m.get("ssu", []) if x not in hm["ssu"]],
                     ident=hm["ident"] if hm["ident"] is not None else m.get("ident"))
        rows[start], notes[start], rmeta[start] = r, nt, m

    roots = sorted([n for n in nodes.values() if n["parent"] is None and (n["children"] or n["genomes"] or
                                                                          n["entity"])],
                   key=lambda x: (x["rank"] == "unclassified", TREE_RANKS.index(x["rank"])
                                  if x["rank"] in TREE_RANKS else 99, norm_name(x["name"])))
    for i, n in enumerate(roots, 1):
        emit(n, str(i))
    for i, h in enumerate(header):
        cmeta[i]["header"] = h
    return header, rows, notes, cmeta, rmeta


def collect(datadir, groups, files, blast_bin=None, progress=log, type_lookup=True, api_key=None, primary="LPSN"):
    """groups: items of list_groups(); files: selected items of group_files() + imported tables. All rows and
    columns; filters and column choices are made in the table window. Network only for type_lookup: genomes of
    type strains that no source file holds are looked up in NCBI (cached)."""
    records = []
    for f in files:
        try:
            recs = load_file(datadir, f, None, progress)
        except Exception as e:
            progress("WARNING: %s not read: %s" % (f.get("label") or f["path"], e))
            continue
        progress("%-60s %6d records" % ((f.get("label") or os.path.basename(f["path"]))[:60], len(recs)))
        records += recs
    if type_lookup:
        try:
            records += lookup_type_genomes(datadir, records, api_key, progress)
        except Exception as e:
            progress("WARNING: type-strain genomes not looked up: %s" % e)
    queries = input_queries(groups)
    taxa, genomes = integrate(records, primary)
    ident, gen_sub, sp_sub = {}, {}, {}
    if queries:
        try:
            subj, gen_sub, sp_sub = subject_16s(datadir, groups, taxa, genomes)
            ident = identities(queries, subj, blast_bin, progress)
        except Exception as e:
            progress("WARNING: 16S identities not computed: %s" % e)
    ani = {}
    for f in files:
        if f.get("kind") == "ani":
            for r in read_ani(f["path"]):
                if r["input"] in f.get("members", [r["input"]]):
                    ani[(r["input"], acc_key(r["accession"]))] = (
                        r["ANI (%)"] or "n.d. (< %d matching fragments)" % ANI_MIN_FRAGMENTS,
                        r.get("coverage (%)", ""))
    try:
        ssu = SsuIndex(datadir)
    except Exception as e:
        progress("WARNING: 16S locations not available: %s" % e)
        ssu = None
    header, rows, notes, cmeta, rmeta = build_tree(records, queries, ident, gen_sub, sp_sub, ani, ssu,
                                                   primary)
    n_g = sum(1 for m in rmeta if m.get("genome"))
    n_u = sum(1 for m in rmeta if m["rank"] == "unclassified")
    progress("%d rows: %d genomes, %d taxa%s" % (len(rows), n_g, sum(1 for m in rmeta if m["rank"] != "genome"),
                                                 " (with an 'Unclassified' group)" if n_u else ""))
    return header, rows, notes, cmeta, rmeta


def out_name(groups):
    if len(groups) == 1:
        g = groups[0]
        base = "%s_%s" % (g["prefix"], g["members"][0])
    else:
        base = "collect_%dgroups_%s" % (len(groups), datetime.date.today().strftime("%Y%m%d"))
    return re.sub(r"[^A-Za-z0-9._-]+", "_", base).strip("_")


SSU_COLS = ["No.", "name", "genome", "kind", "source", "file", "sequence id", "length (bp)", "copies"]


def write_ssu_list(path, rmeta):
    """Every 16S rRNA gene sequence known for the rows of a merged table, one line each (best first per row): kind
    library / extracted = sequence in a FASTA file (path relative to the data folder); genome = copies counted
    but not extracted (to be extracted from the genome file)."""
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(SSU_COLS) + "\n")
        for m in rmeta:
            for e in m.get("ssu") or []:
                f.write("\t".join(str(x) for x in (m.get("code", ""), m.get("name", ""), m.get("genome", ""),
                                                   e["kind"], e.get("library", ""), e.get("file", ""), e["id"],
                                                   e.get("length", ""), e.get("copies", ""))) + "\n")


def read_ssu(datadir, entry):
    """Sequence of one 16S entry (library / extracted); None for kind 'genome'."""
    if entry.get("kind") not in ("library", "extracted") or not entry.get("file"):
        return None
    p = entry["file"] if os.path.isabs(entry["file"]) else os.path.join(datadir, entry["file"])
    for h, seq in nearest.read_fasta(p):
        if h.split()[0] == entry["id"]:
            return seq
    return None


def save(datadir, groups, files, header, rows, notes, cmeta, rmeta, fmt="tsv"):
    """data/results/Collect/<name>/: <name>_merged.tsv (+ .xlsx), _columns.json (column options), _rows.json
    (rank / filters of each row), _conflicts.json, settings.json."""
    name = out_name(groups)
    folder = os.path.join(res_dir(datadir, "Collect"), name)
    os.makedirs(folder, exist_ok=True)
    p = os.path.join(folder, "%s_merged.tsv" % name)
    write_tsv(p, header, rows)
    if fmt == "xlsx":
        write_xlsx(p[:-4] + ".xlsx", header, rows, sheet="merged")
    write_json(os.path.join(folder, "%s_columns.json" % name), cmeta)
    write_json(os.path.join(folder, "%s_rows.json" % name), rmeta)
    write_ssu_list(os.path.join(folder, "%s_16S.tsv" % name), rmeta)
    write_json(os.path.join(folder, "%s_conflicts.json" % name),
               [{str(k): v for k, v in n.items()} for n in notes])
    write_json(os.path.join(folder, "settings.json"), {"groups": [g["id"] for g in groups],
                                                       "files": [f["path"] for f in files],
                                                       "date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
                                                       "format": 2})
    return p


# ====================================================================== genome datasets
TYPE_LABELS = {"genome": "Genome sequences (.fna)", "protein": "Proteins (.faa)", "gff": "Annotation (.gff)",
               "cds": "CDS sequences (_cds.fna)", "gbff": "GenBank flat file (.gbff)"}


def dataset_dir(datadir, name=""):
    return os.path.join(res_dir(datadir, "Genomes"), name) if name else res_dir(datadir, "Genomes")


ACC_RE = re.compile(r"\bGC[AF]_\d{9}\.\d+\b")


def table_accessions(header, rows):
    """[(accession, name)] of a table (table order, no duplicates): the 'Genome accession' column, or - for a plain
    list / a table without that header - every GCA_/GCF_ accession found in the cells (header line included)."""
    out, seen = [], set()
    ia = header.index("Genome accession") if "Genome accession" in header else None
    iname = header.index("Name") if "Name" in header else None
    if ia is not None:
        for r in rows:
            acc = (r[ia] if ia < len(r) else "").strip()
            if ACC_RE.fullmatch(acc) and acc not in seen:
                seen.add(acc)
                out.append((acc, r[iname] if iname is not None and iname < len(r) else ""))
        return out
    for r in [header] + rows:
        for cell in r:
            for acc in ACC_RE.findall(cell):
                if acc not in seen:
                    seen.add(acc)
                    out.append((acc, ""))
    return out


# ---- where genome files are (registry for downloads, user genomes and the step-2 cache)
REGISTRY_COLS = ["id", "type", "path", "origin", "date"]


def registry_path(datadir):
    return os.path.join(nearest.genome_dir(datadir), "genome_files.tsv")


def read_registry(datadir):
    p = registry_path(datadir)
    if not os.path.exists(p):
        return []
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def register_files(datadir, entries):
    """entries: [(id, type, path, origin)]; one line per id + type + path."""
    rows = read_registry(datadir)
    have = {(r["id"], r["type"], r["path"]) for r in rows}
    date = datetime.date.today().isoformat()
    for e in entries:
        if (e[0], e[1], e[2]) not in have:
            rows.append(dict(zip(REGISTRY_COLS, list(e) + [date])))
            have.add((e[0], e[1], e[2]))
    os.makedirs(os.path.dirname(registry_path(datadir)), exist_ok=True)
    with open(registry_path(datadir), "w", encoding="utf-8") as f:
        f.write("\t".join(REGISTRY_COLS) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, "")).replace("\t", " ") for c in REGISTRY_COLS) + "\n")


def _same_genome(a, b):
    return a == b or (acc_key(a) and acc_key(a) == acc_key(b) and a.split(".")[-1] == b.split(".")[-1])


def local_file(datadir, acc, ftype="genome", registry=None):
    """Path of a local file of this genome (registry, step-2 cache, earlier datasets), or None."""
    for r in (registry if registry is not None else read_registry(datadir)):
        if r["type"] == ftype and _same_genome(r["id"], acc) and os.path.exists(r["path"]):
            return r["path"]
    if ftype == "genome":
        for a in (acc, acc.replace("GCA_", "GCF_") if acc.startswith("GCA_") else acc.replace("GCF_", "GCA_")):
            p = os.path.join(nearest.genome_dir(datadir), "fasta", a + ".fna.gz")
            if os.path.exists(p):
                return p
    suffix = ncbi_suffix(ftype)
    for p in glob.glob(os.path.join(dataset_dir(datadir), "*", ftype, acc + "*" + suffix)):
        return p
    return None


def ncbi_suffix(ftype):
    from . import ncbi
    return ncbi.DOWNLOAD_TYPES.get(ftype, ("", ".fna"))[1]


def list_datasets(datadir):
    out = []
    base = dataset_dir(datadir)
    if not os.path.isdir(base):
        return out
    for d in os.listdir(base):
        m = os.path.join(base, d, "manifest.json")
        if os.path.exists(m):
            try:
                out.append(dict(read_json(m), folder=os.path.join(base, d)))
            except ValueError:
                pass
    return sorted(out, key=lambda x: x.get("date", ""), reverse=True)


def download_dataset(datadir, table, name, types=("genome",), api_key=None, progress=log):
    """Genome files of the genomes in a table (merged table, saved view, any table with GCA_/GCF_ accessions)
    into data/results/Genomes/<name>/ (one folder per file type, files <accession><suffix>). Genomes whose
    requested files are already on this computer (earlier datasets, step-2 cache, user files - see
    databases/genomes/genome_files.tsv) are not downloaded again; local.tsv lists where they are.
    Also dataset.tsv (the rows), manifest.json, failed.txt, DESCRIPTION.md."""
    from . import ncbi
    header, rows = read_table(table)
    pairs = table_accessions(header, rows)
    if not pairs:
        raise ValueError("no genome accession (GCA_/GCF_) in %s" % table)
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_") or "dataset"
    out = dataset_dir(datadir, name)
    os.makedirs(out, exist_ok=True)
    accs = [a for a, _ in pairs]
    reg = read_registry(datadir)
    local, todo = {}, []
    for a in accs:
        found = {t: local_file(datadir, a, t, reg) for t in types}
        if all(found.values()):
            local[a] = found
        else:
            todo.append(a)
    progress("Dataset %s: %d genomes in the list, %d already on this computer, %d to download (%s)" % (
        name, len(accs), len(local), len(todo), ", ".join(types)))
    done, failed = ncbi.download_genomes(todo, out, api_key, None, progress, types=types, subdirs=True) \
        if todo else (0, [])
    entries = []
    for t in types:
        for a in todo:
            p = os.path.join(out, t, a + ncbi_suffix(t))
            if os.path.exists(p):
                entries.append((a, t, p, "dataset " + name))
    register_files(datadir, entries)
    with open(os.path.join(out, "dataset.tsv"), "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(x.replace("\t", " ") for x in r) + "\n")
    with open(os.path.join(out, "local.tsv"), "w", encoding="utf-8") as f:
        f.write("accession\ttype\tpath\n")
        for a, found in local.items():
            for t, p in found.items():
                f.write("%s\t%s\t%s\n" % (a, t, p))
    with open(os.path.join(out, "failed.txt"), "w") as f:
        f.write("".join(a + "\n" for a in failed))
    man = {"name": name, "date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "source": table,
           "types": list(types), "genomes": len(accs), "done": done, "local": len(local), "failed": len(failed)}
    write_json(os.path.join(out, "manifest.json"), man)
    with open(os.path.join(out, "DESCRIPTION.md"), "w", encoding="utf-8") as f:
        f.write("# Genome dataset %s\n\nMade by TG-hunter (3.0 Collect genomes) on %s from `%s`.\n\n"
                "- Genomes in the list: %d; downloaded now: %d; already on this computer: %d (local.tsv: where); "
                "failed: %d (failed.txt)\n- File types: %s (one folder per type), file names <accession><suffix>\n"
                "- Source: NCBI Datasets\n- dataset.tsv: the table rows of this dataset\n- All genome files known "
                "to TG-hunter: databases/genomes/genome_files.tsv\n" % (
                    name, man["date"], table, len(accs), done, len(local), len(failed),
                    ", ".join(TYPE_LABELS[t] for t in types)))
    progress("Dataset written: %s (downloaded %d, already local %d, failed %d)" % (out, done, len(local),
                                                                                  len(failed)))
    return out, man


# ====================================================================== ANI for genomes without (enough) 16S
ANI_MIN_FRAGMENTS = 50
ANI_COLS = ["input", "input genome", "accession", "name", "target 16S", "ANI (%)", "SD (%)", "coverage (%)",
            "fragments", "fragments (smaller genome)", "one-way ANI 1 (%)", "one-way ANI 2 (%)", "date"]


def input_genome(an, u):
    """Genome file of an input: the input genome itself, or a file given by the user."""
    p = u.get("genome_file") or (u.get("source") if u.get("kind") == "genome" else None)
    return p if p and os.path.exists(p) else None


def set_input_genome(datadir, an, uid, path):
    for u in an.state["units"]:
        if u["id"] == uid:
            u["genome_file"] = os.path.abspath(path)
    an.save()
    register_files(datadir, [("%s|%s" % (an.state["prefix"], uid), "genome", os.path.abspath(path), "user input")])


def short_16s(grecs, min_len):
    """True if the genome has no 16S rRNA gene or only a shorter one (as far as known)."""
    for r in grecs:
        v = r["values"]
        if r["source"] == "NCBI":
            if (v.get("status") or "").lower().startswith("no 16s"):
                return True
            try:
                if v.get("16S_length") not in (None, "") and float(v["16S_length"]) < min_len:
                    return True
            except ValueError:
                pass
        if r["source"] == "SeqCode":
            try:
                if v.get("most_complete_16s") not in (None, "") and float(v["most_complete_16s"]) < min_len:
                    return True
            except ValueError:
                pass
    return _no16s(grecs)


def _genome_acc(grecs):
    for src in GENOME_PRIORITY:
        for r in grecs:
            if r["source"] == src:
                a = r["values"].get("accession") or r["values"].get("genome_accession") or r["name"]
                if ACC_RE.fullmatch(a or ""):
                    return a
    return None


def ani_targets(datadir, files, min_len=400, api_key=None, progress=log):
    """[(accession, name, 16S note)] of the genomes in these files without a 16S rRNA gene >= min_len."""
    records = []
    for f in files:
        if f.get("kind") == "ani":
            continue
        try:
            records += load_file(datadir, f, api_key, progress)
        except Exception as e:
            progress("WARNING: %s not read: %s" % (f.get("label") or f["path"], e))
    taxa, genomes = integrate(records)
    out = []
    for g in genomes:
        if short_16s(g["records"], min_len):
            acc = _genome_acc(g["records"])
            if acc:
                e = taxa.get(g["taxon"]) or {"records": []}
                name = next((r["name"] for r in e["records"]), "")
                note = "none" if _no16s(g["records"]) else "< %d bp" % min_len
                out.append((acc, name, note))
    return out


def ani_file(an):
    return an.path_keep("ani", "tsv")


def read_ani(path):
    if not path or not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for r in rows:              # files written before coverage was a column
        if not r.get("coverage (%)"):
            try:
                r["coverage (%)"] = "%.1f" % (100.0 * int(r["fragments"]) / int(r["fragments (smaller genome)"]))
            except (KeyError, ValueError, ZeroDivisionError, TypeError):
                r["coverage (%)"] = ""
    return rows


def run_ani(datadir, groups, files, min_len=400, threads=1, blast_bin=None, api_key=None, progress=log):
    """Two-way ANI between each input genome of the groups and the genomes of their (ticked) files that have no
    16S rRNA gene >= min_len. Results are kept per analysis (<prefix>_NN_ani.tsv; pairs done before are reused)."""
    import gzip
    import shutil
    from . import ani as anim, ncbi
    from concurrent.futures import ThreadPoolExecutor, as_completed
    work = tempfile.mkdtemp(prefix="tgh_ani_")
    cache = {}
    threads = max(1, int(threads or 1))
    total = 0
    try:
        for g in groups:
            an = nearest.Analysis.load(g["analysis"])
            units = {u["id"]: u for u in an.state["units"]}
            members = [(m, input_genome(an, units.get(m, {}))) for m in g["members"]]
            missing = [m for m, p in members if not p]
            if missing:
                progress("%s: no genome for %s (skipped)" % (g["label"], ", ".join(missing)))
            members = [(m, p) for m, p in members if p]
            if not members:
                continue
            mine = [f for f in files if g["label"] in f.get("inputs", [g["label"]]) and f.get("kind") != "ani"]
            targets = ani_targets(datadir, mine, min_len, api_key, progress)
            progress("%s: %d genomes without a 16S rRNA gene >= %d bp" % (g["label"], len(targets), min_len))
            if not targets:
                continue
            path = ani_file(an)
            old = read_ani(path)
            done = {(r["input"], r["input genome"], r["accession"]) for r in old}
            reg = read_registry(datadir)
            need = [a for a, _, _ in targets if not local_file(datadir, a, "genome", reg)]
            if need:
                progress("Downloading %d genomes for ANI ..." % len(need))
                tmp = os.path.join(work, "dl")
                ncbi.download_genomes(need, tmp, api_key, None, progress)
                kept = os.path.join(nearest.genome_dir(datadir), "fasta")
                os.makedirs(kept, exist_ok=True)
                entries = []
                for a in need:
                    src = os.path.join(tmp, a + ".fna")
                    if os.path.exists(src):
                        dst = os.path.join(kept, a + ".fna.gz")
                        with open(src, "rb") as fi, gzip.open(dst, "wb") as fo:
                            shutil.copyfileobj(fi, fo)
                        entries.append((a, "genome", dst, "downloaded for ANI"))
                register_files(datadir, entries)
                reg = read_registry(datadir)
            rows = list(old)
            jobs = []
            for m, p in members:
                for acc, name, note in targets:
                    if (m, p, acc) in done:
                        continue
                    tp = local_file(datadir, acc, "genome", reg)
                    if not tp:
                        progress("  %s: genome not available" % acc)
                        continue
                    jobs.append((m, p, acc, name, note, tp))
            if not jobs:
                progress("  all pairs calculated before")
            # fragments + BLAST databases once per genome, then the pairs in parallel (one blastn thread each:
            # several pairs at a time use the processors better than multi-threaded blastn)
            paths = list(dict.fromkeys([j[1] for j in jobs] + [j[5] for j in jobs]))
            with ThreadPoolExecutor(max_workers=threads) as pool:
                for path_, gobj in zip(paths, pool.map(lambda x: anim.Genome(x, work, blast_bin), paths)):
                    cache[path_] = gobj
                futs = {pool.submit(anim.ani, cache[j[1]], cache[j[5]], 1, blast_bin): j for j in jobs}
                for k, fut in enumerate(as_completed(futs), 1):
                    m, p, acc, name, note, tp = futs[fut]
                    try:
                        r = fut.result()
                    except Exception as e:
                        progress("  %s vs %s failed: %s" % (m, acc, e))
                        continue
                    rows.append({"input": m, "input genome": p, "accession": acc, "name": name,
                                 "target 16S": note, "ANI (%)": "" if r["ani"] is None else "%.2f" % r["ani"],
                                 "SD (%)": "" if r["sd"] is None else "%.2f" % r["sd"],
                                 "coverage (%)": "" if r["coverage"] is None else "%.1f" % r["coverage"],
                                 "fragments": r["fragments"], "fragments (smaller genome)": r["min_fragments"],
                                 "one-way ANI 1 (%)": r["one_way_1"] or "",
                                 "one-way ANI 2 (%)": r["one_way_2"] or "",
                                 "date": datetime.date.today().isoformat()})
                    total += 1
                    progress("[%3d%%] %s vs %s: %s" % (100 * k // len(jobs), m, acc,
                                                       "ANI %.2f %%, coverage %.1f %%" % (r["ani"], r["coverage"])
                                                       if r["ani"] is not None else
                                                       "too few matching fragments (%d)" % r["fragments"]))
                    with open(path, "w", encoding="utf-8") as f:   # written after each pair (Stop keeps results)
                        f.write("\t".join(ANI_COLS) + "\n")
                        for x in rows:
                            f.write("\t".join(str(x.get(c, "")) for c in ANI_COLS) + "\n")
            an.state["ani_file"] = os.path.basename(path)
            an.save()
            progress("ANI results: %s" % path)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return total
