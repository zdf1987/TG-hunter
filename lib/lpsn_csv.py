"""LPSN download file (lpsn_gss_YYYY-MM-DD.csv: genera, species and subspecies, validly published or not)."""
import csv
import re

from .common import split_authority, citation_title

NO_ORIGINAL = "in Validation list, Original publication unavailable"


def _path(address):
    m = re.search(r"lpsn\.dsmz\.de(/[a-z]+/[^/?#\s]+)", address or "")
    return m.group(1).lower() if m else ""


def parse_status(status):
    """'VL; sp. nov.; validly published under the ICNP; synonym, not recommended ...' -> parts."""
    parts = [p.strip() for p in (status or "").split(";")]
    route = parts[0] if parts else ""
    proposed = parts[1] if len(parts) > 1 else ""
    nom = parts[2] if len(parts) > 2 else ""
    tax = "; ".join(parts[3:]) if len(parts) > 3 else ""
    if ", " in tax:
        main, extra = tax.split(", ", 1)
        if extra == "recommended for medical use":      # wording of the web pages and the API
            extra = "explicitly recommended for medical use"
        tax = "%s (and %s)" % (main, extra)
    return route, proposed, nom, tax


class LpsnCsv:
    def __init__(self, path):
        self.by_rn, self.by_path, self.kids = {}, {}, {}
        with open(path, encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                rn = (row.get("record_no") or "").strip()
                if not rn:
                    continue
                self.by_rn[rn] = row
                p = _path(row.get("address", ""))
                if p:
                    self.by_path[p] = row
                    # species under their genus, subspecies under their species (the file has no higher ranks)
                    if row.get("subsp_epithet"):
                        parent = "%s %s" % (row["genus_name"], row["sp_epithet"])
                    elif row.get("sp_epithet"):
                        parent = row["genus_name"]
                    else:
                        continue
                    self.kids.setdefault(parent.strip().lower(), []).append((self.name(row), p, self.rank(row)))

    def children_of(self, name):
        """(name, LPSN path, rank) of the species of a genus or the subspecies of a species."""
        return list(self.kids.get(re.sub(r"^Candidatus\s+", "", (name or "").replace('"', "")).strip().lower(), []))

    def __len__(self):
        return len(self.by_rn)

    @staticmethod
    def name(row):
        n = row["genus_name"]
        if row.get("sp_epithet"):
            n += " " + row["sp_epithet"]
        if row.get("subsp_epithet"):
            n += " subsp. " + row["subsp_epithet"]
        return n

    @staticmethod
    def rank(row):
        return "subspecies" if row.get("subsp_epithet") else "species" if row.get("sp_epithet") else "genus"

    def record(self, path):
        """Record for an LPSN path, or None if the name is not in the file."""
        row = self.by_path.get(path)
        if row is None:
            return None
        rn = row["record_no"].strip()
        route, proposed, nom, tax = parse_status(row.get("status", ""))
        rec = {"key": path, "url": "https://lpsn.dsmz.de" + path, "source": "csv", "record_no": rn,
               "doi_link": "https://doi.org/10.83108/rn." + rn, "rank": self.rank(row), "name": self.name(row),
               "authority": row.get("authors", ""), "proposed_as": proposed,
               "nomenclatural_status": nom, "taxonomic_status": tax,
               "risk_group": row.get("risk_grp", ""), "children": [], "synonyms": [], "lineage": {}}
        rec["authors"], rec["year"] = split_authority(rec["authority"])
        ref = row.get("reference", "")
        if route == "VL":
            rec["pub_kind"] = "Effective publication"
            rec["publication"] = NO_ORIGINAL
            rec["pub_title"] = NO_ORIGINAL
            rec["ijsem_list"] = ref
            rec["ijsem_list_kind"] = "Validation List"
        else:
            rec["pub_kind"] = "Valid publication"
            rec["publication"] = ref
            rec["pub_title"] = citation_title(ref)
            if route == "AL":
                rec["ijsem_list_kind"] = "Approved Lists"
        nt = (row.get("nomenclatural_type") or "").strip()
        if rec["rank"] == "genus":
            t = self.by_rn.get(nt)
            if t:
                rec["type_name"] = self.name(t)
                rec["type_key"] = _path(t.get("address", ""))
        elif nt:
            rec["type_strains"] = [x.strip() for x in nt.split(";") if x.strip()]
        lnk = (row.get("record_lnk") or "").strip()
        if lnk and lnk != rn:
            t = self.by_rn.get(lnk)
            if t:
                rec["correct_name"] = self.name(t)
                rec["correct_name_key"] = _path(t.get("address", ""))
        return rec
