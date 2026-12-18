"""LPSN API (https://api.lpsn.dsmz.de, free account) -> records.
Only the Python standard library is used (no 'lpsn' or 'keycloak' package needed)."""
import json
import time
import urllib.error
import urllib.parse
import urllib.request

from .common import split_authority, citation_title, USER_AGENT

API = "https://api.lpsn.dsmz.de/"
TOKEN_URL = "https://sso.dsmz.de/auth/realms/dsmz/protocol/openid-connect/token"
CLIENT_ID = "api.lpsn.public"


class LpsnApi:
    def __init__(self, user, password, delay=0.2, timeout=120):
        self.user, self.password = user, password
        self.delay, self.timeout = delay, timeout
        self.access = self.refresh = None
        self.requests = 0
        self._login()

    def _token(self, data):
        body = urllib.parse.urlencode(data).encode()
        req = urllib.request.Request(TOKEN_URL, data=body, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=self.timeout) as r:
                tok = json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code in (400, 401):
                raise RuntimeError("LPSN API login failed: wrong e-mail/password, or no API account "
                                   "(register at https://api.lpsn.dsmz.de).")
            raise
        self.access, self.refresh = tok["access_token"], tok.get("refresh_token")

    def _login(self):
        self._token({"grant_type": "password", "client_id": CLIENT_ID,
                     "username": self.user, "password": self.password})

    def call(self, path):
        url = path if path.startswith("http") else API + path
        for attempt in range(4):
            time.sleep(self.delay)
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": USER_AGENT,
                                                       "Authorization": "Bearer " + self.access})
            try:
                with urllib.request.urlopen(req, timeout=self.timeout) as r:
                    self.requests += 1
                    return json.loads(r.read().decode())
            except urllib.error.HTTPError as e:
                if e.code == 401:                       # token expired (15 min)
                    try:
                        self._token({"grant_type": "refresh_token", "client_id": CLIENT_ID,
                                     "refresh_token": self.refresh})
                    except Exception:
                        self._login()
                    continue
                if e.code in (429, 500, 502, 503, 504):
                    time.sleep(5 * (attempt + 1))
                    continue
                raise
            except urllib.error.URLError:
                time.sleep(5 * (attempt + 1))
        raise IOError("LPSN API request failed: " + url)

    def _collect(self, first):
        ids = list(first.get("results", []))
        nxt = first.get("next")
        while nxt:
            r = self.call(nxt)
            ids += r.get("results", [])
            nxt = r.get("next")
        return ids

    def advanced_search(self, **params):
        q = urllib.parse.urlencode({k.replace("_", "-"): v for k, v in params.items()})
        r = self.call("advanced_search?" + q)
        return self._collect(r) if r.get("count") else []

    def flexible_search(self, search):
        r = self.call("flexible_search?search=" + urllib.parse.quote(json.dumps(search)))
        return self._collect(r) if r.get("count") else []

    def fetch(self, ids):
        """Full entries for record numbers (100 per request)."""
        out = {}
        ids = [str(i) for i in ids]
        for i in range(0, len(ids), 100):
            r = self.call("fetch/" + ";".join(ids[i:i + 100]))
            res = r.get("results", [])
            if isinstance(res, dict):
                res = list(res.values())
            for e in res:
                if isinstance(e, dict) and "id" in e:
                    out[str(e["id"])] = e
        return out


def api_key(rid):
    return "rn:%s" % rid


PUB_KIND = {"effective and valid": "Valid publication", "effective": "Effective publication",
            "valid": "Valid publication"}


def api_record(e):
    """API entry -> record (names of linked taxa are filled in later)."""
    rid = str(e["id"])
    rec = {"key": api_key(rid), "record_no": rid, "source": "api",
           "rank": e.get("category", ""), "name": e.get("full_name", ""),
           "authority": e.get("authority", "") or "",
           "proposed_as": e.get("proposed_as", "") or "",
           "nomenclatural_status": e.get("nomenclatural_status", "") or "",
           "taxonomic_status": e.get("lpsn_taxonomic_status", "") or "",
           "doi_link": e.get("lpsn_address", "") or "https://doi.org/10.83108/rn." + rid,
           "risk_group": str(e.get("risk_group") or e.get("riskgroup") or ""),
           "corrig": bool(e.get("is_spelling_corrected")), "lineage": {}, "children": [], "synonyms": []}
    rec["url"] = rec["doi_link"]
    rec["authors"], rec["year"] = split_authority(rec["authority"])
    for mol in e.get("molecules") or []:      # accession of the type strain's 16S rRNA gene
        if "16S" in (mol.get("kind") or "") and mol.get("identifier"):
            rec["ssu_accession"] = mol["identifier"]
            break
    if e.get("publication_text"):
        rec["pub_kind"] = PUB_KIND.get(e.get("publication_kind", ""), "Original publication")
        rec["publication"] = e["publication_text"]
        rec["pub_title"] = citation_title(e["publication_text"])
        rec["pub_doi"] = "https://doi.org/" + e["publication_doi"] if e.get("publication_doi") else ""
        rec["pub_pmid"] = str(e.get("publication_pmid") or "")
    if e.get("ijsem_list_text"):
        rec["ijsem_list"] = e["ijsem_list_text"]
        rec["ijsem_list_kind"] = e.get("ijsem_list_kind", "")
        rec["ijsem_list_doi"] = "https://doi.org/" + e["ijsem_list_doi"] if e.get("ijsem_list_doi") else ""
    if e.get("type_strain_names"):
        rec["type_strains"] = list(e["type_strain_names"])
    if e.get("nomenclatural_type_id"):
        rec["type_key"] = api_key(e["nomenclatural_type_id"])
    if e.get("lpsn_parent_id"):
        rec["parent_key"] = api_key(e["lpsn_parent_id"])
    cid = e.get("lpsn_correct_name_id")
    if cid and str(cid) != rid:
        rec["correct_name_key"] = api_key(cid)
    if e.get("basonym_id"):
        rec["basonym_key"] = api_key(e["basonym_id"])
    return rec
