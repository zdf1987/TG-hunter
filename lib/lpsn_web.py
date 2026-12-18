"""LPSN web pages -> records (no account needed)."""
import re
import urllib.parse

from .common import clean, strip_quotes, bare_name, split_authority, citation_title, RANKS  # noqa: F401

BASE = "https://lpsn.dsmz.de"
_PATH = re.compile(r"^/(%s)/[^/?#]+$" % "|".join(RANKS))


def normalize_path(text):
    """LPSN URL or path -> '/genus/abiotrophia', else None."""
    t = (text or "").strip()
    if not t:
        return None
    if t.startswith("http"):
        u = urllib.parse.urlparse(t)
        if "lpsn.dsmz.de" not in u.netloc:
            return None
        t = u.path
    t = "/" + t.strip("/")
    t = t.lower()
    return t if (_PATH.match(t) or re.match(r"^/taxon/\d+$", t)) else None


def rank_of_path(path):
    return path.strip("/").split("/")[0]


def _field(page, label):
    """HTML of the field '<b>label:</b> ...' up to the end of its paragraph."""
    m = re.search(r"<b>\s*%s\s*:\s*</b>(.*?)</p>" % re.escape(label), page, re.S)
    return m.group(1) if m else None


def _links(fragment):
    return re.findall(r'href="([^"]+)"', fragment or "")


def _first_lpsn_link(fragment):
    for h in _links(fragment):
        p = normalize_path(h) if h.startswith("/") or "lpsn.dsmz.de" in h else None
        if p:
            return p
    return ""


def _pub(fragment):
    if fragment is None:
        return None
    links = _links(fragment)
    doi = next((h for h in links if "doi.org/" in h), "")
    pmid = next((h.rsplit("/", 1)[-1] for h in links if "pubmed" in h), "")
    journal = re.findall(r"<i>([^<]+)</i>\s*\d{4}\s*;", fragment)
    fragment = re.sub(r"(?s)<abbr[^>]*>.*?</abbr>", "", fragment)   # country flags
    text = clean(re.split(r'<a href="https://doi.org|<a href="https://www.ncbi', fragment)[0])
    return {"text": text, "doi": doi, "pmid": pmid,
            "title": citation_title(text, journal[-1] if journal else None)}


def _table(page, label):
    """Rows of the table following '<b>label:</b>' as lists of (cell_html)."""
    i = page.find("<b>%s:</b>" % label)
    if i < 0:
        return []
    j = page.find("</table>", i)
    if j < 0:
        return []
    block = page[i:j]
    rows = []
    for tr in re.findall(r"<tr>(.*?)</tr>", block, re.S):
        cells = re.findall(r"<td>(.*?)</td>", tr, re.S)
        if cells:
            rows.append(cells)
    return rows


def parse_taxon_page(page, path):
    """Parse a taxon page. Returns a record dict (see lpsn_core.FIELDS)."""
    page = re.sub(r"(?s)<!--.*?-->", "", page)
    page = re.sub(r"(?s)<(script|style)[^>]*>.*?</\1>", "", page)
    rec = {"key": path, "url": BASE + path, "source": "web"}
    h1 = re.search(r'<h1 class="title color-(\w+)">(.*?)</h1>', page, re.S)
    if not h1:
        raise ValueError("not an LPSN taxon page: " + path)
    rec["rank"] = h1.group(1)
    title = clean(h1.group(2))
    title = re.sub(r"^\w+\s+", "", title, count=1)          # drop 'Genus '
    rec["name"] = strip_quotes(title)
    rec["quoted"] = title.startswith('"')
    name_field = clean(_field(page, "Name"))
    nf = strip_quotes(name_field)
    # authority = 'Name' field without the name itself (and 'corrig.')
    auth = nf
    if nf.lower().startswith(rec["name"].lower()):
        auth = nf[len(rec["name"]):].strip()
    auth = re.sub(r"^corrig\.\s*", "", auth)
    rec["corrig"] = " corrig." in name_field
    rec["authority"] = auth
    rec["authors"], rec["year"] = split_authority(auth)
    cat = clean(_field(page, "Category, proposed as"))
    rec["proposed_as"] = cat.split(",", 1)[1].strip() if "," in cat else ""
    for lab in ("Valid publication", "Effective publication", "Original publication"):
        f = _field(page, lab)
        if f is not None:
            p = _pub(f)
            rec["pub_kind"] = lab
            rec["publication"] = p["text"]
            rec["pub_title"] = p["title"]
            rec["pub_doi"] = p["doi"]
            rec["pub_pmid"] = p["pmid"]
            break
    f = _field(page, "IJSEM list")
    if f is not None:
        p = _pub(f)
        rec["ijsem_list"] = p["text"]
        rec["ijsem_list_doi"] = p["doi"]
        t = p["text"]
        rec["ijsem_list_kind"] = ("Validation List" if "Validation list" in t else
                                  "Notification List" if "Notification list" in t else
                                  "Approved Lists" if "Approved lists" in t or "Approved Lists" in t else "IJSEM list")
    rec["nomenclatural_status"] = clean(_field(page, "Nomenclatural status"))
    rec["taxonomic_status"] = clean(_field(page, "Taxonomic status"))
    for lab in ("Correct name", "Preferred name"):
        f = _field(page, lab)
        if f is not None:
            rec["correct_name"] = strip_quotes(_name_only(f))
            rec["correct_name_key"] = _first_lpsn_link(f)
            break
    f = _field(page, "Basonym")
    if f is not None:
        rec["basonym"] = strip_quotes(_name_only(f))
    rec["risk_group"] = clean(_field(page, "Risk group"))
    # nomenclatural type
    for lab in ("Type strain", "Nomenclatural type"):
        f = _field(page, lab)
        if f is not None:
            s = clean(f)
            rec["type_strains"] = [x.strip() for x in s.split(";") if x.strip()]
            break
    for lab in ("Type species", "Type genus", "Type subspecies"):
        f = _field(page, lab)
        if f is not None:
            rec["type_name"] = strip_quotes(_name_only(f))
            rec["type_key"] = _first_lpsn_link(f)
            break
    f = _field(page, "Parent taxon")
    if f is not None:
        rec["parent"] = strip_quotes(_name_only(f))
        rec["parent_key"] = _first_lpsn_link(f)
    f = _field(page, "16S rRNA gene")         # accession of the type strain's 16S rRNA gene
    if f is not None:
        m = re.search(r"<span>\s*([A-Za-z]{1,2}_?\d+(?:\.\d+)?)\s*</span>", f) or \
            re.search(r"\b([A-Z]{1,2}_?\d{5,8}(?:\.\d+)?)\b", clean(f))
        if m:
            rec["ssu_accession"] = m.group(1)
    rn = clean(_field(page, "Record number"))
    rec["record_no"] = rn
    rec["doi_link"] = "https://doi.org/10.83108/rn." + rn if rn else ""
    # classification breadcrumb
    lineage, lineage_keys = {}, {}
    m = re.search(r'<div class="classification">(.*?)</div>', page, re.S)
    if m:
        for href, txt in re.findall(r'<a href="([^"]+)"[^>]*>(.*?)</a>', m.group(1), re.S):
            p = normalize_path(href)
            if p:
                lineage[rank_of_path(p)] = strip_quotes(clean(txt))
                lineage_keys[rank_of_path(p)] = p
    rec["lineage"] = lineage
    rec["lineage_keys"] = lineage_keys
    # children
    kids = []
    for cells in _table(page, "Child taxa"):
        key = _first_lpsn_link(cells[0])
        if not key:
            continue
        kids.append({"key": key, "name": strip_quotes(_name_only(cells[0])),
                     "nomenclatural_status": clean(cells[1]) if len(cells) > 1 else "",
                     "taxonomic_status": clean(cells[2]) if len(cells) > 2 else ""})
    rec["children"] = kids
    syn = []
    for cells in _table(page, "Synonyms"):
        syn.append({"name": strip_quotes(_name_only(cells[0])), "key": _first_lpsn_link(cells[0]),
                    "kind": clean(cells[1]) if len(cells) > 1 else ""})
    rec["synonyms"] = syn
    return rec


def _name_only(fragment):
    """'<a ...><I>Abiotrophia</I> <I>defectiva</I> (Bouvet <I>et al.</I> 1989) Kawamura ...</a>' -> name.
    The name is the run of italic words at the start (plus 'subsp.'/'var.'/'Candidatus')."""
    m = re.search(r"<a [^>]*>(.*?)</a>", fragment or "", re.S)
    inner = m.group(1) if m else (fragment or "")
    inner = re.sub(r"</?(b|strong)>", "", inner, flags=re.I)
    words = []
    pos = 0
    for tok in re.finditer(r'"?\s*<I>([^<]+)</I>"?|\s*(subsp\.|var\.)\s*|\s*"\s*', inner, re.I):
        if tok.start() != pos:
            break
        if tok.group(1):
            words.append(tok.group(1).strip())
        elif tok.group(2):
            words.append(tok.group(2).strip())
        pos = tok.end()
    if words:
        return " ".join(words)
    return clean(inner)


def parse_search_page(page):
    """Search results -> list of (rank, path, name, status)."""
    res = []
    for href, txt, status in re.findall(
            r'<li><a href="(/[a-z]+/[^"]+)"[^>]*>(.*?)</a>\s*(?:<abbr title="([^"]*)")?', page, re.S):
        p = normalize_path(href)
        if p:
            res.append((rank_of_path(p), p, strip_quotes(clean(txt)), status or ""))
    return res


def search_url(name):
    return BASE + "/search?word=" + urllib.parse.quote(name)


def find_name(results, name):
    """Exact matches of a name among search results."""
    b = bare_name(name)
    return [r for r in results if bare_name(r[2]) == b]
