"""Shared helpers of TG-hunter: ranks, text cleaning, HTTP with rate limit and cache, TSV/xlsx output."""
import html
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

VERSION = "1.0"
BUILD = "2026-12-21 13:20"
USER_AGENT = "TG-hunter/%s (type-strain genome collector; +https://github.com/zdf1987)" % VERSION

# LPSN categories from top to bottom. RANKS are the ones TG-hunter shows and offers; the others
# (subclass, suborder, subfamily, tribe, subgenus: hardly used today) are passed through, i.e. their child
# taxa are attached to the next higher taxon; variety is not collected.
ALL_RANKS = ["domain", "kingdom", "phylum", "class", "subclass", "order", "suborder",
             "family", "subfamily", "tribe", "genus", "subgenus", "species", "subspecies", "variety", "genome"]
RANKS = ["domain", "kingdom", "phylum", "class", "order", "family", "genus", "species", "subspecies"]
SEQCODE_RANKS = ["phylum", "class", "order", "family", "genus", "species"]
GTDB_RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species", "genome"]
SORT_RANKS = [r for r in ALL_RANKS if r in RANKS or r == "genome"]
PASS_THROUGH = {"subclass", "suborder", "subfamily", "tribe", "subgenus"}
RANK_INDEX = {r: i for i, r in enumerate(ALL_RANKS)}


def rank_index(rank):
    return RANK_INDEX.get((rank or "").lower(), len(ALL_RANKS))


def above(rank_a, rank_b):
    """True if rank_a is a higher category than rank_b."""
    return rank_index(rank_a) < rank_index(rank_b)


def guess_rank(text):
    """Rank of a name from its form (ICNP endings), or None if it can't be told (one word without a
    typical ending: a genus or a class). LPSN URLs give the rank in the path."""
    t = (text or "").strip()
    m = re.search(r"lpsn\.dsmz\.de/([a-z]+)/", t) or re.match(r"/?([a-z]+)/[^/]+$", t)
    if m:
        return m.group(1) if m.group(1) in RANK_INDEX else None
    n = strip_quotes(t)
    n = re.sub(r"^(Candidatus|Ca\.)\s+", "", n)
    n = re.sub(r"\s+corrig\.?$", "", n)
    words = n.split()
    if not words:
        return None
    if " subsp. " in n or len(words) == 3:
        return "subspecies"
    if len(words) == 2:
        return "species"
    if len(words) > 3:
        return None
    w = words[0]
    if w in ("Bacteria", "Archaea"):
        return "domain"
    for suffix, rank in (("aceae", "family"), ("ales", "order"), ("ota", "phylum"), ("ati", "kingdom"),
                         ("ineae", "suborder"), ("idae", "subclass")):
        if w.endswith(suffix):
            return rank
    return None


# child processes (BLAST ...) get no console window of their own on Windows
NO_WINDOW = {"creationflags": 0x08000000} if os.name == "nt" else {}


def interactive():
    """True only when a person can answer a question on the terminal. Started from the GUI (TGH_NONINTERACTIVE)
    or with stdin redirected it is False; on Windows the NUL device counts as a terminal for isatty()."""
    if os.environ.get("TGH_NONINTERACTIVE"):
        return False
    try:
        if sys.stdin is None or not sys.stdin.isatty():
            return False
        if os.name == "nt":
            import msvcrt
            import ctypes
            mode = ctypes.c_uint32()
            return bool(ctypes.windll.kernel32.GetConsoleMode(msvcrt.get_osfhandle(sys.stdin.fileno()),
                                                              ctypes.byref(mode)))
        return True
    except (OSError, ValueError, AttributeError):
        return False


def ask(prompt):
    """Answer typed on the terminal ('' when nobody can answer)."""
    if not interactive():
        return ""
    try:
        return input(prompt)
    except (EOFError, OSError, KeyboardInterrupt):
        return ""


def log(msg, end="\n"):
    sys.stderr.write(msg + end)
    sys.stderr.flush()


# ---------------------------------------------------------------- text
_TAG = re.compile(r"<[^>]+>")
_WS = re.compile(r"\s+")


def clean(fragment):
    """HTML fragment -> plain text."""
    if fragment is None:
        return ""
    t = _TAG.sub("", fragment)
    t = html.unescape(t)
    return _WS.sub(" ", t).strip()


def strip_quotes(name):
    return name.replace('"', "").replace("“", "").replace("”", "").strip()


def bare_name(name):
    """Name for comparison: no quotes, no 'Candidatus', no 'corrig.', lower case."""
    n = strip_quotes(name)
    n = re.sub(r"^Candidatus\s+", "", n)
    n = re.sub(r"\s+corrig\.?$", "", n)
    n = n.replace(" subsp. ", " ").replace(" var. ", " ")
    return _WS.sub(" ", n).strip().lower()


def split_authority(authority):
    """'(Bouvet et al. 1989) Kawamura et al. 1995' -> ('(Bouvet et al. 1989) Kawamura et al.', '1995').
    Emendations ('... 1999 emend. Tohno et al. 2014') are left out: authors and year are those of the name.
    For Approved Lists names the year of the name itself is returned, the list is kept in the authors."""
    a = (authority or "").strip()
    if not a:
        return "", ""
    a = re.sub(r"\s+emend\..*?(?=\(Approved Lists|$)", "", a).strip()
    a = re.sub(r"\s{2,}", " ", a)
    core = re.sub(r"\(Approved Lists \d{4}\)", "", a).strip()
    years = re.findall(r"(\d{4})", core)
    year = years[-1] if years else ""
    if year and core.rstrip().endswith(year):
        authors = core.rstrip()[: -len(year)].strip().rstrip(",")
        if "Approved Lists" in a:
            authors += " (Approved Lists " + re.search(r"Approved Lists (\d{4})", a).group(1) + ")"
        return authors, year
    return a, year


def citation_title(citation, journal=None):
    """Title of an article from an LPSN citation 'Authors. Title. Journal Year; vol:pages.'"""
    c = (citation or "").strip()
    if not c:
        return ""
    m = re.match(r"(.*?(?:\b[A-Z][A-Za-z]{0,3}|Anonymous|al|Jr|[A-Z]))\.\s+(.*)$", c)
    rest = m.group(2) if m else c
    if " In: " in rest:                       # book chapter
        return rest.split(" In: ", 1)[0].strip()
    if journal and journal in rest:
        t = rest[: rest.rfind(journal)].strip()
        return t
    ym = re.search(r"\s(\d{4})\s*[;:.,]", rest) or re.search(r"\s(\d{4})\s*$", rest)
    head = rest[: ym.start()] if ym else rest
    toks = head.split(" ")
    i = len(toks)
    while i > 0 and not toks[i - 1].endswith("."):
        i -= 1
    return " ".join(toks[:i]).strip() if i > 0 else head.strip()


# ---------------------------------------------------------------- HTTP
class Fetcher:
    """GET with polite rate limit, retries and an on-disk cache."""

    def __init__(self, cache_dir=None, delay=1.0, retries=3, timeout=60, refresh=False, offline=False):
        self.cache_dir = cache_dir
        self.delay = delay
        self.retries = retries
        self.timeout = timeout
        self.refresh = refresh
        self.offline = offline
        self._last = 0.0
        self.requests = 0
        self.cache_hits = 0

    def cache_path(self, key):
        if not self.cache_dir:
            return None
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", key.strip("/")) or "index"
        sub = safe.split("_", 1)[0] if "_" in safe else "misc"
        return os.path.join(self.cache_dir, sub, safe + ".html")

    def get(self, url, key=None, headers=None, use_cache=True):
        path = self.cache_path(key) if (key and use_cache) else None
        if path and os.path.exists(path) and not self.refresh:
            self.cache_hits += 1
            with open(path, encoding="utf-8") as f:
                return f.read()
        if self.offline:
            raise IOError("not in local cache (offline mode): " + url)
        wait = self.delay - (time.time() - self._last)
        if wait > 0:
            time.sleep(wait)
        hdr = {"User-Agent": USER_AGENT}
        if headers:
            hdr.update(headers)
        err = None
        for attempt in range(self.retries):
            try:
                req = urllib.request.Request(url, headers=hdr)
                with urllib.request.urlopen(req, timeout=self.timeout) as r:
                    data = r.read().decode("utf-8", "replace")
                self._last = time.time()
                self.requests += 1
                if path:
                    os.makedirs(os.path.dirname(path), exist_ok=True)
                    tmp = path + ".part"
                    with open(tmp, "w", encoding="utf-8") as f:
                        f.write(data)
                    os.replace(tmp, path)
                return data
            except urllib.error.HTTPError as e:
                self._last = time.time()
                err = e
                if e.code == 404:
                    break
                if e.code in (429, 503):
                    time.sleep(10 * (attempt + 1))
                else:
                    time.sleep(2 * (attempt + 1))
            except Exception as e:  # network errors
                self._last = time.time()
                err = e
                time.sleep(2 * (attempt + 1))
        raise IOError("download failed: %s (%s)" % (url, err))


# ---------------------------------------------------------------- output
def write_tsv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x).replace("\t", " ").replace("\n", " ") for x in r) + "\n")


def write_xlsx(path, header, rows, sheet="LPSN", row_style=None):
    """Write an .xlsx file (needs openpyxl). row_style: per row (fill colour 'RRGGBB' or None, bold)."""
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill
    wb = Workbook()
    ws = wb.active
    ws.title = sheet[:31]
    ws.append(header)
    for c in ws[1]:
        c.font = Font(bold=True)
    for r in rows:
        ws.append([str(x) if x is not None else "" for x in r])
    if row_style:
        for i, (color, bold) in enumerate(row_style, 2):
            if not color and not bold:
                continue
            fill = PatternFill("solid", fgColor=color) if color else None
            for c in ws[i]:
                if fill:
                    c.fill = fill
                if bold:
                    c.font = Font(bold=True)
    ws.freeze_panes = "B2"
    for i, h in enumerate(header, 1):
        width = max([len(str(h))] + [len(str(r[i - 1])) for r in rows[:500]]) + 2
        ws.column_dimensions[ws.cell(1, i).column_letter].width = min(max(width, 8), 60)
    wb.save(path)


def read_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def write_json(path, obj):
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=1)
    os.replace(tmp, path)


# ---------------------------------------------------------------- saved LPSN password
KEY_SERVICE = "TG-hunter LPSN"


def saved_password(user):
    """Password saved by the GUI ('remember the password'): system keyring, else the TG-hunter settings file."""
    if not user:
        return ""
    try:
        import keyring
        pw = keyring.get_password(KEY_SERVICE, user)
        if pw:
            return pw
    except Exception:
        pass
    import base64
    try:
        with open(password_file(), encoding="utf-8") as f:
            d = json.load(f)
        v = d.get(user, "")
        return base64.b64decode(v).decode() if v else ""
    except Exception:
        return ""


def save_password(user, pw):
    """Save (pw) or forget (pw == '') the password. Returns 'keyring' or 'file'."""
    where = "file"
    try:
        import keyring
        if pw:
            keyring.set_password(KEY_SERVICE, user, pw)
        else:
            try:
                keyring.delete_password(KEY_SERVICE, user)
            except Exception:
                pass
        where = "keyring"
    except Exception:
        pass
    import base64
    path = password_file()
    try:
        with open(path, encoding="utf-8") as f:
            d = json.load(f)
    except Exception:
        d = {}
    d.pop(user, None)
    if pw and where == "file":
        d[user] = base64.b64encode(pw.encode()).decode()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(d, f)
    try:
        os.chmod(path, 0o600)
    except OSError:
        pass
    return where


def password_file():
    if sys.platform.startswith("win"):
        base = os.environ.get("APPDATA", os.path.expanduser("~"))
    elif sys.platform == "darwin":
        base = os.path.expanduser("~/Library/Application Support")
    else:
        base = os.environ.get("XDG_CONFIG_HOME", os.path.expanduser("~/.config"))
    return os.path.join(base, "TG-hunter", "lpsn_account.json")


# ---------------------------------------------------------------- data folder layout
# <data>/databases/<module>/  downloaded data: caches, LPSN CSV file, SeqCode local copy, GTDB index
# <data>/results/<module>/    results of task 1 (one folder per query)
def db_dir(datadir, module):
    return os.path.join(datadir, "databases", module)


def res_dir(datadir, module):
    return os.path.join(datadir, "results", module)


DB_ITEMS = {"LPSN": ["cache", "download"],
            "SeqCode": ["cache", "local_copy.json", "local_copy_failures.txt"],
            "GTDB": ["gtdb.sqlite", "local_release.json"]}


def migrate_layout(datadir, progress=log):
    """Move data of TG-hunter versions before the databases/results split into the new folders."""
    import shutil
    for module, items in DB_ITEMS.items():
        old = os.path.join(datadir, module)
        if not os.path.isdir(old):
            continue
        for name in sorted(os.listdir(old)):
            src = os.path.join(old, name)
            if name in items or (module == "GTDB" and name.startswith("release_")):
                dst = os.path.join(db_dir(datadir, module), name)
            elif os.path.isdir(src) and os.path.exists(os.path.join(src, "lpsn_records.json")):
                dst = os.path.join(res_dir(datadir, module), name)
            else:
                continue
            if os.path.exists(dst):
                continue
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.move(src, dst)
            progress("moved %s -> %s" % (src, dst))
        try:
            os.rmdir(old)
        except OSError:
            pass
