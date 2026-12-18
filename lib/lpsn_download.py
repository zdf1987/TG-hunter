"""Download the LPSN download file (lpsn_gss_YYYY-MM-DD.csv) with the user's LPSN account.
The download page needs a login (DSMZ single sign-on); the login form is filled in like a browser does."""
import html
import http.cookiejar
import os
import re
import urllib.parse
import urllib.request

from .common import USER_AGENT, log

DOWNLOAD_PAGE = "https://lpsn.dsmz.de/downloads"
CSV_RE = re.compile(r"lpsn_gss_(\d{4}-\d{2}-\d{2})\.csv")


class LoginError(RuntimeError):
    pass


def _opener():
    jar = http.cookiejar.CookieJar()
    op = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(jar))
    op.addheaders = [("User-Agent", USER_AGENT)]
    return op


def _read(op, url, data=None, timeout=120):
    body = urllib.parse.urlencode(data).encode() if data is not None else None
    with op.open(url, body, timeout=timeout) as r:
        return r.geturl(), r.read().decode("utf-8", "replace")


def login(user, password):
    """Opener with a logged-in session and the HTML of the download page."""
    op = _opener()
    url, page = _read(op, DOWNLOAD_PAGE)
    m = re.search(r'<form[^>]*id="kc-form-login"[^>]*action="([^"]+)"', page) or \
        re.search(r'<form[^>]*action="([^"]+login-actions/authenticate[^"]*)"', page)
    if m:
        action = html.unescape(m.group(1))
        fields = {"username": user, "password": password, "credentialId": ""}
        for name, value in re.findall(r'<input[^>]*type="hidden"[^>]*name="([^"]+)"[^>]*value="([^"]*)"', page):
            fields.setdefault(name, html.unescape(value))
        url, page = _read(op, urllib.parse.urljoin(url, action), fields)
        if "kc-form-login" in page or "login-actions/authenticate" in page:
            err = re.search(r'<span[^>]*(?:input-error|kc-feedback-text)[^>]*>(.*?)</span>', page, re.S)
            msg = re.sub(r"<[^>]+>", "", err.group(1)).strip() if err else "login refused"
            raise LoginError("LPSN login failed (%s). Check the e-mail and password of your LPSN account."
                             % html.unescape(msg))
    return op, url, page


def csv_link(page, base):
    """URL of the CSV download file on the download page (e.g. /downloads/taxonomy.csv?t=...)."""
    hrefs = [html.unescape(h) for h in re.findall(r'href="([^"]+)"', page)]
    for h in hrefs:
        if CSV_RE.search(h):
            return urllib.parse.urljoin(base, h)
    for h in hrefs:
        if re.search(r"/downloads/[^/?#]+\.csv(\?|$)", h):
            return urllib.parse.urljoin(base, h)
    return None


def _filename(resp):
    cd = resp.headers.get("Content-Disposition", "") or ""
    m = re.search(r"filename\*?=(?:UTF-8'')?\"?([^\";]+)", cd)
    return urllib.parse.unquote(m.group(1)) if m else ""


def local_files(folder):
    """{date: path} of the downloaded files."""
    out = {}
    if os.path.isdir(folder):
        for f in os.listdir(folder):
            m = CSV_RE.fullmatch(f)
            if m:
                out[m.group(1)] = os.path.join(folder, f)
    return out


def newest_local(folder):
    files = local_files(folder)
    return files[max(files)] if files else ""


def update(user, password, folder, force=False, progress=log):
    """Download the newest LPSN CSV file into folder as lpsn_gss_<date>.csv (skipped if that file
    is already there). Returns its path."""
    import datetime
    op, url, page = login(user, password)
    link = csv_link(page, url)
    if not link:
        links = sorted(set(re.findall(r'href="([^"]*download[^"]*)"', page)))[:30]
        raise RuntimeError("no CSV link found on %s. Links on the page: %s" % (url, ", ".join(links)))
    os.makedirs(folder, exist_ok=True)
    with op.open(link, timeout=600) as r:
        name = _filename(r)
        m = CSV_RE.search(name) or CSV_RE.search(link)
        date = m.group(1) if m else datetime.date.today().isoformat()
        path = os.path.join(folder, "lpsn_gss_%s.csv" % date)
        if os.path.exists(path) and not force:
            progress("The newest LPSN download file (%s) is already there: %s" % (date, path))
            if not os.path.exists(os.path.join(folder, "DESCRIPTION.md")):
                _describe("describe_lpsn_csv", folder, path)
            return path
        progress("Downloading %s (%s) ..." % (link, name or "lpsn_gss_%s.csv" % date))
        tmp = path + ".part"
        with open(tmp, "wb") as f:
            while True:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                f.write(chunk)
    with open(tmp, encoding="utf-8-sig", errors="replace") as f:
        head = f.readline()
    if "genus_name" not in head:
        os.remove(tmp)
        raise RuntimeError("the downloaded file is not the LPSN CSV file (first line: %s)" % head[:120])
    os.replace(tmp, path)
    n = sum(1 for _ in open(path, encoding="utf-8", errors="replace")) - 1
    progress("Saved: %s (%d lines)" % (path, n))
    _describe("describe_lpsn_csv", folder, path)
    return path


def _describe(fn, *args):
    """Write DESCRIPTION.md (never fails the main task)."""
    try:
        from . import describe
        getattr(describe, fn)(*args)
    except Exception as e:  # pragma: no cover
        log("  (description not written: %s)" % e)
