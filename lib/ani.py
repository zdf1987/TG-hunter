"""Two-way ANI (average nucleotide identity) between two genomes.

Python port of ani.rb from the enveomics collection (Luis M. Rodriguez-R, Artistic-2.0), with its defaults:
genome 1 and 2 are cut into 1000 bp fragments (step 200 bp; fragments of only N skipped; sequence ends shorter than
a window dropped); each fragment set is searched against the other (blastn, megablast, -dust no,
-max_target_seqs 1); the first hit of a fragment counts if the alignment is >= 700 bp and >= 70 % identity;
identities are corrected as 100 - (100 - id) / 0.8621; two-way ANI = mean over reciprocal best matches
(at least 50), with its standard deviation. Coverage = reciprocal best matches / fragments of the smaller genome
(the share of the smaller genome used for the ANI).
ani.rb is distributed under the Artistic License 2.0, which is compatible with the GPL-3.0 of TG-hunter.
"""
import gzip
import os
import shutil
import subprocess

from .common import NO_WINDOW
import tempfile

WIN, STEP, MIN_LEN, MIN_ID, MIN_HITS, CORR = 1000, 200, 700, 70.0, 50, 0.8621


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def fragments(fasta, out, win=WIN, step=STEP):
    """Write the fragments of a genome; returns their number."""
    n = 0
    with _open(fasta) as fi, open(out, "w") as fo:
        buf = []
        size = 0

        def flush_windows(seq):
            nonlocal n
            pos = 0
            while len(seq) - pos > win:
                frag = seq[pos:pos + win]
                if frag.strip("Nn"):
                    n += 1
                    fo.write(">%d\n%s\n" % (n, frag))
                pos += step
            return seq[pos:]
        rest = ""
        for line in fi:
            if line.startswith(">"):
                rest = ""
                continue
            s = "".join(ch for ch in line if ch.isalpha())
            if not s:
                continue
            rest = flush_windows(rest + s)
        del buf, size
    return n


class Genome:
    """Fragments + BLAST database of one genome (made once per run)."""

    def __init__(self, path, work, blast_bin=None):
        self.path = path
        self.dir = tempfile.mkdtemp(prefix="g", dir=work)
        self.fa = os.path.join(self.dir, "frag.fa")
        self.n = fragments(path, self.fa)
        subprocess.run([_tool("makeblastdb", blast_bin), "-in", self.fa, "-dbtype", "nucl"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True, **NO_WINDOW)


def _tool(name, blast_bin=None):
    if blast_bin:
        p = os.path.join(blast_bin, name)
        if os.path.exists(p) or os.path.exists(p + ".exe"):
            return p
    p = shutil.which(name)
    if not p:
        raise RuntimeError("%s not found (BLAST+ is needed)" % name)
    return p


def _blast(q, s, threads, blast_bin):
    out = subprocess.run([_tool("blastn", blast_bin), "-db", s.fa, "-query", q.fa, "-dust", "no",
                          "-max_target_seqs", "1", "-num_threads", str(threads), "-outfmt", "6"],
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True, **NO_WINDOW).stdout
    best = {}
    for line in out.splitlines():
        r = line.split("\t")
        qi = int(r[0])
        if qi in best or int(r[3]) < MIN_LEN or float(r[2]) < MIN_ID:
            continue
        best[qi] = (int(r[1]), 100 - (100 - float(r[2])) / CORR)
    return best


def _stats(vals):
    if not vals:
        return None, None
    m = sum(vals) / len(vals)
    return m, max(0.0, sum(v * v for v in vals) / len(vals) - m * m) ** 0.5


def ani(g1, g2, threads=1, blast_bin=None):
    """Two-way ANI of two Genome objects: {ani, sd, fragments, min_fragments, one_way_1, one_way_2}
    (ani None if fewer than MIN_HITS reciprocal best matches)."""
    h1 = _blast(g1, g2, threads, blast_bin)
    h2 = _blast(g2, g1, threads, blast_bin)
    rbm = [idv for q2, (s1, idv) in h2.items() if s1 in h1 and h1[s1][0] == q2]
    a, sd = _stats(rbm)
    o1 = _stats([v for _, v in h1.values()])[0] if len(h1) >= MIN_HITS else None
    o2 = _stats([v for _, v in h2.values()])[0] if len(h2) >= MIN_HITS else None
    ok = len(rbm) >= MIN_HITS
    nmin = min(g1.n, g2.n)
    return {"ani": round(a, 2) if ok else None, "sd": round(sd, 2) if ok else None, "fragments": len(rbm),
            "min_fragments": nmin, "coverage": round(100.0 * len(rbm) / nmin, 1) if nmin else None, "one_way_1": round(o1, 2) if o1 else None,
            "one_way_2": round(o2, 2) if o2 else None}
