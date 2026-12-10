#!/usr/bin/env python3
"""bigWig and BED tracks for G4mer, cGcC, rG4detector and pqsfinder, both strands.

Reads from <workdir>: plus.fa, minus.fa (region 5'->3' on each strand), and, if present,
g4mer_{plus,minus}.txt, rg4_{plus,minus}.txt (per-nucleotide scores, FASTA order) and
pqsfinder.tsv. Writes <prefix>_<tool>_{plus,minus}.bw and <prefix>_<tool>.bed.

Calls (BED):
  G4mer        runs of bases whose best covering 70-nt window has P(rG4) >= 0.5
  cGcC         60-nt windows (G4RNA screener default) with cGcC >= 4.5, merged
  rG4detector  runs of per-nt score >= 1.0 (no published cutoff; about the 99th
               percentile in the 2026-11-19 HNRNPH1 run)
  pqsfinder    default settings

Usage: python3 build_tracks.py <workdir> <chrom> <start0> <end0> <chrom_size> <prefix>
"""
import csv
import os
import re
import sys

import numpy as np
import pyBigWig

wd, CHROM, S0, E0, CSIZE, OUT = (sys.argv[1], sys.argv[2], int(sys.argv[3]),
                                 int(sys.argv[4]), int(sys.argv[5]), sys.argv[6])
L = E0 - S0


def g0(i, st):
    """FASTA index on strand st -> genome 0-based position."""
    return S0 + i if st == "plus" else E0 - 1 - i


def rd(fa):
    return "".join(l.strip() for l in open(fa) if not l.startswith(">")).upper()


seqs = {st: rd(os.path.join(wd, f"{st}.fa")) for st in ("plus", "minus")}
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
assert seqs["minus"] == rc(seqs["plus"]) and len(seqs["plus"]) == L, "plus/minus FASTA mismatch"


def cgcc(s):
    G = sum(10 * i * (len(m) - i + 1) for m in re.findall("G+", s) for i in range(1, len(m) + 1))
    C = sum(10 * i * (len(m) - i + 1) for m in re.findall("C+", s) for i in range(1, len(m) + 1))
    return G / (C or 1)


assert abs(cgcc("GGGACCA") - 100 / 40) < 1e-9


def write_bw(vals, st, name):
    """vals: one value per FASTA index (np.nan = no value)."""
    pts = sorted((g0(i, st), float(v)) for i, v in enumerate(vals) if not np.isnan(v))
    bw = pyBigWig.open(f"{OUT}_{name}_{st}.bw", "w")
    bw.addHeader([(CHROM, CSIZE)])
    bw.addEntries([CHROM] * len(pts), [p for p, _ in pts], ends=[p + 1 for p, _ in pts],
                  values=[v for _, v in pts])
    bw.close()


def merged_hits(vals, st, thr, W):
    """vals indexed by window start (W = window length, 1 for per-nt scores);
    returns genome intervals (start, end, max value)."""
    out = []
    for i, v in enumerate(vals):
        if v >= thr:
            if out and i <= out[-1][1]:
                out[-1][1] = i + W
                out[-1][2] = max(out[-1][2], v)
            else:
                out.append([i, i + W, v])
    res = []
    for a, b, v in out:
        x, y = sorted([g0(a, st), g0(b - 1, st)])
        res.append((x, y + 1, v))
    return res


beds = {"cGcC": []}
for st in ("plus", "minus"):
    s = seqs[st]
    strand = "+" if st == "plus" else "-"
    W = 60
    win = np.array([cgcc(s[i:i + W]) for i in range(L - W + 1)])
    cen = np.full(L, np.nan)
    cen[W // 2: W // 2 + len(win)] = win
    write_bw(cen, st, "cGcC")
    beds["cGcC"] += [(CHROM, a, b, f"cGcC_{v:.1f}", min(1000, int(v * 100)), strand)
                     for a, b, v in merged_hits(win, st, 4.5, W)]
    for tool, fn, thr, label, scale in (("G4mer", "g4mer", 0.5, "G4mer", 1000),
                                        ("rG4detector", "rg4", 1.0, "rG4det", 400)):
        f = os.path.join(wd, f"{fn}_{st}.txt")
        if not os.path.exists(f):
            continue
        r = np.loadtxt(f)
        assert len(r) == L, (f, len(r), L)
        write_bw(r, st, tool)
        beds.setdefault(tool, [])
        beds[tool] += [(CHROM, a, b, f"{label}_{v:.2f}", min(1000, int(v * scale)), strand)
                       for a, b, v in merged_hits(r, st, thr, 1)]

pq = os.path.join(wd, "pqsfinder.tsv")
if os.path.exists(pq):
    beds["pqsfinder"] = [(CHROM, int(r["start"]), int(r["end"]), r["name"], int(float(r["score"])),
                          r["strand"]) for r in csv.DictReader(open(pq), delimiter="\t")]

for t, rows in beds.items():
    with open(f"{OUT}_{t}.bed", "w") as f:
        f.write(f'track name="{t}" description="{t} G4 calls, strand-aware" useScore=1 '
                f'visibility=squish colorByStrand="200,0,0 0,0,200"\n')
        for r_ in sorted(rows):
            f.write("\t".join(map(str, r_)) + "\n")
    print(t, len(rows), "calls; minus:", sum(x[5] == "-" for x in rows))
