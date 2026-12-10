#!/usr/bin/env python3
"""Consensus G4 loci: regions called by at least --min tools on the same strand.

All calls from the tool BEDs <prefix>_<tool>.bed are pooled per strand and every set of
overlapping calls (single-linkage, any overlap of >= 1 nt) is merged into one locus. A
locus is kept if calls from >= --min different tools are in it. BED score = n tools x 200
(capped at 1000), name = "<n>tools:<tool,tool,...>".

Usage: python3 consensus.py <prefix> [--tools G4mer,G4Hunter,...] [--min 3]
Tools whose BED is missing are skipped and reported.
"""
import argparse
import os
from collections import defaultdict

DEFAULT_TOOLS = "G4mer,G4Hunter,pqsfinder,cGcC,rG4detector,canonical_G3"


def read_bed(path):
    for line in open(path):
        if not line.strip() or line.startswith(("track", "browser", "#")):
            continue
        c = line.rstrip("\n").split("\t")
        yield c[0], int(c[1]), int(c[2]), c[5]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prefix")
    ap.add_argument("--tools", default=DEFAULT_TOOLS)
    ap.add_argument("--min", type=int, default=3)
    ap.add_argument("--out", help="default <prefix>_consensus.bed")
    a = ap.parse_args()

    calls = defaultdict(list)            # (chrom, strand) -> [(start, end, tool)]
    used = []
    for t in a.tools.split(","):
        p = f"{a.prefix}_{t}.bed"
        if not os.path.exists(p):
            print(f"skip {t}: {p} not found")
            continue
        used.append(t)
        for ch, s, e, st in read_bed(p):
            calls[(ch, st)].append((s, e, t))

    loci = []
    for (ch, st), iv in calls.items():
        iv.sort()
        cur = None
        for s, e, t in iv:
            if cur and s < cur[1]:
                cur[1] = max(cur[1], e)
                cur[2].add(t)
            else:
                if cur:
                    loci.append((ch, cur[0], cur[1], st, cur[2]))
                cur = [s, e, {t}]
        if cur:
            loci.append((ch, cur[0], cur[1], st, cur[2]))

    keep = sorted(l for l in loci if len(l[4]) >= a.min)
    out = a.out or f"{a.prefix}_consensus.bed"
    with open(out, "w") as f:
        f.write(f'track name="G4 consensus" description="loci called by >={a.min} of '
                f'{", ".join(used)}; score = n tools x 200" useScore=1 visibility=squish '
                f'colorByStrand="200,0,0 0,0,200"\n')
        for ch, s, e, st, ts in keep:
            names = ",".join(sorted(ts))
            f.write(f"{ch}\t{s}\t{e}\t{len(ts)}tools:{names}\t{min(1000, 200 * len(ts))}\t{st}\n")
    print(f"consensus: {len(keep)} loci (minus: {sum(l[3] == '-' for l in keep)}) "
          f"from {len(used)} tools -> {out}")


if __name__ == "__main__":
    main()
