#!/usr/bin/env python3
"""Write an IGV session (hg38) that loads every track <prefix>_* found next to it.

Order: transcript, consensus, then per-strand score tracks (G4mer first), then the BEDs
of each tool. Paths in the session are relative, so keep the session in the same
folder as the tracks. Minus-strand tracks are blue, plus-strand red.

Usage: python3 igv_session.py <prefix> <locus> [--genome hg38]
"""
import argparse
import os
from xml.sax.saxutils import quoteattr

SCORE_TRACKS = [("G4mer", 0, 1), ("G4Hunter", -2, 2), ("rG4detector", 0, 2.5), ("cGcC", 0, 10)]
BEDS = ["G4mer", "pqsfinder", "G4Hunter", "cGcC", "rG4detector", "canonical_G3", "twotetrad_G2"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prefix")
    ap.add_argument("locus")
    ap.add_argument("--genome", default="hg38")
    a = ap.parse_args()
    d, base = os.path.split(os.path.abspath(a.prefix))
    have = lambda f: os.path.exists(os.path.join(d, f))

    res, tracks = [], []
    for f in (f"{base}_transcript.bed", f"{base}_consensus.bed"):
        if have(f):
            res.append(f)
    for tool, lo, hi in SCORE_TRACKS:
        for st, col in (("minus", "0,0,180"), ("plus", "180,0,0")):
            f = f"{base}_{tool}_{st}.bw"
            if have(f):
                res.append(f)
                tracks.append(
                    f'    <Track attributeKey={quoteattr(f)} autoScale="false" id={quoteattr(f)} '
                    f'name="{tool} {st} strand" renderer="BAR_CHART" color="{col}">'
                    f'<DataRange baseline="0" maximum="{hi}" minimum="{lo}" type="LINEAR"/></Track>')
    for tool in BEDS:
        f = f"{base}_{tool}.bed"
        if have(f):
            res.append(f)

    out = os.path.join(d, f"{base}_IGV_session.xml")
    with open(out, "w") as o:
        o.write('<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n')
        o.write(f'<Session genome={quoteattr(a.genome)} locus={quoteattr(a.locus)} version="8">\n')
        o.write("  <Resources>\n")
        for f in res:
            o.write(f"    <Resource path={quoteattr(f)}/>\n")
        o.write("  </Resources>\n")
        o.write('  <Panel name="DataPanel">\n')
        o.write("\n".join(tracks) + "\n")
        o.write("  </Panel>\n</Session>\n")
    print(f"IGV session: {len(res)} files -> {out}")


if __name__ == "__main__":
    main()
