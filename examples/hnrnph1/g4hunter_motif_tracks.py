#!/usr/bin/env python3
"""G4 prediction tracks (G4Hunter + G4 motifs) for a genomic window, both strands, hg38.
Coordinates: everything is computed on the + strand genome string, so no reverse-complement
index mapping is needed. Minus-strand G-richness = plus-strand C-richness (score sign flipped).
Usage: python3 g4hunter_motif_tracks.py region_seq.txt seq_start0 chrom start0 end0 outprefix chrom_size
region_seq.txt is the + strand sequence starting at seq_start0 (0-based); pad it by >= 12 nt
on each side of [start0, end0) so every base has a full 25-nt window.
Writes <outprefix>_G4Hunter_{plus,minus}.bedGraph/.bw and _G4Hunter/_canonical_G3/_twotetrad_G2 BEDs.
"""
import sys, re
import numpy as np, pyBigWig
seqf, seq0, chrom, s0, e0, pre = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
csize = int(sys.argv[7])
W, THR = 25, 1.2                     # G4Hunter defaults (Bedrat et al. 2016)
seq = open(seqf).read().strip().upper()
n = len(seq)
# per-nt G4Hunter score on + strand
sc = np.zeros(n)
for m in re.finditer(r'G+|C+', seq):
    v = min(len(m.group()), 4) * (1 if m.group()[0] == 'G' else -1)
    sc[m.start():m.end()] = v
cs = np.concatenate([[0], np.cumsum(sc)])
win = (cs[W:] - cs[:-W]) / W          # win[i] = mean score of seq[i:i+W]
half = W // 2
def bedgraph(sign, strand):
    rows = []
    for g in range(s0, e0):           # genomic 0-based position
        i = g - seq0 - half           # window centred on g
        rows.append(round(sign * win[i], 3))
    with open(f'{pre}_G4Hunter_{strand}.bedGraph', 'w') as f:
        f.write(f'track type=bedGraph name="G4Hunter {strand} strand" description="G4Hunter W=25, positive = G-rich on {strand} strand" visibility=full autoScale=off viewLimits=-2:2 color=200,0,0 altColor=0,0,200\n')
        prev, st = None, s0
        for k, v in enumerate(rows + [None]):
            if v != prev:
                if prev is not None: f.write(f'{chrom}\t{st}\t{s0+k}\t{prev}\n')
                prev, st = v, s0 + k
    return rows
hits = []
for sign, strand in [(1, '+'), (-1, '-')]:
    sname = 'plus' if strand == '+' else 'minus'
    vals = bedgraph(sign, sname)
    bw = pyBigWig.open(f'{pre}_G4Hunter_{sname}.bw', 'w'); bw.addHeader([(chrom, csize)])
    bw.addEntries(chrom, s0, values=[float(v) for v in vals], span=1, step=1); bw.close()
    # windows above threshold, merged
    sel = [i for i in range(len(win)) if sign * win[i] >= THR and seq0 + i >= s0 and seq0 + i + W <= e0]
    blocks = []
    for i in sel:
        if blocks and i <= blocks[-1][1]: blocks[-1][1] = i + W
        else: blocks.append([i, i + W])
    for a, b in blocks:
        mx = max(sign * win[i] for i in range(a, b - W + 1))
        hits.append((chrom, seq0 + a, seq0 + b, f'G4H_{mx:.2f}', min(1000, int(mx * 400)), strand, 'G4Hunter'))
    # motifs, searched on + strand: G-motif for '+', C-motif for '-' (== G on minus)
    for name, g, c in [('canonical_G3', r'G{3,}(?:[ACGTN]{1,7}?G{3,}){3}', r'C{3,}(?:[ACGTN]{1,7}?C{3,}){3}'),
                       ('twotetrad_G2', r'G{2,}(?:[ACGTN]{1,7}?G{2,}){3}', r'C{2,}(?:[ACGTN]{1,7}?C{2,}){3}')]:
        for m in re.finditer(g if strand == '+' else c, seq):
            a, b = seq0 + m.start(), seq0 + m.end()
            if a >= s0 and b <= e0:
                hits.append((chrom, a, b, name, 1000 if name.startswith('canonical') else 500, strand, name))
for t in ['G4Hunter', 'canonical_G3', 'twotetrad_G2']:
    rows = sorted(h for h in hits if h[6] == t)
    with open(f'{pre}_{t}.bed', 'w') as f:
        f.write(f'track name="{t}" description="{t} hits, hg38, strand-aware" useScore=1 visibility=squish colorByStrand="200,0,0 0,0,200"\n')
        for h in rows: f.write('\t'.join(map(str, h[:6])) + '\n')
    print(t, 'plus', sum(h[5] == '+' for h in rows), 'minus', sum(h[5] == '-' for h in rows))
