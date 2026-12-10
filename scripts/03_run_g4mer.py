#!/usr/bin/env python3
"""
Score a FASTA of regions with G4mer (default predictor) and write the result in the
same layout as merged G4Hunter output, so steps 04 and 05 work unchanged.

Every sequence is scored with sliding 70-nt windows (the length G4mer was trained
on). Overlapping windows with P(rG4) >= --threshold are merged into one block, and
each block is written as one line:

    Start  End  Sequence  Length  Score

with Start/End relative to the input sequence (0-based, half-open) and
Score = the highest window P(rG4) in the block. As in G4Hunter output, positive
scores are G4s on the sense strand of the FASTA sequence and negative scores are G4s
on the antisense strand (scored on the reverse complement; Start/End are still given
on the sense sequence). Use --sense-only to skip the antisense strand.

Expects FASTA headers from `bedtools getfasta -s -name` (>NAME::chrom:start-end(strand)),
as steps 04 and 05 do.

Usage:
    python3 03_run_g4mer.py <input.fa> <output.txt> [--threshold 0.5] [--sense-only]
    python3 03_run_g4mer.py example/example_regions.fa /tmp/g4mer.txt --dry-run

--dry-run replaces the model with a G-run counter so the plumbing can be tested
without the model weights; its scores are NOT G4mer predictions.

Model access (once): accept the non-commercial licence at
https://huggingface.co/Biociphers/g4mer, then run `hf auth login` or export HF_TOKEN.

Author: Nejc Haberman
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g4mer  # noqa: E402

COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name, chunks = line, []
            elif line:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks).upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta")
    ap.add_argument("output")
    ap.add_argument("--threshold", type=float, default=0.5,
                    help="min window P(rG4) to call a G4 (default 0.5)")
    ap.add_argument("--stride", type=int, default=1, help="window step (default 1)")
    ap.add_argument("--sense-only", action="store_true",
                    help="do not score the antisense strand")
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--device", help="cpu, mps or cuda (default: best available)")
    ap.add_argument("--dry-run", action="store_true",
                    help="G-run stub instead of the model (testing only)")
    a = ap.parse_args()

    records = list(read_fasta(a.fasta))
    if not records:
        sys.exit(f"no sequences in {a.fasta}")
    prob = g4mer.get_prob_fn(a.dry_run, a.device, a.batch_size)
    if a.dry_run:
        sys.stderr.write("DRY RUN: G-run stub, not G4mer\n")

    seqs = [s for _, s in records]
    sense = g4mer.window_probs(seqs, prob, a.stride)
    anti = (g4mer.window_probs([rc(s) for s in seqs], prob, a.stride)
            if not a.sense_only else [[] for _ in seqs])

    n_pos = n_neg = 0
    with open(a.output, "w") as out:
        for (header, seq), wp, wa in zip(records, sense, anti):
            n = len(seq)
            rows = []
            for s, e, p in g4mer.merge_windows(wp, a.threshold, seq_len=n):
                rows.append((s, e, seq[s:e], p))
                n_pos += 1
            for s, e, p in g4mer.merge_windows(wa, a.threshold, seq_len=n):
                fs, fe = n - e, n - s          # back to sense-sequence coordinates
                rows.append((fs, fe, seq[fs:fe], -p))
                n_neg += 1
            out.write(header + "\n")
            out.write("Start\tEnd\tSequence\tLength\tScore\n")
            for s, e, sq, p in sorted(rows):
                out.write(f"{s}\t{e}\t{sq}\t{e - s}\t{p:.4f}\n")
    sys.stderr.write(f"{len(records)} sequences; G4mer blocks >= {a.threshold}: "
                     f"{n_pos} sense, {n_neg} antisense\n")


if __name__ == "__main__":
    main()
