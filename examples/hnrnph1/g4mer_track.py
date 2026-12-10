#!/usr/bin/env python3
"""Per-nucleotide G4mer track for a region, both strands.

Reads <workdir>/plus.fa and <workdir>/minus.fa (the region, 5'->3' on each strand) and
writes <workdir>/g4mer_plus.txt and g4mer_minus.txt: one value per FASTA position, the
highest P(rG4) of any 70-nt window (stride 1) that covers that base.
build_tracks.py turns these into bigWig and BED (calls = runs of P >= 0.5).

Usage: python3 g4mer_track.py <workdir> [--dry-run] [--device mps]
Needs torch + transformers and access to the gated model (see scripts/g4mer.py).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
import g4mer  # noqa: E402


def read_seq(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("workdir")
    ap.add_argument("--dry-run", action="store_true", help="G-run stub, not the model")
    ap.add_argument("--device")
    ap.add_argument("--batch-size", type=int, default=256)
    a = ap.parse_args()
    prob = g4mer.get_prob_fn(a.dry_run, a.device, a.batch_size)
    for st in ("plus", "minus"):
        seq = read_seq(os.path.join(a.workdir, f"{st}.fa"))
        wp = g4mer.window_probs([seq], prob)[0]
        track = g4mer.per_base_max(wp, len(seq))
        with open(os.path.join(a.workdir, f"g4mer_{st}.txt"), "w") as f:
            f.write("\n".join(f"{v:.4f}" for v in track) + "\n")
        n_hi = sum(p >= 0.5 for _, p in wp)
        print(f"G4mer {st}: {len(seq)} nt, {len(wp)} windows, {n_hi} with P >= 0.5, "
              f"max {max(p for _, p in wp):.3f}" + (" [DRY RUN]" if a.dry_run else ""))


if __name__ == "__main__":
    main()
