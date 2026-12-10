"""G4mer scoring helpers, shared by 03_run_g4mer.py and examples/.

G4mer (Biociphers, https://huggingface.co/Biociphers/g4mer) is a BERT model that predicts RNA G-quadruplex (rG4) formation from sequence.

Model facts (Hugging Face model card, Biociphers/g4mer):
  * input: overlapping 6-mers joined by spaces, DNA alphabet (T, not U);
  * trained on sequences of at most 70 nt, so longer sequences are scored with a
    sliding 70-nt window;
  * output: softmax(logits)[:, 1] = P(rG4).
The model is gated and licensed for NON-COMMERCIAL use only. Accept the terms at
https://huggingface.co/Biociphers/g4mer, then `hf auth login` (or export HF_TOKEN).

Caveat: G4mer was trained on rG4-seq from HeLa cells (rG4-seeker reanalysis), so its
agreement with HeLa rG4-seq data is partly circular.
"""
import os
import re

WINDOW = 70
K = 6
MODEL = "Biociphers/g4mer"


def to_kmers(seq, k=K):
    seq = seq.upper().replace("U", "T")
    return " ".join(seq[i:i + k] for i in range(len(seq) - k + 1))


def windows(seq, w=WINDOW, stride=1):
    """(offset, subsequence) tiles over seq. A sequence of <= w nt is one window; the
    last tile is anchored at the 3' end so no base is left out."""
    n = len(seq)
    if n <= w:
        return [(0, seq)]
    starts = list(range(0, n - w + 1, stride))
    if starts[-1] != n - w:
        starts.append(n - w)
    return [(s, seq[s:s + w]) for s in starts]


def stub_prob(seqs):
    """Offline stand-in for the model (--dry-run): 1.0 if the window has >= 4 G-runs
    of >= 3, 0.5 if >= 4 G-runs of >= 2, else 0. Tests the plumbing only."""
    out = []
    for s in seqs:
        s = s.upper()
        out.append(1.0 if len(re.findall(r"G{3,}", s)) >= 4 else
                   0.5 if len(re.findall(r"G{2,}", s)) >= 4 else 0.0)
    return out


class G4merScorer:
    """Loads Biociphers/g4mer once; .prob(list of <=70-nt seqs) -> list of P(rG4)."""

    def __init__(self, device=None, batch_size=256, model=MODEL):
        import torch
        from transformers import AutoTokenizer, AutoModelForSequenceClassification
        self.torch = torch
        if device is None:
            device = ("cuda" if torch.cuda.is_available() else
                      "mps" if torch.backends.mps.is_available() else "cpu")
        self.device = device
        self.bs = batch_size
        token = os.environ.get("HF_TOKEN")  # None -> use the cached `hf auth login`
        self.tok = AutoTokenizer.from_pretrained(model, token=token)
        self.m = (AutoModelForSequenceClassification
                  .from_pretrained(model, token=token).to(device).eval())

    def prob(self, seqs):
        out = []
        with self.torch.no_grad():
            for i in range(0, len(seqs), self.bs):
                enc = self.tok([to_kmers(s) for s in seqs[i:i + self.bs]],
                               return_tensors="pt", padding=True,
                               truncation=True).to(self.device)
                p = self.torch.softmax(self.m(**enc).logits, dim=1)[:, 1]
                out.extend(p.cpu().tolist())
        return out


def get_prob_fn(dry_run=False, device=None, batch_size=256):
    if dry_run:
        return stub_prob
    return G4merScorer(device=device, batch_size=batch_size).prob


def window_probs(seqs, prob_fn, stride=1):
    """For each sequence, a list of (offset, P) for every window; all windows of all
    sequences go to the model in one batched call."""
    flat, owner = [], []
    for i, s in enumerate(seqs):
        for off, sub in windows(s, stride=stride):
            flat.append(sub)
            owner.append((i, off))
    probs = prob_fn(flat) if flat else []
    res = [[] for _ in seqs]
    for (i, off), p in zip(owner, probs):
        res[i].append((off, float(p)))
    return res


def merge_windows(win_probs, threshold, w=WINDOW, seq_len=None):
    """Merge overlapping windows with P >= threshold into blocks.
    Returns [(start, end, max P)] in sequence coordinates (0-based, half-open)."""
    blocks = []
    for off, p in sorted(win_probs):
        if p < threshold:
            continue
        end = off + w if seq_len is None else min(off + w, seq_len)
        if blocks and off <= blocks[-1][1]:
            blocks[-1][1] = max(blocks[-1][1], end)
            blocks[-1][2] = max(blocks[-1][2], p)
        else:
            blocks.append([off, end, p])
    return [tuple(b) for b in blocks]


def per_base_max(win_probs, seq_len, w=WINDOW):
    """Per-nucleotide track: the highest P of any window that covers the base."""
    out = [0.0] * seq_len
    for off, p in win_probs:
        for j in range(off, min(off + w, seq_len)):
            if p > out[j]:
                out[j] = p
    return out
