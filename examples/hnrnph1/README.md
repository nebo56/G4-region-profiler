# Example: multi-tool G4 tracks for HNRNPH1 (hg38) in IGV

Predicts G-quadruplexes across one genomic region on both strands with several
tools and writes bigWig/BED tracks, a consensus BED and an IGV session.
The example region is chr5:179,613,792-179,635,587 (hg38), which covers
HNRNPH1 (MANE Select ENST00000393432.9). HNRNPH1 is on the minus strand, so
the `*_minus` tracks are the sense (RNA) strand. Any region works: set
`CHROM`, `START0` and `END0`.

## Run

```bash
GENOME=/path/to/GRCh38.primary_assembly.genome.fa \
OUT=hnrnph1_g4 \
./examples/hnrnph1/run_all.sh
```

Then in IGV: **File → Open Session** → `<OUT>/HNRNPH1_hg38_IGV_session.xml`.

Settings (environment variables, see the top of `run_all.sh`):

| variable | default | meaning |
|---|---|---|
| `GENOME` | required | indexed FASTA (`samtools faidx`) |
| `CHROM`, `START0`, `END0` | HNRNPH1 region | 0-based, half-open |
| `OUT`, `PREFIX` | `./hnrnph1_g4`, `HNRNPH1_hg38` | output folder and file prefix |
| `PY` | `python3` | Python with numpy and pyBigWig |
| `G4MER_PY` | `$PY` | Python with torch and transformers |
| `G4MER_ARGS` | empty | e.g. `--device cpu`, or `--dry-run` to test without the model |
| `TRANSCRIPT_BED` | empty | BED12 of the transcript to show alongside |
| `RG4DET_MODELS` | empty | folder with rG4detector `model_0.h5` … `model_10.h5`; step skipped if empty |

Other requirements: samtools, R with `pqsfinder` and `Biostrings`.

## Tools and calls

| tool | track | call (BED) |
|---|---|---|
| **G4mer** (default) | per-nt max P(rG4) over 70-nt windows | P ≥ 0.5 |
| G4Hunter | 25-nt window score, minus = C-richness of + strand | score ≥ 1.2 |
| pqsfinder | – | default settings |
| cGcC | 60-nt windows (G4RNA screener default), value at window centre | cGcC ≥ 4.5 |
| rG4detector (optional) | per-nt detection score, 11-model ensemble | ≥ 1.0 (no published cutoff) |
| G3 / G2 motifs | – | (G≥3 N1–7)×4 and (G≥2 N1–7)×4 |

**Consensus** (`consensus.py`): calls from G4mer, G4Hunter, pqsfinder, cGcC,
rG4detector and canonical G3 motifs are pooled per strand, overlapping calls
are merged, and loci with calls from ≥ 3 tools are kept (score = n tools × 200).

G4mer is gated on Hugging Face and licensed for non-commercial use: accept the
terms at <https://huggingface.co/Biociphers/g4mer>, then `hf auth login`.
Please cite each tool's own publication (see its model card or repository).

## Files

| script | step |
|---|---|
| `run_all.sh` | runs everything below |
| `g4mer_track.py` | G4mer per-nt scores (uses `scripts/g4mer.py`) |
| `g4hunter_motif_tracks.py` | G4Hunter bedGraph/bigWig + calls, motif scan |
| `pqsfinder.R` | pqsfinder |
| `rg4detector.py` | rG4detector detection mode, re-implemented from OrensteinLab/rG4detector `code/utils.py` |
| `build_tracks.py` | bigWig + BED for G4mer, cGcC, rG4detector, pqsfinder |
| `consensus.py` | consensus BED |
| `igv_session.py` | IGV session XML |
