#!/usr/bin/env bash
# ------------------------------------------------------------------
# Multi-tool G4 tracks for one genomic region, both strands, for IGV.
# Example: HNRNPH1 on hg38 (chr5:179,613,792-179,635,587). HNRNPH1 is on
# the minus strand, so the *_minus tracks are the sense (RNA) strand.
#
#   1. region FASTA, + and - strand (samtools faidx)
#   2. G4mer         per-nt P(rG4) + calls          (default predictor)
#   3. G4Hunter      score + calls, G3/G2 motif scan
#   4. pqsfinder     default settings
#   5. rG4detector   optional, needs the authors' 11 trained models
#   6. bigWig/BED for G4mer, cGcC, rG4detector, pqsfinder
#   7. consensus     loci called by >= 3 tools on the same strand
#   8. IGV session
#
# Every setting can be overridden from the environment, e.g.
#   GENOME=/path/hg38.fa OUT=/tmp/hnrnph1 ./run_all.sh
# ------------------------------------------------------------------
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"

GENOME="${GENOME:?set GENOME to an indexed hg38 FASTA (samtools faidx)}"
CHROM="${CHROM:-chr5}"
START0="${START0:-179613791}"           # 0-based, half-open
END0="${END0:-179635587}"
PAD="${PAD:-100}"                       # flank for full G4Hunter windows at the edges
OUT="${OUT:-$PWD/hnrnph1_g4}"
PREFIX="${PREFIX:-HNRNPH1_hg38}"
PY="${PY:-python3}"                     # needs numpy + pyBigWig
G4MER_PY="${G4MER_PY:-$PY}"             # needs torch + transformers
G4MER_ARGS="${G4MER_ARGS:-}"            # e.g. --dry-run or --device cpu
TRANSCRIPT_BED="${TRANSCRIPT_BED:-}"    # optional BED12 of the transcript, copied in
RG4DET_MODELS="${RG4DET_MODELS:-}"      # optional dir with model_0.h5 .. model_10.h5
RG4_PY="${RG4_PY:-$PY}"                 # needs tensorflow

W="$OUT/work"; P="$OUT/$PREFIX"
mkdir -p "$W"
CSIZE=$(awk -v c="$CHROM" '$1==c{print $2}' "$GENOME.fai")
[ -n "$CSIZE" ] || { echo "$CHROM not in $GENOME.fai" >&2; exit 1; }

echo ">>> 1. region sequence"
samtools faidx "$GENOME" "$CHROM:$((START0+1))-$END0" > "$W/plus.fa"
samtools faidx -i "$GENOME" "$CHROM:$((START0+1))-$END0" > "$W/minus.fa"
samtools faidx "$GENOME" "$CHROM:$((START0+1-PAD))-$((END0+PAD))" | grep -v '^>' | tr -d '\n' > "$W/padded.txt"

echo ">>> 2. G4mer"
"$G4MER_PY" "$HERE/g4mer_track.py" "$W" $G4MER_ARGS

echo ">>> 3. G4Hunter + motifs"
"$PY" "$HERE/g4hunter_motif_tracks.py" "$W/padded.txt" $((START0-PAD)) "$CHROM" "$START0" "$END0" "$P" "$CSIZE"

echo ">>> 4. pqsfinder"
Rscript "$HERE/pqsfinder.R" "$W" "$CHROM" "$START0"

if [ -n "$RG4DET_MODELS" ]; then
    echo ">>> 5. rG4detector"
    "$RG4_PY" "$HERE/rg4detector.py" "$RG4DET_MODELS" "$W/plus.fa" "$W/rg4_plus.txt"
    "$RG4_PY" "$HERE/rg4detector.py" "$RG4DET_MODELS" "$W/minus.fa" "$W/rg4_minus.txt"
else
    echo ">>> 5. rG4detector skipped (RG4DET_MODELS not set)"
fi

echo ">>> 6. bigWig + BED"
"$PY" "$HERE/build_tracks.py" "$W" "$CHROM" "$START0" "$END0" "$CSIZE" "$P"

echo ">>> 7. consensus"
"$PY" "$HERE/consensus.py" "$P"

echo ">>> 8. IGV session"
if [ -n "$TRANSCRIPT_BED" ]; then cp "$TRANSCRIPT_BED" "${P}_transcript.bed"; fi
"$PY" "$HERE/igv_session.py" "$P" "$CHROM:$((START0+1))-$END0"
echo "done: $OUT"
