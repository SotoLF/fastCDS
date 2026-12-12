#!/usr/bin/env bash
# Step 1: transcript selection, discordance classes and ground truth (no fastCDS code).
# From NCBI's RefSeq alignments (knownrefseq_alns.bam, read with samtools view -F 0x904),
# the GTF, the RefSeq mRNA and protein FASTA and the genome:
#   - NM_ transcripts with the CDS on an NC_ contig and one usable alignment;
#     concordant / discordant (any X, I, D or soft clip in the CDS) / excluded
#   - truth per residue (3 genome positions per codon, 0 = not placed by NCBI),
#     on the primary contig and on every placement contig
#   - the 20/10 tiles of the discordant transcripts and one whole-protein query
#     per concordant transcript
#
#   scripts/s1_build_truth.sh grch38|grch37
# Writes OUT_DIR/<asm>/truth/ and OUT_DIR/<asm>/inputs/ (same files as <asm>/truth, <asm>/inputs).
set -euo pipefail
source "$(dirname -- "$0")/config.sh"
set_assembly "${1:?usage: s1_build_truth.sh grch38|grch37}"
need "$GTF" "$GENOME" "$GENOME.fai" "$BAM" "$RNA" "$PROT"
command -v "$SAMTOOLS" > /dev/null || die "samtools not found (SAMTOOLS=$SAMTOOLS)"
RAW=$WORK_DIR/truth_$ASM; T=$OUT_DIR/$ASM/truth; I=$OUT_DIR/$ASM/inputs
mkdir -p "$RAW" "$T" "$I"
if [ -x /usr/bin/time ]; then
  /usr/bin/time -v "$PYTHON" -I "$ROOT/scripts/lib/build_truth_tiles.py" \
      --gtf "$GTF" --bam "$BAM" --rna "$RNA" --protein "$PROT" --genome "$GENOME" \
      --samtools "$SAMTOOLS" --tilings "$WINDOW:$STEP" --out-dir "$RAW" > "$T/build_truth.log" 2>&1
else
  "$PYTHON" -I "$ROOT/scripts/lib/build_truth_tiles.py" \
      --gtf "$GTF" --bam "$BAM" --rna "$RNA" --protein "$PROT" --genome "$GENOME" \
      --samtools "$SAMTOOLS" --tilings "$WINDOW:$STEP" --out-dir "$RAW" > "$T/build_truth.log" 2>&1
fi
for f in transcripts events; do gzip -9nc "$RAW/$f.tsv" > "$T/$f.tsv.gz"; done
cp "$RAW/residues.tsv.gz" "$RAW/placement_residues.tsv.gz" "$T/"
gzip -9nc "$RAW/$TILING/expected.tsv" > "$T/expected_$TILING.tsv.gz"
gzip -9nc "$RAW/$TILING/queries_discordant.tsv" > "$I/queries_discordant_$TILING.tsv.gz"
gzip -9nc "$RAW/queries_concordant.tsv" > "$I/queries_concordant.tsv.gz"
( cd "$D" && sha256sum "$(basename "$GTF")" "$(basename "$GENOME")" "$(basename "$BAM")" "$(basename "$RNA")" "$(basename "$PROT")" ) > "$I/input_sha256.tsv"
[ "$KEEP" = 1 ] || rm -rf -- "${RAW:?}"
echo "$ASM truth: $T"
