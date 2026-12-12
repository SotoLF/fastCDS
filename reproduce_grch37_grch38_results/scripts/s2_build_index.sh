#!/usr/bin/env bash
# Step 2: fastCDS index (format v5) of the NCBI GTF.
#
#   scripts/s2_build_index.sh grch38|grch37        -> INDEX_DIR/<asm>_v5.idx
#
# The sha256 of the new index is compared with that of the index used for the
# published results (environment/index_SHA256SUMS) for information only. Byte
# identity is expected only from an equivalent build: the published index was
# reproduced byte for byte by clean Release builds of trees 25e86f96 and 622fa849
# with g++ 9.4.0, but another compiler, version or flags may write a different file
# without any change in the coordinates. A different sha256 is reported, not an
# error; s7_compare.sh then shows whether the results are the same.
set -euo pipefail
source "$(dirname -- "$0")/config.sh"
set_assembly "${1:?usage: s2_build_index.sh grch38|grch37}"
check_fastcds
need "$GTF"
mkdir -p "$INDEX_DIR"
"$BIN" index --gtf "$GTF" --out "$INDEX" > "$INDEX.log" 2>&1 || die "fastCDS index failed (see $INDEX.log)"
want=$(awk -v f="${ASM}_v5.idx" '$2 == f {print $1}' "$ROOT/environment/index_SHA256SUMS")
got=$(sha256sum "$INDEX" | cut -d' ' -f1)
echo "$got  $(basename "$INDEX")" > "$INDEX.sha256"
if [ "$got" = "$want" ]; then
  echo "$INDEX: sha256 identical to the index of the published runs"
else
  echo "note: $INDEX: sha256 $got differs from the index of the published runs ($want)."
  echo "      This is expected with a different compiler or build; compare the results with s7_compare.sh."
fi
