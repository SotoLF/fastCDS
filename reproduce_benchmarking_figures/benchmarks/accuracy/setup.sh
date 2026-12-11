#!/usr/bin/env bash
# Build the environments and fetch the data for the Table S1 accuracy benchmark,
# with the versions in versions.tsv. Needs conda (miniforge) and about 16 GB of disk.
# Usage: bash setup.sh <data_dir>
set -euo pipefail
D=${1:?usage: setup.sh <data_dir>}
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
mkdir -p "$D"
source "$(conda info --base)/etc/profile.d/conda.sh"

# 1) fastCDS 2.5.0
conda create -y -q -n fcds_build -c conda-forge cmake cxx-compiler make >/dev/null
conda activate fcds_build
cmake -S "$REPO" -B "$REPO/build" -DCMAKE_BUILD_TYPE=Release >/dev/null
cmake --build "$REPO/build" -j4
"$REPO/build/fastCDS" --version
conda deactivate

# 2) R + Bioconductor 3.22 (ensembldb, GenomicFeatures, EnsDb v86).
#    zlib/bzip2/xz/libcurl headers are needed to compile Rhtslib.
conda create -y -q -n fcds_r -c conda-forge r-base=4.5.2 r-biocmanager \
    zlib bzip2 xz libcurl "libxml2=2.13.9" c-compiler cxx-compiler make >/dev/null
conda run -n fcds_r Rscript -e 'BiocManager::install(version="3.22", ask=FALSE, update=FALSE);
  BiocManager::install(c("ensembldb","GenomicFeatures","txdbmaker","EnsDb.Hsapiens.v86"),
                       ask=FALSE, update=FALSE, Ncpus=4)'
conda run -n fcds_r Rscript -e 'for (p in c("ensembldb","GenomicFeatures","EnsDb.Hsapiens.v86"))
  cat(p, as.character(packageVersion(p)), "\n")'

# 3) TransVar 2.5.10 with its Ensembl 95 database
conda create -y -q -n fcds_transvar -c conda-forge python=3.10 pip gcc zlib >/dev/null
conda run -n fcds_transvar pip install -q "transvar==2.5.10.20211024"
mkdir -p "$D/tvdb"
TRANSVAR_DOWNLOAD_DIR="$D/tvdb" conda run -n fcds_transvar \
    sh -c 'echo "" | transvar config --download_anno --refversion hg38 --skip_reference'

# 4) Data
cd "$D"
E=https://ftp.ensembl.org/pub
get() { [ -s "$2" ] || curl -sSfL -o "$2" "$1"; }
get $E/release-86/gtf/homo_sapiens/Homo_sapiens.GRCh38.86.chr.gtf.gz Homo_sapiens.GRCh38.86.chr.gtf.gz
get $E/release-95/gtf/homo_sapiens/Homo_sapiens.GRCh38.95.gtf.gz     Homo_sapiens.GRCh38.95.gtf.gz
get $E/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz   Homo_sapiens.GRCh38.116.gtf.gz
get $E/release-95/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz Homo_sapiens.GRCh38.95.pep.all.fa.gz
for g in *.gtf.gz; do [ -s "${g%.gz}" ] || gunzip -k "$g"; done
get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz hg38.fa.gz
[ -s hg38.fa ] || gunzip -k hg38.fa.gz
conda run -n fcds_transvar transvar config -k reference -v "$D/hg38.fa" --refversion hg38

# UniProt 2026_04. The FTP "current_release" moves every 8 weeks: if it is past
# 2026_04, copy these two files from the original run instead (checksums.md5).
U=https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase
get $U/genome_annotation_tracks/UP000005640_9606_beds/UP000005640_9606_proteome.bed UP000005640_9606_proteome.bed
get $U/idmapping/by_organism/HUMAN_9606_idmapping.dat.gz HUMAN_9606_idmapping.dat.gz

echo "Checking files against the original run:"
md5sum -c --ignore-missing "$REPO/reproduce_benchmarking_figures/benchmarks/accuracy/checksums.md5"
echo "setup done: $D"
