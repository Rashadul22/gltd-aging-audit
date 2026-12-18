#!/usr/bin/env bash
# Resumable parallel download of the 11.09 GB Zenodo h5ad in 8 byte ranges + FASTA, then md5 check.
set -u
cd "$(dirname "$0")/.."
URL="https://zenodo.org/records/22668580/files/pseudobulk_se.h5ad?download=1"
SIZE=11092795685; N=8; PART=$(( (SIZE + N - 1) / N ))
mkdir -p data/raw/zenodo/parts
( curl -sSL --retry 20 --retry-all-errors --retry-delay 15 -C - -o data/raw/genome/GRCh38.primary_assembly.genome.fa.gz \
   "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/GRCh38.primary_assembly.genome.fa.gz"; echo "[$(date +%T)] FASTA exit $?" ) &
for i in $(seq 0 $((N-1))); do
  s=$(( i * PART )); e=$(( s + PART - 1 )); [ $e -ge $SIZE ] && e=$(( SIZE - 1 ))
  ( f=data/raw/zenodo/parts/p$i; want=$(( e - s + 1 ))
    for try in $(seq 1 30); do
      have=$(stat -c %s $f 2>/dev/null || echo 0); [ "$have" -ge "$want" ] && break
      curl -sSL -r $(( s + have ))-$e "$URL" >> $f
    done; echo "[$(date +%T)] part $i $(stat -c %s $f)/$want" ) &
done
wait
cat $(for i in $(seq 0 $((N-1))); do echo data/raw/zenodo/parts/p$i; done) > data/raw/zenodo/pseudobulk_se.h5ad
echo "[$(date +%T)] size $(stat -c %s data/raw/zenodo/pseudobulk_se.h5ad) md5 $(md5sum data/raw/zenodo/pseudobulk_se.h5ad | cut -c1-32) expected d297ab3e1453c308406c767cb30353de"
echo DONE
