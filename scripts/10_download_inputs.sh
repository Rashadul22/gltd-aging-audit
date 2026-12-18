#!/usr/bin/env bash
# Phase 3 inputs (protocol_v1 section 1). Resumable; logs to logs/10_download.log
set -u
cd "$(dirname "$0")/.."
dl() { echo "[$(date +%T)] start $2"; curl -sSL --retry 20 --retry-all-errors --retry-delay 15 -C - -o "$2" "$1"; echo "[$(date +%T)] exit $? $2 $(stat -c %s "$2" 2>/dev/null)"; }
dl "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_reads.gct.gz" data/raw/gtex/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_reads.gct.gz
dl "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/GRCh38.primary_assembly.genome.fa.gz" data/raw/genome/GRCh38.primary_assembly.genome.fa.gz
dl "https://zenodo.org/records/22668580/files/pseudobulk_se.h5ad?download=1" data/raw/zenodo/pseudobulk_se.h5ad
echo "[$(date +%T)] md5 $(md5sum data/raw/zenodo/pseudobulk_se.h5ad | cut -c1-32) expected d297ab3e1453c308406c767cb30353de"
echo DONE
