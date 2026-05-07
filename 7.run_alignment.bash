#!/bin/bash

#SBATCH --job-name=fasttree
#SBATCH --auks=yes                                      # use Kerberos
#SBATCH --partition=cpu                                 # possible values: cpu, gpu
#SBATCH --ntasks=1                                      # Number of tasks (default=1)
#SBATCH --cpus-per-task=16                               # number of cpus for this task (default=1)
#SBATCH --mem=50G                                       # size of memory (default 10G in cpu and gpu)
#SBATCH --nodes=1                                       # Ensure that all cores are on one machine
#SBATCH --output=job_%j.out                             # File to which standard out will be written
#SBATCH --error=job_%j.err                              # File to which standard err will be written
#SBATCH --mail-type=END                                 # Type of email notification- BEGIN,END,FAIL,ALL
#SBATCH --mail-user=tan@ipk-gatersleben.de  # Email to which notifications will be sent 
set -euo pipefail

module load mafft

PEP_DIR="clean_pep_seq"
CDS_DIR="clean_cds_seq"

OUT_PEP="aligned/pep"
OUT_CDS="aligned/cds"
LOG="aligned/alignment.log"

mkdir -p "$OUT_PEP" "$OUT_CDS"
echo "Start alignment: $(date)" > "$LOG"

for pep in ${PEP_DIR}/*.fa; do
    og=$(basename "$pep" .cds.fa)
    cds=${CDS_DIR}/${og}.cds.fa
    echo "Processing $og" | tee -a "$LOG"

    # ---------- 检查 CDS 是否存在 ----------
    if [[ ! -f "$cds" ]]; then
        echo "  [SKIP] CDS not found: $cds" | tee -a "$LOG"
        continue
    fi

    # ---------- 序列数检查 ----------
    n_pep=$(grep -c "^>" "$pep")
    n_cds=$(grep -c "^>" "$cds")

    if [[ "$n_pep" -lt 2 ]]; then
        echo "  [SKIP] <2 sequences in $pep" | tee -a "$LOG"
        continue
    fi

    if [[ "$n_pep" -ne "$n_cds" ]]; then
        echo "  [WARN] pep ($n_pep) != cds ($n_cds)" | tee -a "$LOG"
    fi

    # ---------- 1. MAFFT 蛋白比对 ----------
    pep_aln="${OUT_PEP}/${og}.aln.fa"
    mafft --auto "$pep" > "$pep_aln"

    # ---------- 2. pal2nal 生成 codon alignment ----------
    cds_aln="${OUT_CDS}/${og}.codon.aln.fa"
    pal2nal.pl "$pep_aln" "$cds" -output fasta > "$cds_aln"

    # ---------- 简单质量控制 ----------
    bad=$(grep -v "^>" "$cds_aln" | awk '{ if (length($0)%3!=0) print }' | wc -l)
    if [[ "$bad" -gt 0 ]]; then
        echo "  [WARN] frame issue detected in $og" | tee -a "$LOG"
    else
        echo "  [OK] alignment done for $og" | tee -a "$LOG"
    fi

done

echo "All done: $(date)" | tee -a "$LOG"

