#!/bin/bash

module load seqkit

# === Configuration ===
BASE_DIR="${BASE_DIR:-/filer-5/agruppen/PBP/tan}"

PEP_DIR="OG_aa"
CDS_ALL="/filer-5/user/tan/pangenome_barley_cds/BPGv2_all_76_genotypes_coding_sequences.fasta"
OUT_DIR="OG_cds"
LOG_DIR="log"

mkdir -p "$OUT_DIR" "$LOG_DIR"

echo -e "OG\tpep_n\tcds_n\tmissing_n" > "$LOG_DIR/summary.tsv"

for pep in "$PEP_DIR"/*.fa; do
    og=$(basename "$pep" .fa)
    echo "[INFO] Processing $og"

    tmp_ids=$(mktemp)
    tmp_found=$(mktemp)

    # 1. 提取 pep ID
    seqkit seq -n "$pep" | sort > "$tmp_ids"
    pep_n=$(wc -l < "$tmp_ids")

    # 2. 提取 CDS
    out_fa="$OUT_DIR/${og}.cds.fa"
    seqkit grep -f "$tmp_ids" "$CDS_ALL" > "$out_fa"

    if [[ -s "$out_fa" ]]; then
        seqkit seq -n "$out_fa" | sort > "$tmp_found"
        cds_n=$(wc -l < "$tmp_found")
    else
        cds_n=0
        > "$tmp_found"
    fi

    # 3. 找出缺失 ID
    missing_file="$OUT_DIR/${og}.missing_ids.txt"
    comm -23 "$tmp_ids" "$tmp_found" > "$missing_file"
    missing_n=$(wc -l < "$missing_file")

    # 4. 记录 summary
    echo -e "${og}\t${pep_n}\t${cds_n}\t${missing_n}" >> "$LOG_DIR/summary.tsv"

    # 5. 提示
    if [[ "$missing_n" -gt 0 ]]; then
        echo "  [WARN] $missing_n / $pep_n CDS missing → $missing_file"
    else
        echo "  [OK] All $pep_n sequences matched CDS"
        rm -f "$missing_file"
    fi

    rm -f "$tmp_ids" "$tmp_found"
done

echo "All OG CDS files extracted with summary."

