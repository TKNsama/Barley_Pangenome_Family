#!/bin/bash
#SBATCH --job-name=Ext_WRKY_Both
#SBATCH --auks=yes
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --output=extract_both_%j.out
#SBATCH --error=extract_both_%j.err

# === Configuration ===
BASE_DIR="${BASE_DIR:-/filer-5/agruppen/PBP/tan}"

module load seqkit

# --- 路径配置 ---
hmm_results="$BASE_DIR/poaceae_database_ensemble/hmm/hmm_panbarley/hmm_res/all.hmmer.domtblout"
base_dir="$BASE_DIR/poaceae_database_ensemble/db/panBarley"
output_dir="$BASE_DIR/poaceae_database_ensemble/hmm/hmm_panbarley/hmmer_seq"

mkdir -p "$output_dir"

# --- 第一步：ID 提取 (去重) ---
# --- 第一步：提取、去后缀、去重、统一加 .1 ---
echo "正在从 HMMER 结果中提取并标准化 ID..."
hits_list="$output_dir/hits_all.list"

grep -v '^#' "$hmm_results" | awk '{print $1}' | \
sed -E 's/\.[0-9]+$//' | \
sort -u | \
sed 's/$/.1/' > "$hits_list"

echo "总计标准化后的候选 ID 数量: $(wc -l < "$hits_list")"

# --- 第二步：遍历并同步提取 PEP 和 CDS ---
find "$base_dir" -name "*.pep.all.fa" | while read -r pep_file; do
    
    # 提取物种名
    species=$(echo "$pep_file" | awk -F'/' '{print $(NF-2)}')
    
    # 定义对应的 CDS 文件路径 (假设 cds 和 pep 同级目录，路径中 /pep/ 换成 /cds/)
    # 如果你的路径结构不同，请手动修改下方变量
    cds_file="${pep_file/\/pep\//\/cds\/}"
    cds_file="${cds_file/.pep.all.fa/.cds.all.fa}"
    
    # 检查 CDS 文件是否存在
    if [ ! -f "$cds_file" ]; then
        echo "  [警告] 未找到对应的 CDS 文件: $cds_file，跳过该物种提取。"
        continue
    fi

    # 创建每个物种的子目录
    species_out_dir="$output_dir/$species"
    mkdir -p "$species_out_dir/pep" "$species_out_dir/cds"
    
    out_pep="$species_out_dir/pep/${species}.pep.fasta"
    out_cds="$species_out_dir/cds/${species}.cds.fasta"
    
    # 提取 PEP 和 CDS
    # 注意：这里假设之前你已经完成了 ID 的标准化，因此 PEP 和 CDS 可以使用同一份 ID 列表提取
    seqkit grep -f "$hits_list" "$pep_file" > "$out_pep" 2>/dev/null
    seqkit grep -f "$hits_list" "$cds_file" > "$out_cds" 2>/dev/null
    
    # 如果没匹配到序列，清理掉空文件
    if [ ! -s "$out_pep" ]; then
        rm -f "$out_pep" "$out_cds"
    else
        count=$(grep -c ">" "$out_pep")
        echo "  [${species}] 提取成功: PEP(${count}条) | CDS($(grep -c ">" "$out_cds")条)"
    fi
done

echo "全部提取任务完成！结果已存至: $output_dir"
