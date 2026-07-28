#!/bin/bash
#SBATCH --job-name=WRKY_HMM_Search
#SBATCH --auks=yes
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=30G
#SBATCH --nodes=1
#SBATCH --output=hmm_search_%j.out
#SBATCH --error=hmm_search_%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=tan@ipk-gatersleben.de

module load hmmer

# === Configuration ===
BASE_DIR="${BASE_DIR:-/filer-5/agruppen/PBP/tan}"

# --- 配置路径 ---
# 你的根目录
base_dir="$BASE_DIR/poaceae_database_ensemble/db/panBarley"
# WRKY 的 HMM 模型文件路径 (请确认该文件已下载)
hmm_model="$BASE_DIR/poaceae_database_ensemble/hmm/PF03106.hmm"
# 结果存放的根目录
output_root="$BASE_DIR/poaceae_database_ensemble/hmm/hmm_panbarley/hmm_res"

# 创建结果根目录
mkdir -p "$output_root"

# --- 核心循环 ---
# 使用 find 查找所有 pep 文件夹下的 .pep.all.fa 文件
find "$base_dir" -name "*.pep.all.fa" | while read -r pep_file; do
    
    # 提取物种名称（假设目录结构为 base_dir/species_name/pep/file.fa）
    # 通过路径切割提取出中间的物种名，方便分类存放结果
    species_name=$(echo "$pep_file" | awk -F'/' '{print $(NF-2)}')
    
    # 为每个物种创建对应的结果文件夹
    species_out_dir="${output_root}/${species_name}"
    mkdir -p "$species_out_dir"
    
    # 定义输出文件名
    output_tbl="${species_out_dir}/${species_name}.domtblout"
    
    echo "Processing $species_name ..."
    
    # 运行 hmmsearch
    # --cut_tc: 使用 Pfam 推荐阈值
    # --domtblout: 输出详细结构域信息，方便后续分析
    # --cpu 4: 与 sbatch 的 cpus-per-task 对应
    hmmsearch --cpu 4 --cut_tc --domtblout "$output_tbl" "$hmm_model" "$pep_file" > "${species_out_dir}/${species_name}.log"
    
done

echo "所有物种的 HMM 搜索已完成，结果存放在 $output_root"

cat ${output_root}/*/*domtblout > ${output_root}/all.hmmer.domtblout

