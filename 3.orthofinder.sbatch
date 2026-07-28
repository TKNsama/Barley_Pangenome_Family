#!/bin/bash
 
#SBATCH --job-name=orthofinder                                 # Job name, will show up in squeue output
#SBATCH --auks=yes                                      # use Kerberos
#SBATCH --partition=cpu                                 # possible values: cpu, gpu
#SBATCH --ntasks=1                                      # Number of tasks (default=1)
#SBATCH --cpus-per-task=12                               # number of cpus for this task (default=1)
#SBATCH --mem=100G                                       # size of memory (default 10G in cpu and gpu)
#SBATCH --nodes=1                                       # Ensure that all cores are on one machine
#SBATCH --output=job_%j.out                             # File to which standard out will be written
#SBATCH --error=job_%j.err                              # File to which standard err will be written
#SBATCH --mail-type=END                                 # Type of email notification- BEGIN,END,FAIL,ALL
#SBATCH --mail-user=tan@ipk-gatersleben.de  # Email to which notifications will be sent

# === Configuration ===
BASE_DIR="${BASE_DIR:-/filer-5/agruppen/PBP/tan}"

# 加载模块
module load python/3.9.10
module load orthofinder

# --- 路径配置 ---
# 刚刚脚本生成的物种 fasta 根目录
source_dir="$BASE_DIR/poaceae_database_ensemble/hmm/hmm_panbarley/hmmer_seq"
# OrthoFinder 的输入运行目录（用于存放软链接）
run_dir="$BASE_DIR/poaceae_database_ensemble/hmm/hmm_panbarley/orthofinder"

# 1. 准备输入文件夹
echo "正在准备软链接到: $run_dir"
mkdir -p "$run_dir"
rm -f "$run_dir"/*.fasta  # 清理旧的链接，防止干扰

# 2. 批量创建软链接
# 遍历每个物种文件夹下的 pep 文件
find "$source_dir" -name "*.pep.fasta" | while read -r pep_path; do
    # 提取文件名
    file_name=$(basename "$pep_path")
    # 创建软链接：ln -s 原路径 目标路径
    ln -s "$pep_path" "$run_dir/$file_name"
done

echo "软链接创建完成，共 $(ls "$run_dir" | wc -l) 个物种。"

# 3. 运行 Orthofinder
# -f : 指定输入文件夹
# -t : 指定 CPU 核心数 (与 SBATCH 对应)
# -M : 默认使用 msa 模式（如果需要构建物种树建议加上，或者根据需要调整）
orthofinder -f "$run_dir" -t 12

echo "OrthoFinder 任务结束。"
