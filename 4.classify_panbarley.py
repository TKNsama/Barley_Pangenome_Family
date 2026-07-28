import os
import glob
from Bio import SeqIO

BASE_DIR = os.environ.get("BASE_DIR", "/filer-5/agruppen/PBP/tan")

# --- 配置部分 ---
SAMPLE_INFO = BASE_DIR + "/poaceae_database_ensemble/hmm/sample_info.txt"  # 你的分类表格
INPUT_DIR = BASE_DIR + "/poaceae_database_ensemble/hmm/hmm_panbarley/orthofinder_panbarley/OrthoFinder/Results_May06/Orthogroup_Sequences"
OUTPUT_DIR = BASE_DIR + "/poaceae_database_ensemble/hmm/hmm_panbarley/OG_aa"     # 输出文件夹

# 创建输出目录
if not os.path.exists(OUTPUT_DIR):
    os.makedirs(OUTPUT_DIR)

# 1. 构建映射字典
# 格式: { 'GENOTYPE': {'Region': 'Europe', 'Type': 'Cultivar'} }
mapping = {}
with open(SAMPLE_INFO, 'r') as f:
    header = f.readline() # 跳过表头
    for line in f:
        cols = line.strip().split('\t')
        if len(cols) < 4: continue
        gid, region, country, gtype = cols[0], cols[1], cols[2], cols[3]
        # 统一替换空格为下划线，防止文件名出错
        mapping[gid.upper()] = {
            'Region': region.replace(" ", "_"),
            'Type': gtype.replace(" ", "_")
        }

# 2. 处理每个 OG 文件
og_files = glob.glob(os.path.join(INPUT_DIR, "OG*.fa"))

for fasta in og_files:
    og_name = os.path.basename(fasta).replace(".fa", "")
    print(f"Processing {og_name}...")
    
    # 用来存放分类后的序列容器
    # categories = { 'Europe': [seq1, seq2], 'Wild': [seq1] ... }
    classed_seqs = {}

    for record in SeqIO.parse(fasta, "fasta"):
        gene_id = record.id.upper()
        
        # 寻找该基因属于哪个 Genotype
        # 逻辑：检查 mapping 中的 ID 是否出现在基因名中
        matched_info = None
        for gid, info in mapping.items():
            if gid in gene_id:
                matched_info = info
                break
        
        if matched_info:
            # 提取 Region 和 Type 分类
            r_cat = matched_info['Region']
            t_cat = matched_info['Type']
            
            # 分配到对应的列表
            for cat in [r_cat, t_cat]:
                if cat not in classed_seqs:
                    classed_seqs[cat] = []
                classed_seqs[cat].append(record)
    
    # 3. 写入新文件
    for cat_name, seqs in classed_seqs.items():
        if seqs:
            out_name = f"{og_name}_{cat_name}.fa"
            out_path = os.path.join(OUTPUT_DIR, out_name)
            SeqIO.write(seqs, out_path, "fasta")

print("\n分类完成！所有文件已存入 " + OUTPUT_DIR)


