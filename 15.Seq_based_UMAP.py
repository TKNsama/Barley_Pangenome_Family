import os
import subprocess
import pandas as pd
import numpy as np
import umap
from Bio import SeqIO
from sklearn.cluster import KMeans
from sklearn.preprocessing import MinMaxScaler
import matplotlib.pyplot as plt
import seaborn as sns
from adjustText import adjust_text

BASE_DIR = os.environ.get("BASE_DIR", "/filer-5/agruppen/PBP/tan")

# ================= 1. 参数配置 =================
# 原始 OG 序列文件夹路径
OG_SEQ_DIR = BASE_DIR + "/poaceae_database_ensemble/hmm/hmm_panbarley/orthofinder_panbarley/OrthoFinder/Results_May06/Orthogroup_Sequences"
# 临时和输出文件名
REP_FASTA = "OG_representatives.fasta"
BLAST_OUT = "og_vs_og_blast.tsv"
RESULT_CSV = "OG_Clustering_Summary.csv"
PLOT_PDF = "OG_Similarity_UMAP.pdf"

# ================= 2. 提取代表序列 =================
def extract_reps(input_dir, output_fa):
    print(f"[*] 正在从 {input_dir} 提取代表序列...")
    reps = []
    for file in os.listdir(input_dir):
        if file.endswith((".fa", ".fasta")):
            file_path = os.path.join(input_dir, file)
            og_id = os.path.splitext(file)[0]
            try:
                record = next(SeqIO.parse(file_path, "fasta"))
                record.id = og_id
                record.description = ""
                reps.append(record)
            except StopIteration:
                continue
    SeqIO.write(reps, output_fa, "fasta")
    print(f"[+] 提取完成，共 {len(reps)} 条序列。")
    return len(reps)

# ================= 3. 执行 BLAST 比对 =================
def run_blast(query_fa):
    print("[*] 正在执行 BLAST 比对 (All-vs-all)...")
    # 建库
    subprocess.run(["makeblastdb", "-in", query_fa, "-dbtype", "prot", "-out", "temp_db"], 
                   check=True, stdout=subprocess.DEVNULL)
    # 比对
    blast_cmd = [
        "blastp", "-query", query_fa, "-db", "temp_db", 
        "-out", BLAST_OUT, "-outfmt", "6 qseqid sseqid bitscore"
    ]
    subprocess.run(blast_cmd, check=True)
    print(f"[+] BLAST 比对完成，结果保存至 {BLAST_OUT}")

# ================= 4. 降维与聚类分析 =================
def analyze_and_plot(blast_file):
    print("[*] 正在构建矩阵并进行机器学习分析...")
    df_hits = pd.read_csv(blast_file, sep='\t', names=['query', 'target', 'score'])
    
    # 构建透视矩阵
    matrix = df_hits.pivot_table(index='query', columns='target', values='score', fill_value=0)
    
    # 数据标准化 (Min-Max Scaling)
    scaler = MinMaxScaler()
    matrix_scaled = scaler.fit_transform(matrix)

    # UMAP 降维
    # 针对 70 条左右的小样本，调整参数以获得更好的分簇效果
    reducer = umap.UMAP(n_neighbors=10, min_dist=0.1, n_components=2, random_state=42)
    embedding = reducer.fit_transform(matrix_scaled)

    # K-means 聚类
    n_clusters = 5  # 可根据实际图表分布调整
    kmeans = KMeans(n_clusters=n_clusters, init='k-means++', n_init=10, random_state=42)
    clusters = kmeans.fit_predict(embedding)

    plt.figure(figsize=(12, 10))
    sns.set_theme(style="ticks")
    
    # 绘制散点图
    scatter = plt.scatter(embedding[:, 0], embedding[:, 1], 
                          c=clusters, cmap='Set2', s=120, 
                          alpha=0.8, edgecolor='black', linewidth=0.8)

    # --- 改进的标签标注部分 ---
    texts = []
    for i, txt in enumerate(matrix.index):
        # 创建文本对象
        t = plt.text(embedding[i, 0], embedding[i, 1], txt, fontsize=9)
        texts.append(t)

    # 核心步骤：自动调整位置
    # arrowprops 可以在文字和点之间画一条指引线
    print("[*] 正在优化标签排列以防重叠...")
    adjust_text(texts, 
            force_text=(0.15, 0.3), 
            force_points=(0.2, 0.5),
            
            # 2. 扩大搜索范围：expand_points/text 决定了它们“感觉”到拥挤的范围
            expand_points=(1.5, 1.5), 
            expand_text=(1.2, 1.2),
            
            # 4. 增加迭代次数：默认次数可能不够，增加到 200 确保收敛
            lim=200,
            only_move={'points':'y', 'texts':'xy'}, # 允许文字在XY轴移动
            arrowprops=dict(arrowstyle='->', color='grey', lw=0.5)) # 添加指引线
    # -----------------------

    plt.title('UMAP Projection & K-means Clustering of Orthogroups', fontsize=14, fontweight='bold')
    plt.xlabel('UMAP Dimension 1')
    plt.ylabel('UMAP Dimension 2')
    plt.colorbar(scatter, label='Cluster ID')
    sns.despine()

    plt.tight_layout()
    plt.savefig(PLOT_PDF, format='pdf', dpi=300)
    plt.savefig(PLOT_PDF.replace(".pdf", ".svg"), format='svg')
    
    # 保存结果
    result_df = pd.DataFrame({
        'Orthogroup': matrix.index,
        'Cluster': clusters,
        'UMAP1': embedding[:, 0],
        'UMAP2': embedding[:, 1]
    })
    result_df.to_csv(RESULT_CSV, index=False)
    print(f"[+] 分析完成！图表已保存，分类详情见 {RESULT_CSV}")

# ================= 5. 主程序运行 =================
if __name__ == "__main__":
    # 检查 BLAST 环境
    try:
        subprocess.run(["blastp", "-version"], check=True, stdout=subprocess.DEVNULL)
    except:
        print("[-] 错误：未找到 BLAST+ 环境，请确保 blastp 已加入 PATH。")
        exit(1)

    count = extract_reps(OG_SEQ_DIR, REP_FASTA)
    if count > 0:
        run_blast(REP_FASTA)
        analyze_and_plot(BLAST_OUT)
        
        # 清理临时文件
        for ext in ['.pdb', '.phr', '.pin', '.pjs', '.pot', '.psq', '.ptf', '.pto']:
            tmp_file = "temp_db" + ext
            if os.path.exists(tmp_file): os.remove(tmp_file)
        print("[*] 临时文件已清理。")
    else:
        print("[-] 未发现有效的 OG 序列文件。")
