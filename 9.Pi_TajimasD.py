#!/usr/bin/env python3

import os
import sys
import time
import numpy as np
import math
import pandas as pd
from Bio import AlignIO
from collections import defaultdict

# 尝试加载进度条
try:
    from tqdm import tqdm
except ImportError:
    def tqdm(iterable, **kwargs): return iterable

BASE_DIR = os.environ.get("BASE_DIR", "/filer-5/agruppen/PBP/tan")

# ================= 配置路径 =================
INPUT_DIR = BASE_DIR + '/poaceae_database_ensemble/hmm/hmm_panbarley/aligned/cds'
OUTPUT_FILE = 'gene_evolution_stats_classified.csv'

# 分类标准（用于识别文件名中的标签）
REGION_TYPES = {'East_Asia', 'Europe', 'West_Asia', 'Others'}
DOMESTICATION_TYPES = {'Wild', 'Landrace', 'Cultivar'}

def log_info(msg):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] [INFO] {msg}")

def calculate_tajima_d(alignment):
    """计算 Pi, Theta_w 和 Tajima's D"""
    arr = np.array([list(rec.seq) for rec in alignment])
    n_seqs, length = arr.shape

    if n_seqs < 4:  # Tajima's D 在小样本下极不稳定，建议 n >= 4
        return 0.0, 0.0, 0.0, n_seqs

    segregating_sites = 0 
    pi_total = 0.0
    valid_sites = 0

    for i in range(length):
        col = arr[:, i]
        # 过滤 Gap 和模糊碱基
        col = col[(col != '-') & (col != 'N') & (col != 'n')]
        
        n_valid = len(col)
        if n_valid < 2: continue
        
        valid_sites += 1
        unique, counts = np.unique(col, return_counts=True)
        
        if len(unique) > 1:
            segregating_sites += 1
            # Pi 公式修正: (n/(n-1)) * (1 - sum(p^2))
            # 这里的 n/(n-1) 是为了校正偏差
            freqs = counts / n_valid
            pi_site = (n_valid / (n_valid - 1)) * (1.0 - np.sum(freqs**2))
            pi_total += pi_site

    # Pi 是平均每个位点核苷酸差异
    pi = pi_total / valid_sites if valid_sites > 0 else 0
    
    # Theta_w 是基于总多态位点数
    a1 = sum(1.0/i for i in range(1, n_seqs))
    theta_w_raw = segregating_sites / a1
    # 标准化 Theta_w (除以有效长度)
    theta_w = theta_w_raw / valid_sites if valid_sites > 0 else 0

    # Tajima's D 计算 (使用原始 S 计算)
    S = segregating_sites
    if S == 0:
        return pi, theta_w, 0.0, n_seqs

    a2 = sum(1.0/(i**2) for i in range(1, n_seqs))
    b1 = (n_seqs + 1) / (3.0 * (n_seqs - 1))
    b2 = 2.0 * (n_seqs**2 + n_seqs + 3) / (9.0 * n_seqs * (n_seqs - 1))
    c1 = b1 - (1.0/a1)
    c2 = b2 - (n_seqs + 2)/(a1 * n_seqs) + a2/(a1**2)
    e1 = c1 / a1
    e2 = c2 / (a1**2 + a2)

    variance = (e1 * S) + (e2 * S * (S - 1))
    # 注意：Tajima's D 是基于 (Pi_total - Theta_w_raw) 计算，不除以长度
    d = (pi_total - theta_w_raw) / math.sqrt(variance) if variance > 0 else 0.0

    return pi, theta_w, d, n_seqs

# ================= 1. 执行分析 =================
log_info(f"开始分析目录: {INPUT_DIR}")
results = []

files = [f for f in os.listdir(INPUT_DIR) if f.endswith('.aln.fa')]

for filename in tqdm(files, desc="Calculating stats"):
    # 提取 OG 名和分类名
    # 假设文件名: OG0000000_East_Asia.codon.aln.fa
    parts = filename.split('_', 1)
    og_name = parts[0]
    category_part = parts[1].split('.')[0] # 得到 East_Asia 或 Cultivar

    # 确定属于哪种分类范畴
    category_group = "Unknown"
    if category_part in REGION_TYPES:
        category_group = "Region"
    elif category_part in DOMESTICATION_TYPES:
        category_group = "Domestication"

    file_path = os.path.join(INPUT_DIR, filename)
    
    try:
        alignment = AlignIO.read(file_path, "fasta")
        pi, tw, d, n = calculate_tajima_d(alignment)
        
        results.append({
            'OG': og_name,
            'Category_Group': category_group,
            'Category_Name': category_part,
            'Num_Seqs': n,
            'Pi': round(pi, 6),
            'Theta_w': round(tw, 6),
            'Tajima_D': round(d, 4)
        })
    except Exception as e:
        print(f"\n[ERROR] {filename}: {e}")

# ================= 2. 保存与汇总 =================
if results:
    df = pd.DataFrame(results)
    # 按 OG 和分类排序
    df = df.sort_values(['OG', 'Category_Group', 'Category_Name'])
    df.to_csv(OUTPUT_FILE, index=False)
    log_info(f"分析完成！结果保存至: {OUTPUT_FILE}")
    
    # 打印简单的统计摘要
    print("\n--- Summary by Category ---")
    print(df.groupby('Category_Name')[['Pi', 'Tajima_D']].mean())
else:
    log_info("未发现有效数据。")
