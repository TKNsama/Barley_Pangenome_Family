#!/usr/bin/env python3

import os
import numpy as np
from Bio import AlignIO
import math

def calculate_tajima_d(alignment):
    """计算 Pi, Theta_w 和 Tajima's D"""
    # 获取序列矩阵
    arr = np.array([list(rec.seq) for rec in alignment])
    n_seqs, length = arr.shape
    
    if n_seqs < 3:
        return 0.0, 0.0, 0.0  # Tajima's D 需要足够的序列

    # 1. 计算 Pi (成对差异)
    pi_sum = 0.0
    valid_cols = 0
    segregating_sites = 0 # S (多态位点数)

    for i in range(length):
        col = arr[:, i]
        col = col[col != '-']
        if len(col) < n_seqs: continue # 跳过有 Gap 的列，简化处理
        
        # 统计碱基频率
        unique, counts = np.unique(col, return_counts=True)
        if len(unique) > 1:
            segregating_sites += 1
            
            # Pi_col = 1 - sum(p^2)
            freqs = counts / len(col)
            pi_sum += (1.0 - np.sum(freqs**2))
            valid_cols += 1

    pi = pi_sum / valid_cols if valid_cols > 0 else 0
    theta_w = segregating_sites / sum(1.0/i for i in range(1, n_seqs))

    # 2. Tajima's D 计算
    # 相关系数 a1, a2
    a1 = sum(1.0/i for i in range(1, n_seqs))
    a2 = sum(1.0/(i**2) for i in range(1, n_seqs))
    
    b1 = (n_seqs + 1) / (3.0 * (n_seqs - 1))
    b2 = 2.0 * (n_seqs**2 + n_seqs + 3) / (9.0 * n_seqs * (n_seqs - 1))
    c1 = b1 - (1.0/a1)
    c2 = b2 - (n_seqs + 2)/(a1 * n_seqs) + a2/(a1**2)
    
    e1 = c1 / a1
    e2 = c2 / (a1**2 + a2)
    
    # D = (Pi - theta_w) / sqrt(Var)
    variance = (e1 * segregating_sites) + (e2 * segregating_sites * (segregating_sites - 1))
    
    if variance == 0:
        d = 0.0
    else:
        d = (pi - theta_w) / math.sqrt(variance)
        
    return pi, theta_w, d

# 运行逻辑
input_dir = '/filer-5/agruppen/PBP/tan/poaceae_database_ensemble/hmm/hmm_panbarley/aligned/cds'
output_file = 'gene_evolution_stats.csv'

with open(output_file, "w") as f:
    f.write("Gene_Family\tNum_Seqs\tPi\tTheta_w\tTajima_D\n")
    
    for filename in os.listdir(input_dir):
        if filename.endswith('.aln.fa'):
            file_path = os.path.join(input_dir, filename)
            try:
                alignment = AlignIO.read(file_path, "fasta")
                pi, tw, d = calculate_tajima_d(alignment)
                f.write(f"{filename}\t{len(alignment)}\t{pi:.6f}\t{tw:.6f}\t{d:.4f}\n")
                print(f"[DONE] {filename}: D={d:.4f}")
            except Exception as e:
                print(f"[ERROR] {filename}: {e}")


