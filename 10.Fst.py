#!/usr/bin/env python3

import os
import numpy as np
import pandas as pd
from Bio import AlignIO
from itertools import combinations
from collections import defaultdict

# 路径配置
INPUT_DIR = '/filer-5/agruppen/PBP/tan/poaceae_database_ensemble/hmm/hmm_panbarley/aligned/cds'
OUTPUT_FILE = 'fst_split_analysis.csv'

# 定义分类标准
REGION_TYPES = {'East_Asia', 'Europe', 'West_Asia'}
DOMESTICATION_TYPES = {'Wild', 'Landrace', 'Cultivar', 'Others'}

def calculate_fst_pairwise(align1, align2):
    """计算两个比对对象之间的 Fst (Hudson 方法)"""
    m1 = np.array([list(rec.seq) for rec in align1])
    m2 = np.array([list(rec.seq) for rec in align2])
    length = min(m1.shape[1], m2.shape[1])
    
    fst_vals = []
    for col in range(length):
        c1 = m1[:, col]; c1 = c1[c1 != '-']
        c2 = m2[:, col]; c2 = c2[c2 != '-']
        if len(c1) < 2 or len(c2) < 2: continue
        
        def get_het(data):
            _, counts = np.unique(data, return_counts=True)
            return 1 - np.sum((counts/len(data))**2)
        
        hs = (get_het(c1) + get_het(c2)) / 2
        combined = np.concatenate([c1, c2])
        ht = get_het(combined)
        
        if ht > 0: fst_vals.append(1 - (hs / ht))
    return np.mean(fst_vals) if fst_vals else 0.0

# 1. 数据归类
# 结构: data[og][category_name][type_name] = file_path
data = defaultdict(lambda: defaultdict(list))

for f in os.listdir(INPUT_DIR):
    if f.endswith('.aln.fa'):
        parts = f.split('_', 1)
        og_name = parts[0]
        type_name = parts[1].split('.')[0]
        
        if type_name in REGION_TYPES:
            data[og_name]['Region'].append((type_name, f))
        elif type_name in DOMESTICATION_TYPES:
            data[og_name]['Domestication'].append((type_name, f))

# 2. 计算并输出
results = []
for og, categories in data.items():
    for cat_name, files in categories.items():
        if len(files) < 2: continue
        
        # 只在同一个分类下进行两两比较
        for (name1, file1), (name2, file2) in combinations(files, 2):
            try:
                aln1 = AlignIO.read(os.path.join(INPUT_DIR, file1), "fasta")
                aln2 = AlignIO.read(os.path.join(INPUT_DIR, file2), "fasta")
                
                fst_val = calculate_fst_pairwise(aln1, aln2)
                results.append([og, cat_name, name1, name2, fst_val])
            except Exception as e:
                print(f"[ERROR] {og} {cat_name}: {e}")

# 3. 保存结果
pd.DataFrame(results, columns=['OG', 'Category', 'Pop1', 'Pop2', 'Fst']).to_csv(OUTPUT_FILE, index=False)
print(f"分析完成！结果已按地域/驯化分类保存至 {OUTPUT_FILE}")
