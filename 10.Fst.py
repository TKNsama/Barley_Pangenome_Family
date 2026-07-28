#!/usr/bin/env python3

import os
import sys
import time
import numpy as np
import pandas as pd
from Bio import AlignIO
from itertools import combinations
from collections import defaultdict

# 尝试加载进度条库，若无则定义简单占位符
try:
    from tqdm import tqdm
except ImportError:
    def tqdm(iterable, **kwargs): return iterable

BASE_DIR = os.environ.get("BASE_DIR", "/filer-5/agruppen/PBP/tan")

# ================= 配置路径 =================
INPUT_DIR = BASE_DIR + '/poaceae_database_ensemble/hmm/hmm_panbarley/aligned/cds'
OUTPUT_FILE = 'fst_split_analysis.csv'

# 定义分类标准
REGION_TYPES = {'East_Asia', 'Europe', 'West_Asia', 'Others'}
DOMESTICATION_TYPES = {'Wild', 'Landrace', 'Cultivar'}

def log_info(msg):
    """打印带时间戳的确认信息"""
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] [INFO] {msg}")

def calculate_fst_pairwise(align1, align2):
    """计算两个比对对象之间的 Fst (Hudson 方法)"""
    m1 = np.array([list(rec.seq) for rec in align1])
    m2 = np.array([list(rec.seq) for rec in align2])
    
    # 对齐检查：虽然理论上 CDS 对齐长度应一致，但防御性编程必不可少
    length = min(m1.shape[1], m2.shape[1])

    fst_vals = []
    for col in range(length):
        c1 = m1[:, col]; c1 = c1[(c1 != '-') & (c1 != 'N') & (c1 != 'n')]
        c2 = m2[:, col]; c2 = c2[(c2 != '-') & (c2 != 'N') & (c2 != 'n')]
        
        # 必须两个群体在该位点都有足够的样本
        if len(c1) < 2 or len(c2) < 2: continue

        def get_het(data):
            _, counts = np.unique(data, return_counts=True)
            freqs = counts / len(data)
            return 1 - np.sum(freqs**2)

        hs = (get_het(c1) + get_het(c2)) / 2
        combined = np.concatenate([c1, c2])
        ht = get_het(combined)

        # 仅当位点存在多态性（HT > 0）时计算
        if ht > 0: 
            fst_vals.append(1 - (hs / ht))
            
    return np.mean(fst_vals) if fst_vals else 0.0

# ================= 1. 数据扫描与归类 =================
log_info(f"开始扫描目录: {INPUT_DIR}")
data = defaultdict(lambda: defaultdict(list))
file_count = 0

for f in os.listdir(INPUT_DIR):
    if f.endswith('.aln.fa'):
        parts = f.split('_', 1)
        if len(parts) < 2: continue
        
        og_name = parts[0]
        type_name = f.split('_', 1)[1].split('.')[0] # 提取如 East_Asia

        if type_name in REGION_TYPES:
            data[og_name]['Region'].append((type_name, f))
            file_count += 1
        elif type_name in DOMESTICATION_TYPES:
            data[og_name]['Domestication'].append((type_name, f))
            file_count += 1

log_info(f"扫描完成。识别到 {len(data)} 个 Orthogroups，共 {file_count} 个分类文件。")

# ================= 2. 计算 Fst =================
results = []
log_info("开始计算两两群体间的 Fst...")

# 遍历所有 Orthogroups 增加进度条
for og, categories in tqdm(data.items(), desc="Processing OGs"):
    for cat_name, files in categories.items():
        if len(files) < 2:
            continue

        # 两两比较
        for (name1, file1), (name2, file2) in combinations(files, 2):
            try:
                # 读取文件
                p1 = os.path.join(INPUT_DIR, file1)
                p2 = os.path.join(INPUT_DIR, file2)
                
                # 跳过空文件
                if os.path.getsize(p1) == 0 or os.path.getsize(p2) == 0:
                    continue

                aln1 = AlignIO.read(p1, "fasta")
                aln2 = AlignIO.read(p2, "fasta")

                fst_val = calculate_fst_pairwise(aln1, aln2)
                
                results.append({
                    'OG': og,
                    'Category': cat_name,
                    'Pop1': name1,
                    'Pop2': name2,
                    'Fst': round(fst_val, 6)
                })
                
            except Exception as e:
                # 记录具体是哪个 OG 出错
                print(f"\n[ERROR] Fail at {og} between {name1} and {name2}: {str(e)}")

# ================= 3. 保存结果 =================
if results:
    log_info(f"计算完成，正在整理数据并保存至 {OUTPUT_FILE}...")
    df = pd.DataFrame(results)
    df.to_csv(OUTPUT_FILE, index=False)
    log_info(f"成功！共处理 {len(df)} 组两两比较。")
else:
    log_info("警告：未生成任何结果，请检查输入文件名格式是否正确。")
