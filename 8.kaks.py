#!/usr/bin/env python3

import os
from itertools import combinations
from Bio import SeqIO
import subprocess
import tempfile

BASE_DIR = os.environ.get("BASE_DIR", "/filer-5/agruppen/PBP/tan")

# 1. 定义输入和输出路径
input_dir = BASE_DIR + '/poaceae_database_ensemble/hmm/hmm_panbarley/aligned/cds'
output_dir = 'kaks'  # 这里会在当前运行目录下创建一个名为 kaks 的文件夹

# 2. 如果输出文件夹不存在，自动创建它
os.makedirs(output_dir, exist_ok=True)

# 遍历输入目录
for fa in [f for f in os.listdir(input_dir) if f.endswith('.fa')]:
    # 构造完整输入路径
    fa_path = os.path.join(input_dir, fa)
    
    records = list(SeqIO.parse(fa_path, "fasta"))
    if len(records) < 2:
        print(f"[SKIP] {fa}: less than 2 sequences")
        continue

    # 3. 构造完整输出路径 (存入 kaks 文件夹)
    out_file = os.path.join(output_dir, fa + ".kaks")

    with open(out_file, "w") as out:
        out.write("Seq1\tSeq2\tKa\tKs\tKa/Ks\n")

        for r1, r2 in combinations(records, 2):
            # 临时 pairwise fasta
            with tempfile.NamedTemporaryFile(mode="w", delete=False) as tf:
                SeqIO.write([r1, r2], tf, "fasta")
                pair_fa = tf.name

            # 临时 KaKs 输出
            tmp_out = tempfile.NamedTemporaryFile(delete=False).name

            try:
                subprocess.run(
                    ["KaKs_Calculator", "-i", pair_fa, "-o", tmp_out, "-m", "YN"],
                    text=True,
                    capture_output=True,
                    check=True
                )

                # 读取结果第二行
                with open(tmp_out) as f:
                    lines = f.readlines()
                    if len(lines) >= 2:
                        fields = lines[1].strip().split()
                        out.write(
                            f"{fields[0]}\t{fields[1]}\t"
                            f"{fields[2]}\t{fields[3]}\t{fields[4]}\n"
                        )
            except Exception:
                pass

            os.remove(pair_fa)
            os.remove(tmp_out)

    print(f"[DONE] {fa} → {out_file}")
