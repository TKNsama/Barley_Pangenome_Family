#!/bin/bash

mkdir -p clean_pep_seq
mkdir -p clean_cds_seq
mkdir -p tmp_split

for f in OG_cds/*.fa
do
    base=$(basename "$f")
    echo "Processing $base"

    pep_out="clean_pep_seq/$base"
    cds_out="clean_cds_seq/$base"

    # 清空输出文件
    > "$pep_out"
    > "$cds_out"

    # 将序列拆成单条处理
    seqkit split2 -s 1 -O tmp_split "$f" >/dev/null 2>&1

    # 用临时变量保存已写过的 ID
    declare -A seen_ids
    seen_ids=()

    for seq in tmp_split/*.fa
    do
        # 尝试翻译
        pep=$(seqkit translate "$seq" 2>/dev/null)

        # 如果翻译失败，pep 为空，直接跳过
        if [ -z "$pep" ]; then
            continue
        fi

        # 获取序列 ID（FASTA header 去掉 >）
        seq_id=$(head -n 1 "$seq" | sed 's/^>//')

        # 如果已经处理过这个 ID，就跳过
        if [[ -n "${seen_ids[$seq_id]}" ]]; then
            continue
        fi

        # 标记为已处理
        seen_ids[$seq_id]=1

        # 保留 CDS
        cat "$seq" >> "$cds_out"

        # 保留蛋白序列
        echo "$pep" >> "$pep_out"
    done

    # 清理临时文件
    rm -rf tmp_split/*
done


