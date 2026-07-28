import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import os

BASE_DIR = os.environ.get("BASE_DIR", "/filer-5/agruppen/PBP/tan")

# 1. 路径设置 (请根据你的实际路径调整)
og_path = BASE_DIR + "/poaceae_database_ensemble/hmm/hmm_panbarley/orthofinder_panbarley/OrthoFinder/Results_May06/Orthogroups/Orthogroups.tsv"
type_path = BASE_DIR + "/poaceae_database_ensemble/db/panBarley/panBarley_MCScanX.all.gene_type"

print("正在加载数据...")
df_type = pd.read_csv(type_path, sep='\t', names=['Gene', 'TypeName'])
df_og = pd.read_csv(og_path, sep='\t')

# 2. 解析 Orthogroups 并清洗物种名
print("解析并清洗物种名称...")
df_og_long = df_og.melt(id_vars='Orthogroup', var_name='Species', value_name='Gene')
df_og_long = df_og_long.dropna(subset=['Gene'])

# --- 关键步骤：清洗物种名 ---
# 去掉 "hordeum_vulgare_" 前缀和 ".pep" (以及后面可能存在的 .all.fa 等) 后缀
df_og_long['Species'] = df_og_long['Species'].str.replace('hordeum_vulgare_', '', regex=False)
df_og_long['Species'] = df_og_long['Species'].str.split('.pep').str[0]

# 拆分格内的多个基因并展开
df_og_long = df_og_long.assign(Gene=df_og_long['Gene'].str.split(', ')).explode('Gene')

# 合并复制类型
df_merged = pd.merge(df_og_long, df_type, on='Gene', how='inner')

# 3. 统计 Top 20 OG 的复制类型
print("正在统计 Top 20 Orthogroups...")
# 计算每个 OG 的总基因数并取前 20
top_20_og_list = df_merged.groupby('Orthogroup').size().nlargest(20).index
df_top20 = df_merged[df_merged['Orthogroup'].isin(top_20_og_list)]

# 生成统计矩阵 (OG x TypeName)
top20_stats = df_top20.groupby(['Orthogroup', 'TypeName']).size().unstack(fill_value=0)
# 按照总数排序以便绘图更美观
top20_stats['Total'] = top20_stats.sum(axis=1)
top20_stats = top20_stats.sort_values('Total', ascending=False).drop(columns='Total')

# 导出 Top 20 OG 的具体数值
top20_stats.to_csv("Top20_OG_Duplication_Types.csv")

# 4. 绘图 (科研风格)
sns.set_theme(style="ticks", font_scale=1.2)
colors = sns.color_palette("Set2")

# 创建包含两个子图的画布 (左侧物种分布，右侧 Top 20 OG)
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(16, 14))

# --- 图 1: 物种分布图 (清洗名后) ---
species_pct = df_merged.groupby(['Species', 'TypeName']).size().unstack(fill_value=0)
species_pct = species_pct.div(species_pct.sum(axis=1), axis=0) * 100
species_pct.plot(kind='bar', stacked=True, ax=ax1, color=colors, edgecolor='black', linewidth=0.5, width=0.8)
ax1.set_title("Gene Duplication Type Distribution by Species (Cleaned Names)", fontsize=16, fontweight='bold')
ax1.set_ylabel("Percentage (%)")
ax1.set_xlabel("") # 物种名多，不显示 X 轴标题更整洁
ax1.legend(title="Type", bbox_to_anchor=(1, 1))

# --- 图 2: Top 20 OG 组成图 ---
top20_stats.plot(kind='bar', stacked=True, ax=ax2, color=colors, edgecolor='black', linewidth=0.5, width=0.7)
ax2.set_title("Duplication Type Composition of Top 20 Largest Orthogroups", fontsize=16, fontweight='bold')
ax2.set_ylabel("Gene Count")
ax2.set_xlabel("Orthogroup ID")
ax2.legend(title="Type")

sns.despine()
plt.tight_layout()

# 5. 导出
plt.savefig("PanBarley_Duplication_Analysis.pdf", format='pdf')
plt.savefig("PanBarley_Duplication_Analysis.svg", format='svg')
print("分析完成！已生成 PDF/SVG 图表以及 Top20_OG_Duplication_Types.csv。")
