library(dplyr)
library(tidyr)
library(ggplot2)
library(ggsci)
library(cowplot)
library(ComplexHeatmap)
library(circlize)
library(grid)

BASE_DIR <- Sys.getenv("BASE_DIR", unset = "/filer-5/agruppen/PBP/tan")

# ================= 1. 数据读取 =================
file_path <- file.path(BASE_DIR, "poaceae_database_ensemble/hmm/hmm_panbarley/orthofinder_panbarley/OrthoFinder/Results_May06/Orthogroups/Orthogroups.GeneCount.tsv")
df_raw <- read.csv(file_path, sep="\t", row.names=1)

# 1.1 剔除 Total 列
if("Total" %in% colnames(df_raw)) { df_raw <- df_raw[, -ncol(df_raw)] }

# 1.2 重命名列名 (核心逻辑)
# 步骤：先处理 Morex 特例，再去掉前缀后缀，最后首字母大写
clean_names <- colnames(df_raw) %>%
  gsub("hordeum_vulgare$", "Morex", .) %>%              # 特殊处理 Morex
  gsub("hordeum_vulgare_", "", .) %>%                  # 去掉前缀
  gsub("\\.pep$", "", .)                               # 去掉后缀

# 首字母大写函数
firstup <- function(x) {
  substr(x, 1, 1) <- toupper(substr(x, 1, 1))
  return(x)
}
colnames(df_raw) <- sapply(clean_names, firstup)
# 转换与分类
pa_matrix <- df_raw
pa_matrix[pa_matrix > 0] <- 1
n_samples <- ncol(pa_matrix)

og_stats <- data.frame(OG = rownames(pa_matrix), Occurrence = rowSums(pa_matrix))

# 稳健分类逻辑：只根据实际情况划分 Core 和 Shell
og_classified <- og_stats %>%
  mutate(Category = case_when(
    Occurrence >= (n_samples * 0.95) ~ "Core",
    TRUE ~ "Shell" # 既然没有 Cloud，剩下的全部归为 Shell
  )) %>%
  mutate(Category = factor(Category, levels = c("Core", "Shell")))

# ================= 2. 稳健抽样 =================
set.seed(123)
# 动态检测存在的类别并抽样
sampled_og_list <- og_classified

# 提取矩阵并截断值
mat_plot <- as.matrix(df_raw[sampled_og_list$OG, ])
mat_plot[mat_plot > 5] <- 5

# 严格匹配注释顺序
og_anno_sub <- sampled_og_list[match(rownames(mat_plot), sampled_og_list$OG), ]

# ================= 3. ComplexHeatmap 配置 =================
# 定义配色（移除 Cloud）
my_cols <- c("Core" = "#E64B35FF", "Shell" = "#4DBBD5FF")
col_fun = colorRamp2(c(0, 1, 5), c("white", "#fee0d2", "#de2d26"))

right_anno <- rowAnnotation(
  Category = og_anno_sub$Category,
  Avg_Count = anno_barplot(rowMeans(mat_plot), gp = gpar(fill = "#E64B35FF"), width = unit(1.2, "cm")),
  col = list(Category = my_cols),
  show_annotation_name = TRUE
)

top_anno <- HeatmapAnnotation(
  Sample_Avg = anno_barplot(colMeans(df_raw), gp = gpar(fill = "#3C5488FF"), height = unit(1.2, "cm")),
  show_annotation_name = TRUE
)

ht <- Heatmap(mat_plot, 
        name = "Count", 
        col = col_fun,
        cluster_rows = TRUE, 
        cluster_columns = TRUE,
        row_split = og_anno_sub$Category, 
        row_gap = unit(2, "mm"),
        top_annotation = top_anno, 
        right_annotation = right_anno,
        column_names_gp = gpar(fontsize = 7),
        row_names_side = "left",
        row_names_gp = gpar(fontsize = 5),
        column_title = "Pan-genome Heatmap (Core & Shell OGs Only)")

# ================= 4. 稳健拼图与输出 =================
# A. 顶部统计图
summary_table <- og_classified %>% 
  group_by(Category) %>% 
  summarise(Count = n()) %>%
  mutate(Label = paste0(Category, "\n", round(Count/sum(Count)*100, 1), "%"))

p_dist <- ggplot(og_classified, aes(x = Occurrence, fill = Category)) +
  geom_histogram(binwidth = 1, color = "white") + 
  scale_fill_manual(values = my_cols) +
  theme_minimal_grid() +
  theme(legend.position = "none") + 
  labs(title = "A. Frequency Distribution", x = "Samples", y = "OG Count")

p_pie <- ggplot(summary_table, aes(x = "", y = Count, fill = Category)) +
  geom_bar(stat = "identity", width = 1, color = "white") + 
  coord_polar("y") +
  geom_text(aes(label = Label), position = position_stack(vjust = 0.5), color = "white", size = 4) +
  scale_fill_manual(values = my_cols) + 
  theme_void() + 
  theme(legend.position = "none") + 
  labs(title = "B. Composition")

p_top <- plot_grid(p_dist, p_pie, ncol = 2, rel_widths = c(1.5, 1))

# B. PDF 输出 (使用 Grid 布局确保稳定性)
pdf("PanBarley_OG_Heatmap.pdf", width = 10, height = 14)

grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(0.25, 0.75), "null"))))

# 绘制 ggplot 组
pushViewport(viewport(layout.pos.row = 1))
grid.draw(as_grob(p_top))
popViewport()

# 绘制 Heatmap 组
pushViewport(viewport(layout.pos.row = 2))
draw(ht, newpage = FALSE)
popViewport()

dev.off()

cat("[SUCCESS] 分析完成。分类统计：\n")
print(summary_table)
cat("\n图像已存至 PanBarley_OG_Heatmap.pdf\n")
