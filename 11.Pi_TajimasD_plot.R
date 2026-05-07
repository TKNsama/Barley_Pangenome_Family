# 加载库
library(ggplot2)
library(dplyr)
library(cowplot)
library(ggsci)
library(ggpubr)

# ================= 1. 数据预处理 =================
data <- read.csv("gene_evolution_stats_classified.csv")
data <- data %>% filter(!is.na(Tajima_D) & !is.na(Pi))
data$Category_Name <- factor(data$Category_Name, 
                             levels = c("Wild", "Landrace", "Others", "Cultivar", 
                                        "East_Asia", "West_Asia", "Europe"))

# ================= 2. 绘制子图：Domestication =================
df_dom <- data %>% filter(Category_Group == "Domestication")
p_dom <- ggplot(df_dom, aes(x = Category_Name, y = Pi, fill = Category_Name)) +
  geom_violin(alpha = 0.7) +
  stat_compare_means(comparisons = list(c("Wild", "Cultivar"), c("Wild", "Landrace"), c("Landrace", "Cultivar")),
                     label = "p.signif", method = "wilcox.test", hide.ns = FALSE) +
  scale_fill_npg() + theme_minimal_hgrid() +
  labs(title = "Domestication Impact", x = "", y = expression(pi)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

# ================= 3. 绘制子图：Region =================
df_reg <- data %>% filter(Category_Group == "Region")
p_reg <- ggplot(df_reg, aes(x = Category_Name, y = Pi, fill = Category_Name)) +
  geom_violin(alpha = 0.7) +
  stat_compare_means(comparisons = list(c("East_Asia", "Europe"), c("West_Asia", "Europe"), c("East_Asia", "West_Asia")),
                     label = "p.signif", method = "wilcox.test") +
  scale_fill_nejm() + theme_minimal_hgrid() +
  labs(title = "Regional Diversity", x = "", y = "") + # 共享 Y 轴标签
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

# ================= 4. 绘制子图：Tajima's D (保持不变) =================
data_scanned <- data %>%
  filter(Category_Name %in% c("Wild", "Landrace", "Cultivar","East_Asia","West_Asia","Europe")) %>%
  group_by(Category_Name) %>%
  mutate(OG_Index = row_number()) %>% ungroup()

# ================= 3. 图 B: 棒棒糖式扫描图 (Lollipop Plot) =================
# 1. 确保数据按 OG 排序，并将 OG 设为因子以匹配离散刻度
data_scanned <- data_scanned %>%
  arrange(OG) %>%
  mutate(OG = factor(OG, levels = unique(OG)))

# 2. 重新确定要显示的标签
all_ogs <- levels(data_scanned$OG)
selected_breaks <- all_ogs[seq(1, length(all_ogs), by = 10)]

p_scan <- ggplot(data_scanned, aes(x = OG, y = Tajima_D, color = Category_Name)) +
  # 线条：由于 x 现在是因子，geom_segment 会自动处理位置
  geom_segment(aes(x = OG, xend = OG, y = 0, yend = Tajima_D), 
               linewidth = 0.8, alpha = 0.3) +
  # 点
  geom_point(size = 1.5, alpha = 0.7) +
  # 显著性参考线
  geom_hline(yintercept = c(2, -2), linetype = "dashed", color = "firebrick", linewidth = 0.6) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
  # 分面
  facet_wrap(~Category_Name, ncol = 1) +
  # 关键修复：使用 scale_x_discrete 作用于 factor 类型的 OG 轴
  scale_x_discrete(breaks = selected_breaks) + 
  scale_color_jco() + 
  theme_minimal_grid() +
  labs(title = "B. Selective Sweep Scanning (Lollipop Chart)", 
       x = "Orthogroup ID", 
       y = "Tajima's D") +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 1, size = 7),
        legend.position = "none", 
        strip.text = element_text(face = "bold", size = 12))

# ================= 5. 组装图表 =================
# 将 Pi 的两个子图水平拼在一起
p_top <- plot_grid(p_dom, p_reg, ncol = 2, rel_widths = c(1.2, 1), align = 'h', axis = 'bt')

# 将 Pi 组图和 Tajima's D 组图垂直拼在一起
final_plot <- plot_grid(p_top, p_scan, ncol = 1, rel_heights = c(1, 1.8), align = 'v', axis = 'lr')

# 添加总标题
title_node <- ggdraw() + draw_label("Pan-Barley Evolutionary Genomic Landscape", fontface='bold', size=16)
final_output <- plot_grid(title_node, final_plot, ncol=1, rel_heights=c(0.05, 1))

# 保存
ggsave("Pan_Barley_Evolution_Final_v2.pdf", final_output, width = 11, height = 13)


