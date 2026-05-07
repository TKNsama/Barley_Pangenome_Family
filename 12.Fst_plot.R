library(ggplot2)
library(dplyr)
library(cowplot)
library(ggsci)

# 1. 数据读取
data_fst <- read.csv("fst_split_analysis.csv")

# 创建一个比较标签，例如 "Cultivar vs Wild"
data_fst <- data_fst %>%
  mutate(Comparison = paste(Pop1, "vs", Pop2)) %>%
  # 过滤掉负值 (Fst 理论上在 0-1 之间，负值通常代表群体间无分化，处理为 0)
  mutate(Fst = ifelse(Fst < 0, 0, Fst))

# 2. 图 A：总体分化程度 (Boxplot)
# 看看哪两个群体之间总体的分化最明显
p_fst_box <- ggplot(data_fst, aes(x = Comparison, y = Fst, fill = Category)) +
  geom_boxplot( alpha = 0.7) +
  facet_wrap(~Category, scales = "free_x") +
  scale_fill_nejm() +
  theme_minimal_hgrid() +
  labs(title = "A. Overall Population Differentiation (Fst)",
       x = "", y = expression(F[ST])) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

# 3. 图 B：OG 维度的分化扫描 (Lollipop Plot)
# 我们选出最受关注的几组比较进行展示
target_comps <- c("Cultivar vs Wild", "Landrace vs Wild", "Cultivar vs Landrace", "East_Asia vs Europe", "East_Asia vs West_Asia", "Europe vs West_Asia")
data_sub <- data_fst %>% filter(Comparison %in% target_comps)
data_sub$Comparison <- factor(data_sub$Comparison, levels = c("Cultivar vs Wild", "Landrace vs Wild", "Cultivar vs Landrace", "East_Asia vs Europe", "East_Asia vs West_Asia", "Europe vs West_Asia"))
# 确定 X 轴抽样（每隔 20 个显示一个 OG）
all_ogs <- unique(sort(data_sub$OG))
selected_breaks <- all_ogs[seq(1, length(all_ogs), by = 20)]

p_fst_scan <- ggplot(data_sub, aes(x = OG, y = Fst, color = Comparison)) +
  geom_segment(aes(x = OG, xend = OG, y = 0, yend = Fst), 
               linewidth = 0.8, alpha = 0.3) +
  geom_point(size = 1.5, alpha = 0.8) +
  # 添加高分化阈值线（例如 Fst > 0.15 通常被认为有中等程度以上分化）
  geom_hline(yintercept = 0.15, linetype = "dashed", color = "darkred") +
  facet_wrap(~Comparison, ncol = 1) +
  scale_color_aaas() +
  scale_x_discrete(breaks = selected_breaks) +
  theme_minimal_grid() +
  labs(title = "B. Fst Scanning across Orthogroups",
       x = "Orthogroup ID", y = expression(F[ST])) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 1, size = 7),
        legend.position = "none",
        strip.text = element_text(face = "bold"))

# 4. 组合图片
final_fst_plot <- plot_grid(p_fst_box, p_fst_scan, ncol = 1, rel_heights = c(1, 1.5), align = 'v', axis = 'lr')

# 添加总标题
title <- ggdraw() + draw_label("Population Differentiation Analysis (Fst)", fontface='bold', size=16)
output <- plot_grid(title, final_fst_plot, ncol=1, rel_heights=c(0.05, 1))

# 5. 保存
ggsave("Pan_Barley_Fst_Analysis.pdf", output, width = 10, height = 12)
