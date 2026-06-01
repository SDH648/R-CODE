setwd("D:/")

library (dplyr)

library (ggplot2)  

library(tidyverse)
go_enrich <- read.csv('FO_1HvsFO_0H.all_KEGGenrich_significant.csv')

# 将 ID 列转换为因子
go_enrich$ID <- factor(go_enrich$Category, levels = c("KEGG"))

# 查看 Category 列的唯一值
category_values <- unique(go_enrich$Category)
print(category_values)

# 定义每种 Category 对应的颜色，根据上面输出的 category_values 来设置键
category_colors <- setNames(c("#E6685A" , "#B23869", "#89236C"), category_values) 

# 绘制柱状图
p <- ggplot(go_enrich, aes(x = reorder(Term, Count, .desc = TRUE), y = Count, fill = Category)) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_manual(values = category_colors) +
  geom_text(aes(label = Count), hjust = -0.2, size = 3) +  # 添加数据标签
  coord_flip() +
  xlab("") +
  ylab("Number of genes") +
  labs(title = "") +
  theme_bw() +
  facet_grid(Category ~ ., scales = "free", space = 'free')

# 显示图形
print(p)

# 保存图形
ggsave("KEGG分面.pdf", plot = p, device = "pdf", width = 7, height =6)

