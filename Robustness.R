
setwd("D:/")



#--导入所需R包#-------
library(phyloseq)
library(igraph)
library(network)
library(sna)
library(tidyverse)
library(ggClusterNet)
#data(ps)输入文件格式
library(phyloseq)
library(ggClusterNet)
library(tidyverse)
library(Biostrings)

metadata = read.delim("metadata.txt",row.names = 1)

otutab = read.csv("BS_CK.csv", row.names=1)
#otutab <- otutab[which(rowSums(otutab) >= 996), ]
dim(otutab)


taxonomy = read.delim("tax_table.txt", row.names=1)
# tree  = read_tree("./otus.tree")
# rep = readDNAStringSet("./otus.fa")

ps = phyloseq(sample_data(metadata),
              otu_table(as.matrix(otutab), taxa_are_rows=TRUE),
              tax_table(as.matrix(taxonomy))#,
              # phy_tree(tree),
              # refseq(rep)
)
#-提取丰度最高的指定数量的otu进行构建网络
result = corMicro(ps = ps,
                  N = 0,
                  r.threshold=0.7,
                  p.threshold=0.05,
                  method = "spearman"
)
#--提取相关矩阵
cor = result[[1]]
dim(cor)
#############网络鲁棒性（随机去除节点）

#复杂网络的鲁棒性定义为：对于一个网络，如果移走少量节点后网络的绝大部分节点仍是连通的，那么就称网络的连通性对节点故障具有鲁棒性。
#这里通过随机去除部分OTU，计算网络鲁棒性，代表网络抗干扰的能力。按照0.05的步长，每次去除5%的微生物，重新计算鲁棒性，直到最终全部去除。
#如果有分组列Group，则会按照分组进行鲁棒性计算，并且区分颜色绘制到一个面板中。计算鲁棒性这里使用丰度加成权重和不加权两种方式，左边是不加
#权，后侧是加权的结果。这里步长不可以修改，因为修改好像也没什么意思。

#install.packages('patchwork')
library(patchwork)
#--随即取出任意比例节点-网络鲁棒性#---------
res = Robustness.Random.removal(ps = ps,
                                Top = 202,
                                r.threshold= 0.7,
                                p.threshold=0.05,
                                method = "spearman"
)
p = res[[1]]
p
ggsave("鲁棒性随机去除节点.pdf", plot = p, width = 8, height = 4)
dat = res[[2]]
write.csv(dat, file = "鲁棒性随机去除节点.csv", row.names = FALSE)
# dir.create("./Robustness_Random_removal/")
# write.csv(dat1,
#           paste("./Robustness_Random_removal/",id[i],"_random_removal_network.csv",sep = ""))
# ggsave(paste("./Robustness_Random_removal/",id[i],"_random_removal_network.pdf",sep = ""),


