#设置工作路径
setwd("D:/")
#使用vegan包进行beta多样性距离计算，使用ape包进行PCoA分析。
#载入程序包
library(vegan)
library(ape)
#载入分析数据
#head=T： 是首行问题，T表明文件有标题，将文件中的第一行作为列名。 若head=F,则原来文件没有标题
#sep="\t" 表示以tab（制表符）为分隔符
#row.names = 1设置第一列为列名的参数是
data <- read.csv("ASV表.csv", head=TRUE,sep=",",row.names = 1,check.names = FALSE, stringsAsFactors = FALSE)
head(data)
#将数据转置、去除缺失值
data <- t(data)
data[is.na(data)] <- 0
#计算Bray-Curtis距离
data <- vegdist(data, method = "bray")
#进行PCoA分析
pcoa<- pcoa(data, correction = "none", rn = NULL)
#载入分组文件
groups <- read.table("group.txt",sep = "\t",header = T,colClasses = c("character"))
#将分组文件转换为列表
groups <- as.list(groups)#list转化为列表
#制作绘图文件
PC1 = pcoa$vectors[,1]
PC2 = pcoa$vectors[,2]
plotdata <- data.frame(rownames(pcoa$vectors),PC1,PC2,groups$ID,groups$group)
colnames(plotdata) <-c("sample","PC1","PC2","ID","group")
pich=c(24,24,24,24,24,24)#数字代表形状,24:三角
#用于填充样本点的颜色
cbbPalette <- c("#E889BD","#67C2A3" , "#FC8A61", "#8EA0C9")  
#样本点的边框颜色
Palette <- c("#E889BD","#67C2A3" , "#FC8A61", "#8EA0C9") 
#用于绘制横纵坐标label的文本，以显示解释比例
pc1 <-floor(pcoa$values$Relative_eig[1]*100)
pc2 <-floor(pcoa$values$Relative_eig[2]*100)
#载入绘图包
library(ggplot2)
#group1<-as.data.frame(group$V2)

#匹配横纵坐标
p<-ggplot(plotdata, aes(PC1, PC2)) +
  #绘制样本点，根据分组匹配颜色和形状，size调整点的大小
  geom_point(aes(colour=group,shape=group,fill=group),size=4)+
  #匹配形状、边框和填充的图例
  scale_shape_manual(values=pich)+
  scale_colour_manual(values=Palette)+
  scale_fill_manual(values=cbbPalette)+
  #设置标题和横纵坐标label文字
  labs(title="Fungi") + 
  xlab(paste("PCoA1 ( ",pc1,"%"," )",sep="")) + 
  ylab(paste("PCoA2 ( ",pc2,"%"," )",sep=""))+
 
  #调整背景、坐标轴、图例的格式
  theme(panel.background = element_rect(fill='white', colour='black'),
        panel.grid=element_blank(), 
        axis.title = element_text(color='black',size=16),
        axis.ticks.length = unit(0.4,"lines"), axis.ticks = element_line(color='black'),#坐标轴标尺
        axis.line = element_line(colour = "black"), 
        axis.title.x=element_text(colour='black', size=16),
        axis.title.y=element_text(colour='black', size=16),
        axis.text=element_text(colour='black',size=16),#坐标颜色
        legend.title=element_blank(),#图例名称
        legend.text=element_text(size=16),
        legend.key=element_blank(),
        legend.background = element_rect(colour = "black"),
        legend.key.height=unit(1.6,"cm"))+ 
  #置信区间命令
stat_ellipse(data=plotdata,geom = "polygon",level=0.9,linetype = 5,size=0.5,#linetype置信椭圆的线形
aes(fill=group),   alpha=0.2,show.legend = T)+
  
  #stat_ellipse(aes(fill = Group),geom = "polygon",level = 0.95,alpha = 0.3)+
  #设置标题的格式
  theme(plot.title = element_text(size=20,colour = "black",hjust = 0.5,face = "bold"))
p
ggsave("PCOA.pdf", p, width = 8, height = 6)

#设置工作路径

#读入OTU表文件
otu_raw <- read.table(file="ASV表.csv", header=T, check.names=FALSE, sep=",",quote="")
#设置第一列数据为名称
rownames(otu_raw) <- otu_raw[,1]
#删除第一列数据
otu <- otu_raw[,-1] 
#若有空行进行删除
rowsum <-sapply(1:nrow(otu),function(x) sum(otu[x,])) 
otu<- otu[which(rowsum>0),] 
#转制数据
otu <- t(otu)   
#读入分组文件

group <- read.table("group.txt",sep = "\t",header = T,colClasses = c("character"))
###pairwise.adonis来进行配对检验
###This is a wrapper function for multilevel pairwise comparison 
###using adonis() from package 'vegan'. 
###The function returns adjusted p-values using p.adjust().

#安装pairwiseAdonis
#devtools::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
library(pairwiseAdonis)


otu.pairwise.adonis <- pairwise.adonis(x=otu, factors=group$group, sim.function = "vegdist",
                                       sim.method = "bray",
                                       p.adjust.m = "BH",
                                       reduce = NULL,
                                       perm = 9999)

otu.pairwise.adonis
write.csv(otu.pairwise.adonis,file = 'BS_adonis.csv')












