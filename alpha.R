
library(picante)

setwd("")

  otu <- read.delim('', row.names = 1, sep = ',', stringsAsFactors = FALSE, check.names = FALSE)
otu <- t(otu)

alpha <- function(x, tree = NULL, base = exp(1)) {
  est <- estimateR(x)
  Richness <- est[1, ]
  Chao1 <- est[2, ]
  ACE <- est[4, ]
  Shannon <- diversity(x, index = 'shannon', base = base)
  Simpson <- diversity(x, index = 'simpson')	
  Pielou <- Shannon / log(Richness, base)
  goods_coverage <- 1 - rowSums(x == 1) / rowSums(x)
  result <- data.frame(Richness, Shannon, Simpson, Pielou, Chao1, ACE, goods_coverage)
  if (!is.null(tree)) {
    PD_whole_tree <- pd(x, tree, include.root = FALSE)[1]
    names(PD_whole_tree) <- 'PD_whole_tree'
    result <- cbind(result, PD_whole_tree)
  }
  result
}
alpha_all <- alpha(otu, base = 2)

write.csv(alpha_all, 'alpha.csv', quote = FALSE)

library(ggplot2)
library(ggprism)

dat <- read.csv('alpha.csv',row.names = 1,header = T,stringsAsFactors = F)#读入α多样性数据
head(dat, n = 3)
#读入实验设计文件
design <- read.table('GROUP.txt',row.names = 1,header = T,stringsAsFactors = F)
head(design, n = 3)
dat <- merge(dat,design,by='row.names')#按照行名合并文件
head(dat, n = 3)
library(reshape2)
dat <- melt(dat,id.vars = -c(2:7),variable.name = 'alpha')#宽数据变长数据
head(dat, n = 3)
dat$alpha <- as.factor(dat$alpha)#将α列转化成因子
names(dat)[5] <- 'v'#给value重新赋列名
head(dat, n = 3)

ONE_Tukey_HSD1 <- function(data,group,compare,value){
  
  library(multcomp)#Tukey检验需要用到这个包来标显著性字母标记
  
  a <- data.frame(stringsAsFactors = F)#做一个空的数据框
  type <- unique(data[,group])#统计需要运行多重比较的次数
  for (i in type)#进行type次多重比较
  {
    g1=compare
    sub_dat <- data[data[,group]==i,]#根据指定的i去取相应的数据集出来
    #fit <- aov(sub_dat[,value] ~ sub_dat[,compare] )
    names(sub_dat)[names(sub_dat)==compare] <- 'g1' ## 重命名方便后面使用
    names(sub_dat)[names(sub_dat)==value] <- 'value' ## 重命名方便后面使用
    sub_dat$g1 <- factor(sub_dat$g1)#将列转化成因子以进行多重比较
    
    fit <- aov(value ~ g1,data = sub_dat )#方差分析
    #Tukey_HSD = TukeyHSD(fit, ordered = TRUE, conf.level = 0.95)
    options(warn = -1)
    tuk <- cld(glht(fit, alternative = 'two.sided', linfct = mcp(g1 = 'Tukey')), decreasing = TRUE)#Tukey检验多重比较
    Tukey.labels <- data.frame(Letters=tuk$mcletters$Letters, stringsAsFactors = FALSE)#获取多重比较字母标注
    Tukey.labels$compare = rownames(Tukey.labels)## 提取字母分组行名为group组名
    Tukey.labels$type <- i
    
    mean_sd <- merge(aggregate(sub_dat[['value']],by=list(sub_dat[,'g1']),FUN=sd),#获取数据标准差
                     aggregate(sub_dat[['value']],by=list(sub_dat[,'g1']),FUN=mean),by="Group.1"#获取数据均值
    )
    names(mean_sd) <- c('compare','std','mean')#列名重命名
    
    a <- rbind(a,merge(mean_sd,Tukey.labels,by='compare'))#合并数据
  }
  
  names(a) <- c(compare,'std','mean','Letters',group)#列名重命名
  return(a)
}



#1
#df1 <- ONE_Tukey_HSD1(data=dat,group='alpha',compare='Group',value='v')
df1 <- ONE_Tukey_HSD1(dat,'alpha','Group','v')
#在此可以查看各个α多样性下不同处理间的多重比较字母标注结果，这也是本脚本的亮点之一
#数据量很大的情况下，可以直接查看差异情况，不用一个个的做出图再点开看，很是方便。
head(df1,n=3)


# 本图一张即可包含所有数据情况，方便查看

library(ggplot2)
library(ggpubr)
p<-ggplot(dat,aes(x=Group, y=v, fill=Group))+
  geom_boxplot(position = position_dodge(1)) +
  geom_jitter(width = 0.2, shape = 21, alpha = 0.7) +  # 添加geom_jitter()层
  geom_text(data=df1, aes(x=Group, y=mean+1.3*std, label=Letters)) +
  scale_fill_manual(values = c("#E889BD","#67C2A3" , "#FC8A61", "#8EA0C9")) +
  facet_wrap(.~alpha, scales = "free_y") +
  labs(x=' ', y='Alpha Diversity of Fungi') +
  theme_bw()+
  ggtitle("") +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))+
  theme(axis.text.x = element_text(angle = 45))
p
ggsave("alpha.pdf", p, width = 8, height = 6)





