setwd("D:/")

GO<-read.csv('1h.csv')

library (ggplot2)
#第一种
p<-ggplot(GO,aes(y=Description,x=GeneRatio))+
   geom_point(aes(size=Count,color=padj))+
   scale_color_gradient(low = "red",high ="blue")+
   labs(color=expression(Padj,size="Count"), x="Gene Ratio",y="",title="1h vs 0h")+
   theme_bw()
p
ggsave("1h.pdf", p, width = 6, height = 5)
