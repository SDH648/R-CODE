
library(randomForest)
library(ggplot2)
library(splines) 
setwd("D:/")

otu <- read.table('ASV表.txt', sep = '\t', 
                  row.names = 1, header = TRUE, fill = TRUE)
#合并分组，得到能够被 randomForest 识别计算的格式
group <- read.table("group.txt", sep = '\t', row.names = 1,
                    header = TRUE, fill = TRUE)
otu <- data.frame(t(otu))
otu_group <- cbind(otu, group)
#过滤低丰度类群
otu <- otu[which(rowSums(otu) >= 12), ]
otu_group <- cbind(otu, group)
set.seed(123)
select_train <- sample(12, 12*0.7)
otu_train <- otu_group[select_train, ]
otu_test <- otu_group[-select_train, ]
#随机森林计算（默认生成 500 棵决策树），详情 ?randomForest
set.seed(123)
otu_train <- otu_train[complete.cases(otu_train),]
otu_train.forest <- randomForest(as.factor(otu_train$Group) ~ ., 
                        data = otu_train,importance = TRUE)
otu_train.forest
#训练集自身测试
train_predict <- predict(otu_train.forest, otu_train)
compare_train <- table(train_predict, otu_train$Group)
compare_train
sum(diag(compare_train)/sum(compare_train))
#使用测试集评估
test_predict <- predict(otu_train.forest, otu_test)
compare_test <- table(otu_test$Group, test_predict, dnn = c('Actual', 'Predicted'))
compare_test
##关键 OTUs 识别
#查看表示每个变量（OTUs）重要性的得分
#summary(otu_train.forest)
importance_otu <- otu_train.forest$importance
head(importance_otu)
#或者使用函数 importance()
importance_otu <- data.frame(importance(otu_train.forest))
head(importance_otu)

#可以根据某种重要性的高低排个序，例如根据“Mean Decrease Accuracy”指标
importance_otu <- importance_otu[order(importance_otu$MeanDecreaseAccuracy, decreasing = TRUE), ]
head(importance_otu)
#作图展示 top10 重要的 OTUs

varImpPlot(otu_train.forest, n.var = min(20, nrow(otu_train.forest$importance)), 
           main = 'Top 20 - variable importance')
#write.csv(otu_train.forest$importance,file = 'xijun.csv')
##交叉验证帮助选择特定数量的 OTUs
#5 次重复十折交叉验证
set.seed(123)
otu_train.cv <- replicate(5, rfcv(otu_train[-ncol(otu_train)], 
                    as.factor(otu_train$Group)
                 , cv.fold = 10,step = 1.5), simplify = FALSE)
otu_train.cv

#提取验证结果绘图
otu_train.cv <- data.frame(sapply(otu_train.cv, '[[', 'error.cv'))
otu_train.cv$otus <- rownames(otu_train.cv)
otu_train.cv <- reshape2::melt(otu_train.cv, id = 'otus')
otu_train.cv$otus <- as.numeric(as.character(otu_train.cv$otus))

#拟合线图
p <- ggplot(otu_train.cv, aes(otus, value)) +
  geom_smooth(se = FALSE,  method = 'glm', formula = y~ns(x, 6)) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent')) +
  labs(title = '',x = 'Number of OTUs', y = 'Cross-validation error')

p
#拟合线图
p + geom_vline(xintercept = 42)

#根据 OTUs 重要性排序后选择，例如根据“Mean Decrease Accuracy”指标
importance_otu <- importance_otu[order(importance_otu$MeanDecreaseAccuracy, decreasing = TRUE), ]
head(importance_otu)

#输出表格
write.csv(importance_otu, file = 'importance_otu.csv')










