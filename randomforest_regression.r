rm(list = ls())
library(randomForest)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(ggstatsplot)
library(patchwork)
#读取实验设计表
tc_map = read.table("design.txt",header = T, row.names = 1,
                    sep = '\t')
#读取自己的数据集
otu_table =read.csv("pfam.txt",sep = '\t',header = T, row.names = 1)
#筛选符合条件的行（group1当作训练集）
sub_map = tc_map[tc_map$Group %in% c("group1"),]
idx = rownames(sub_map) %in% colnames(otu_table)
sub_map = sub_map[idx,]
sub_otu = otu_table[, rownames(sub_map)]

## 随机森林回归
set.seed(315)
rf = randomForest(t(sub_otu), sub_map$Topt, importance=TRUE, 
                  proximity=TRUE,ntree = 1000)
print(rf)
#保存这个模型，以后直接拿来用（直接加载就行），不需要在训练了
save(rf,file = 'rf_model.Rdata')

load(file = 'rf_model.Rdata')

## 交叉验证选择Features（重要的特征）
set.seed(315)
# rfcv是随机森林交叉验证函数：Random Forest Cross Validation
result = rfcv(t(sub_otu), sub_map$Topt, cv.fold=10)
error_data <- as.data.frame(result$error.cv)
write.table(error_data,file = 'error.txt',sep = '\t',row.names = T,
            quote = F,col.names = NA)

## 导出feature重要性
imp= as.data.frame(rf$importance)
###排序贡献度
imp = imp[order(imp[,1],decreasing = T),]
write.table(imp,file = "importance_class.txt",quote = F,sep = '\t',
            row.names = T, col.names = F)
# 模型评估
train.p = predict(rf, type = "response")
df = data.frame(observed = sub_map$Topt, predict = train.p)
# 保存预测结果与真实结果比较
write.table(df,file = "randomforest_train_predict.txt",quote = F,sep = '\t',
            row.names = T, col.names = NA)

# 基于测试集评估模型普适性
test_map = tc_map[tc_map$Group %in% c("group2"),]
idx = rownames(test_map) %in% colnames(otu_table)
test_map = test_map[idx,]
test_otu = otu_table[, rownames(test_map)]
test.p = predict(rf, t(test_otu), type = "response")
df = data.frame(observed = test_map$Topt, predict = test.p)
cor = cor.test(df[,1], df[,2], method = "spearman")
m = lm(observed ~ predict, df)
p_test_predict <- ggplot(df, aes(x=predict, y=observed)) +
  geom_point() +
  geom_smooth() +
  labs(title = paste("randomforest",", rho = " , round(cor$estimate, digits = 3),
                     ", P = " , signif(cor$p.value, digits = 3),
                     ", R2 = ", round(summary(m)$r.squared, digits = 3) , sep = ""))+
  theme_bw()
ggsave(paste("randomforest.pdf", sep=""),p_test_predict, width = 8, height = 4)
ggsave(paste("randomforest.png", sep=""),p_test_predict, width = 8, height = 4)
# 保存预测结果与真实结果比较
write.table(df,file = "randomforest_test_predict.txt",quote = F,sep = '\t',
            row.names = T, col.names = NA)





