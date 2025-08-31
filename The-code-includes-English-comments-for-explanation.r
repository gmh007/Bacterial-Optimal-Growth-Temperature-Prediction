# Clear the workspace
rm(list = ls())

# Load required libraries
library(randomForest)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(ggstatsplot)
library(patchwork)

# Load the sample metadata (design file)
tc_map = read.table("design.txt", header = TRUE, row.names = 1, sep = '\t')

# Note: pfam.txt must be manually extracted from pfam.zip before running this script.
# Load the feature table (Pfam domain frequencies)
otu_table = read.csv("pfam.txt", sep = '\t', header = TRUE, row.names = 1)

# Filter the metadata to select training samples (Group == "group1")
sub_map = tc_map[tc_map$Group %in% c("group1"),]

# Synchronize samples between the metadata and the feature table
idx = rownames(sub_map) %in% colnames(otu_table)
sub_map = sub_map[idx,]

# Subset the feature table to include only the training samples
sub_otu = otu_table[, rownames(sub_map)]

## Train the Random Forest regression model
set.seed(315) # Set seed for reproducibility
rf = randomForest(t(sub_otu), sub_map$Topt, importance=TRUE, 
                  proximity=TRUE, ntree = 1000)

# Print the model summary
print(rf)

# Save the trained model object for future use
# This allows loading the model directly without re-training
save(rf, file = 'rf_model.Rdata')

# Example of how to load the saved model
load(file = 'rf_model.Rdata')

## Perform cross-validation to identify the optimal number of features
set.seed(315) # Set seed for reproducibility
# rfcv: Perform Random Forest Cross-Validation to select important features
result = rfcv(t(sub_otu), sub_map$Topt, cv.fold=10)

# Extract and save the cross-validation error rates
error_data <- as.data.frame(result$error.cv)
write.table(error_data, file = 'error.txt', sep = '\t', row.names = TRUE,
            quote = FALSE, col.names = NA)

## Extract and save feature importance scores
imp = as.data.frame(rf$importance)
# Sort features by importance in descending order
imp = imp[order(imp[,1], decreasing = TRUE),]
write.table(imp, file = "importance_class.txt", quote = FALSE, sep = '\t',
            row.names = TRUE, col.names = FALSE)

# Evaluate the model on the training set
train.p = predict(rf, type = "response")
df = data.frame(observed = sub_map$Topt, predict = train.p)

# Save the training set predictions vs. observed values
write.table(df, file = "randomforest_train_predict.txt", quote = FALSE, sep = '\t',
            row.names = TRUE, col.names = NA)

# Evaluate model performance on the test set
test_map = tc_map[tc_map$Group %in% c("group2"),]

# Synchronize test samples between metadata and feature table
idx = rownames(test_map) %in% colnames(otu_table)
test_map = test_map[idx,]

# Subset the feature table to include only test samples
test_otu = otu_table[, rownames(test_map)]

# Make predictions on the test set
test.p = predict(rf, t(test_otu), type = "response")
df = data.frame(observed = test_map$Topt, predict = test.p)

# Perform statistical tests
cor = cor.test(df[,1], df[,2], method = "spearman") # Calculate Spearman correlation
m = lm(observed ~ predict, df) # Fit a linear model for R-squared

# Create a scatter plot of predicted vs. observed values for the test set
p_test_predict <- ggplot(df, aes(x=predict, y=observed)) +
  geom_point() +
  geom_smooth() +
  labs(title = paste("randomforest", ", rho = ", round(cor$estimate, digits = 3),
                     ", P = ", signif(cor$p.value, digits = 3),
                     ", R2 = ", round(summary(m)$r.squared, digits = 3), sep = ""))+
  theme_bw()

# Save the plot as both PDF and PNG files
ggsave(paste("randomforest.pdf", sep=""), p_test_predict, width = 8, height = 4)
ggsave(paste("randomforest.png", sep=""), p_test_predict, width = 8, height = 4)

# Save the test set predictions vs. observed values
write.table(df, file = "randomforest_test_predict.txt", quote = FALSE, sep = '\t',
            row.names = TRUE, col.names = NA)
			
			