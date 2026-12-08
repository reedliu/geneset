# Rebuild the differential expression table used in the Lingula tutorial.
expression <- read.delim("lingula-matched.tsv", check.names = FALSE)
control <- grep("^LG_BMP_C000_", names(expression), value = TRUE)
treated <- grep("^LG_BMP_C200_", names(expression), value = TRUE)
stopifnot(length(control) == 3L, length(treated) == 3L)

matrix <- as.matrix(expression[c(control, treated)])
keep <- rowSums(matrix >= 1) >= 3L
group <- factor(rep(c("control", "treated"), each = 3L))
design <- model.matrix(~ group)
fit <- limma::lmFit(log2(matrix[keep, , drop = FALSE] + 1), design)
fit <- limma::eBayes(fit, trend = TRUE)
results <- limma::topTable(fit, coef = "grouptreated", number = Inf, sort.by = "none")

de <- data.frame(gene_id = expression$gene_id[keep], log2FoldChange = results$logFC,
                 padj = results$adj.P.Val, stat = results$t)
write.csv(de, "lingula-de.csv", row.names = FALSE)
cat(nrow(de), "tested features\n")
cat(sum(de$padj < 0.05 & de$log2FoldChange < 0), "downregulated features\n")
