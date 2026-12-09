library(edgeR)
out <- "hartung-audit"
counts <- read.csv(gzfile(file.path(out, "GSE315350_counts.csv.gz")), check.names=FALSE)
samples <- as.vector(outer(c("CON", "ACNE", "TAPI"), 1:3, paste0))
stopifnot(all(samples %in% names(counts)))
group <- factor(sub("[123]$", "", samples))
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
y <- DGEList(as.matrix(counts[, samples]), genes=data.frame(symbol=counts$Gene_Symbol))
y <- y[filterByExpr(y, design=design), , keep.lib.sizes=FALSE]
y <- calcNormFactors(y)
y <- estimateDisp(y, design, robust=TRUE)
fit <- glmQLFit(y, design, robust=TRUE)
test <- glmQLFTest(fit, contrast=makeContrasts(TAPI-ACNE, levels=design))
table <- topTags(test, n=Inf)$table
target <- table[table$symbol %in% c("GSN", "CYP1A1", "CYP1B1"), ]
stopifnot(nrow(target)==3)
write.table(target, file.path(out,"GSE315350-gene.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
capture.output(sessionInfo(),file=file.path(out,"R-session.txt"))
