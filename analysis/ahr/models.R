suppressPackageStartupMessages({library(edgeR); library(limma)})
out <- "results/ahr"
read_tsv <- function(path) read.delim(path, check.names=FALSE, comment.char="", quote="")
save_tsv <- function(x, file) write.table(x,file.path(out,file),sep="\t",row.names=FALSE,quote=FALSE)
targets <- c("GSN","AHR","AHRR","CYP1A1","CYP1B1")
effects <- list()
fit_counts <- function(y,symbol,design,comparisons,study) {
  stopifnot(!anyNA(y),all(y>=0),qr(design)$rank==ncol(design),ncol(y)==nrow(design))
  d <- DGEList(counts=y, genes=data.frame(symbol=symbol))
  d <- d[filterByExpr(d,design=design),,keep.lib.sizes=FALSE]
  d <- calcNormFactors(d)
  fit <- glmQLFit(estimateDisp(d,design,robust=TRUE), design,robust=TRUE)
  for (label in names(comparisons)) {
    con <- makeContrasts(contrasts=comparisons[[label]],levels=design)
    tab <- topTags(glmQLFTest(fit,contrast=con),n=Inf,sort.by="none")$table
    keep <- tab$symbol %in% targets
    effects[[paste(study,label)]] <<- data.frame(study,contrast=label,tab[keep,c("symbol","logFC","PValue","FDR")],tested=nrow(tab),n=ncol(y))
  }
}
a <- read.csv(gzfile("raw/acne"),check.names=FALSE)
acols <- grep("^(CON|ACNE|TAPI)[123]$",names(a),value=TRUE)
stopifnot(length(acols)==9)
ag <- factor(sub("[123]$","",acols))
d <- model.matrix(~0+ag)
colnames(d) <- levels(ag)
fit_counts(as.matrix(a[,acols]),a$Gene_Symbol,d,list(TAPI_vs_ACNE="TAPI-ACNE",ACNE_vs_CON="ACNE-CON"),"GSE315350")

s <- read.delim(gzfile("raw/skin"),check.names=FALSE)
genes <- sub("^.*\\|","",s$Gene)
meta <- read_tsv(file.path(out,"skin_design.tsv"))
stopifnot(setequal(names(s)[-1],meta$column))
for (tissue in unique(meta$tissue)) {
  use <- meta[meta$tissue==tissue & meta$treatment!="Untreated",]
  group <- factor(use$treatment,levels=c("Culture/DMSO","Agonist","Antagonist"))
  donor <- factor(use$donor)
  stopifnot(all(table(donor,group)==1))
  d <- model.matrix(~donor+group)
  fit_counts(as.matrix(s[,use$column]),genes,d,list(FICZ_vs_DMSO="groupAgonist",CH223191_vs_DMSO="groupAntagonist"),paste("GSE47944",tissue,sep="_"))
}
save_tsv(do.call(rbind,effects),"gene_contrasts.tsv")

lines <- readLines(gzfile("raw/mouse"))
start <- match("!series_matrix_table_begin",lines)+1
end <- match("!series_matrix_table_end",lines)-1
mat <- read.delim(textConnection(lines[start:end]),row.names=1,check.names=FALSE)
m <- read_tsv(file.path(out,"mouse_design.tsv"))
stopifnot(identical(colnames(mat),m$gsm))
g <- ifelse(grepl("HET",m$title),"HET","KO")
t <- ifelse(grepl("untreated",m$title),"D0","D2")
grp <- factor(paste0(g,t))
d <- model.matrix(~0+grp)
colnames(d) <- levels(grp)
con <- makeContrasts(KO_vs_HET_D0=KOD0-HETD0,KO_vs_HET_D2=KOD2-HETD2,interaction=(KOD2-KOD0)-(HETD2-HETD0),levels=d)
fit <- eBayes(contrasts.fit(lmFit(mat,d),con))
probes <- read_tsv(file.path(out,"mouse_probes.tsv"))
mouse <- lapply(colnames(con),function(k) {
  all <- topTable(fit,coef=k,n=Inf,sort.by="none",confint=TRUE)
  data.frame(contrast=k,probes,all[probes$probe,c("logFC","CI.L","CI.R","P.Value","adj.P.Val")])
})
save_tsv(do.call(rbind,mouse),"mouse_contrasts.tsv")

j <- read_tsv(file.path(out,"skin_junctions.tsv"))
j <- aggregate(support~gsm+donor+tissue+treatment+mapped+feature,data=j,FUN=sum)
save_tsv(j,"skin_junction_totals.tsv")
# Per-donor log fold change with a half-read correction, normalized per mapped library.
stats <- list()
for (tissue in unique(j$tissue)) for (feature in unique(j$feature)) for (tr in c("Agonist","Antagonist")) {
  jj <- j[j$tissue==tissue & j$feature==feature,]
  pair <- merge(jj[jj$treatment==tr,],jj[jj$treatment=="Culture/DMSO",],by="donor",suffixes=c(".x",".y"))
  stopifnot(nrow(pair)==length(unique(jj$donor)))
  ratios <- log2((pair$support.x+.5)/pair$mapped.x)-log2((pair$support.y+.5)/pair$mapped.y)
  n <- length(ratios)
  signs <- as.matrix(expand.grid(rep(list(c(-1,1)),n)))
  p <- mean(abs(drop(signs %*% ratios)/n)>=abs(mean(ratios))-1e-12)
  ci <- mean(ratios)+c(-1,1)*qt(.975,n-1)*sd(ratios)/sqrt(n)
  stats[[length(stats)+1]] <- data.frame(tissue,feature,tr,n,log2FC=mean(ratios),ci_low=ci[1],ci_high=ci[2],p_exact=p,up=sum(ratios>0),median_control=median(pair$support.y),median_treated=median(pair$support.x))
}
jj <- do.call(rbind,stats)
jj$q_BH <- p.adjust(jj$p_exact,"BH")
save_tsv(jj,"skin_isoform_contrasts.tsv")
capture.output(sessionInfo(),file=file.path(out,"R-session.txt"))
