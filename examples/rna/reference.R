suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(edgeR))
path <- "airway"
c <- read.delim(file.path(path,"input-counts.tsv"),row.names=1)
s <- read.delim(file.path(path,"input-samples.tsv"),row.names=1)
s$condition <- factor(s$condition, levels=c("untrt","trt"))
s$donor_id <- factor(s$donor_id)
s <- s[order(s$condition=="untrt",s$donor_id),]
m <- as.matrix(c[order(rownames(c)),rownames(s)])
m <- m[rowSums(m)>=10,]
d <- DESeqDataSetFromMatrix(m,s,~donor_id+condition)
d <- DESeq(d,sfType="poscounts")
z <- results(d,name="condition_trt_vs_untrt",independentFiltering=FALSE)
design <- model.matrix(~donor_id+condition,s)
y <- estimateDisp(calcNormFactors(DGEList(counts=m)),design)
e <- glmQLFTest(glmQLFit(y,design),coef=ncol(design))$table
ref <- list(DESeq2=cbind(z$log2FoldChange,z$stat,z$pvalue,z$padj),edgeR=cbind(e$logFC,e$F,e$PValue,p.adjust(e$PValue,"BH")))
for (k in names(ref)) {
    obs <- read.delim(file.path(k,"differential.tsv"))
    obs <- obs[obs$status=="tested",]
    stopifnot(!anyDuplicated(obs$feature_id), setequal(obs$feature_id,rownames(m)))
    obs <- as.matrix(obs[match(rownames(m),obs$feature_id),c("log2_fold_change","statistic","p_value","q_value")])
    delta <- apply(abs(obs-ref[[k]]),2,max)
    write.table(as.data.frame(t(delta)),file.path(k,"error.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    pearson <- vapply(seq_len(ncol(obs)),function(i) cor(obs[,i], ref[[k]][,i]), numeric(1))
    names(pearson) <- colnames(obs)
    write.table(as.data.frame(t(pearson)),file.path(k,"pearson.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    stopifnot(all(is.finite(obs)), all(delta < 1e-8), all(pearson >= 0.999999))
}
suppressPackageStartupMessages(library(SeuratObject))
load(commandArgs(trailingOnly=TRUE)[1])
pbmc_small$cell_type <- paste0("cluster-", Idents(pbmc_small))
pbmc_small$sample_id <- "pbmc"
pbmc_small$donor_id <- "single"
pbmc_small$condition <- "observed"
saveRDS(pbmc_small, "pbmc/counts.rds")
