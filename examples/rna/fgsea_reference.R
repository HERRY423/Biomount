# Direct weighted running sum on the same ranked features and synthetic sets.
# Do not compare p-values from different null samplers.
options(digits=17)
suppressPackageStartupMessages(library(fgsea))
for (engine in c("DESeq2","edgeR")) {
    obs <- read.delim(file.path(engine,"differential.tsv"), stringsAsFactors=FALSE)
    obs <- obs[obs$status=="tested",]
    stopifnot(!anyDuplicated(obs$gene_id))
    if (engine=="edgeR") stopifnot(all(obs$p_value[obs$statistic < 0] == 1))
    score <- if (engine=="DESeq2") obs$statistic else sign(obs$log2_fold_change)*sqrt(pmax(0,obs$statistic))
    idx <- order(-score, obs$gene_id, method="radix")
    stats <- setNames(score[idx], obs$gene_id[idx])
    sets <- read.delim(file.path(engine, "synthetic.tsv"))
    results <- lapply(split(sets$gene, sets$pathway), function(members) {
        ans <- calcGseaStat(stats, match(members, names(stats)), gseaParam=1, returnLeadingEdge=TRUE)
        data.frame(es=ans$res, members=paste(names(stats)[ans$leadingEdge], collapse=";"))
    })
    table <- data.frame(pathway=names(results), do.call(rbind, results), version=as.character(packageVersion("fgsea")))
    write.table(table,file.path(engine,"fgsea.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
}
