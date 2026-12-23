# No plotting device is opened. Inputs are integers and explicit sample identities.
args <- commandArgs(TRUE)
options(scipen=0, digits=16)
suppressPackageStartupMessages(library(DESeq2))
raw <- read.delim(args[1],quote="",check.names=FALSE,colClasses="character",na.strings=NULL)
meta <- read.delim(args[2],quote="",check.names=FALSE,colClasses="character",na.strings=NULL)
treat <- args[3]; ctrl <- args[4]; formula <- as.formula(paste("~",args[5]))
alpha <- as.numeric(args[6]); cutoff <- as.numeric(args[7]); mincount <- as.numeric(args[8])
stopifnot(!anyDuplicated(raw$gene_id), !anyDuplicated(meta$sample_id),
          identical(names(raw)[-1],meta$sample_id),setequal(unique(meta$group),c(ctrl,treat)))
m <- as.matrix(raw[,-1,drop=FALSE]); storage.mode(m) <- "numeric"
stopifnot(all(is.finite(m)),all(m>=0),all(m==floor(m)),all(colSums(m)>0))
rownames(m) <- raw$gene_id; rownames(meta) <- meta$sample_id
for (k in all.vars(formula)) meta[[k]] <- factor(meta[[k]])
meta$group <- relevel(meta$group,ref=ctrl)
designmat <- model.matrix(formula,meta)
stopifnot(qr(designmat)$rank==ncol(designmat), nrow(designmat)>ncol(designmat))
sel <- rowSums(m>=mincount)>=min(table(meta$group))
if(sum(sel)<2) stop("Too few eligible genes")
dds <- DESeqDataSetFromMatrix(m[sel,,drop=FALSE],meta,formula)
dds <- DESeq(dds,quiet=FALSE,minReplicatesForReplace=Inf)
conv <- mcols(dds)$betaConv
stopifnot(is.logical(conv),length(conv)==nrow(dds))
conv[is.na(conv)] <- FALSE
message("non_converged_genes = ",sum(!conv)," / ",length(conv))
if (!any(conv) || mean(!conv)>0.05) stop("Excessive gene fit failures")
tested <- sel
tested[sel] <- conv
write.table(data.frame(gene_id=rownames(dds)[!conv]),file.path(dirname(args[9]),"nonconverged.txt"),
            quote=FALSE,row.names=FALSE,sep="\t")
res <- results(dds[conv,,drop=FALSE], contrast=c("group",treat,ctrl),alpha=alpha,pAdjustMethod="BH")
stopifnot(identical(rownames(res),rownames(m)[tested]))
out <- data.frame(gene_id=rownames(m),stringsAsFactors=FALSE)
for (k in c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")){
  out[[k]] <- NA_real_
  out[[k]][tested] <- res[[k]]
}
out$status <- "LOW_COUNT"
out$status[sel] <- "NO_PVALUE"
out$status[sel & !is.na(out$pvalue)] <- "NO_PADJ"
ok <- !is.na(out$padj)
out$status[ok] <- "NS"
sig <- ok & out$padj<alpha
out$status[sig & out$log2FoldChange>=cutoff] <- "Up"
out$status[sig & out$log2FoldChange<= -cutoff] <- "Down"
write.table(out,args[9],quote=FALSE,row.names=FALSE,sep="\t",na="NA")
write.table(data.frame(sample_id=colnames(dds),size_factor=sizeFactors(dds)),args[10],
            quote=FALSE,row.names=FALSE,sep="\t")
