# Independent re-read of exported tables, with no Python data structures shared.
args <- commandArgs(TRUE)
root <- args[1]
comparison <- args[2]
mincount <- as.numeric(args[3])
threshold <- as.numeric(args[4])
out <- args[5]
loadtab <- function(...) read.delim(file.path(...), check.names=FALSE, quote="",
                                   colClasses="character", na.strings=NULL, comment.char="")
numeric_matrix <- function(d) {
  a <- as.matrix(d[,-1,drop=FALSE])
  storage.mode(a) <- "numeric"
  a
}
stopifnot(dir.exists(root))
genes <- loadtab(dirname(root),"00.Project_Info","genes.txt")
samples <- loadtab(dirname(root),"00.Project_Info","samples.txt")
cc <- loadtab(root,"01.Expression","Gene.counts.txt")
tp <- loadtab(root,"01.Expression","Gene.TPM.txt")
stopifnot(!anyDuplicated(cc$gene_id),identical(cc$gene_id,tp$gene_id),
          identical(names(cc),names(tp)),identical(names(cc)[-1],samples$sample_id))
l <- as.numeric(genes$length[match(cc$gene_id,genes$gene_id)])
C <- numeric_matrix(cc)
stopifnot(all(l>0),all(is.finite(C)), all(C>=0),all(C==floor(C)))
T <- suppressWarnings(numeric_matrix(tp))
observed <- colSums(C)>0
if(any(!observed)) stopifnot(all(is.na(T[,!observed,drop=FALSE])))
if(any(observed)){
  rates <- C[,observed,drop=FALSE]/l
  expected <- sweep(rates,2,colSums(rates),"/")*1e6
  stopifnot(max(abs(T[,observed,drop=FALSE]-expected))<1e-6)
}
metrics <- c(genes=nrow(cc),samples=ncol(C),fragments=sum(C),zero_libraries=sum(!observed))
if(comparison!=""){
  deg <- file.path(root,"03.DEG",comparison)
  res <- loadtab(deg,"All_gene.DESeq2.txt")
  keep <- rowSums(C>=mincount)>=min(table(samples$group))
  stopifnot(identical(res$gene_id,cc$gene_id),all((res$status!="LOW_COUNT")==keep))
  ok <- res$status %in% c("NS","Up","Down")
  stopifnot(identical(ok,res$padj!="NA"))
  if(any(ok)){
    adjusted <- p.adjust(as.numeric(res$pvalue[ok]),"BH")
    stopifnot(max(abs(adjusted-as.numeric(res$padj[ok])))<1e-7)
  }
  ids <- res$gene_id[res$status %in% c("Up","Down")]
  stopifnot(identical(ids,loadtab(deg,"DEG.TPM.txt")$gene_id))
  for(direction in c("Up","Down")){
    stopifnot(identical(res$gene_id[res$status==direction],
                       loadtab(deg,paste0("DEG.",direction,".txt"))$gene_id))
  }
  metrics <- c(metrics,eligible=sum(ok),DEG=length(ids))
  for(folder in c("04.GO","05.KEGG")){
    db <- substring(folder,4)
    path <- file.path(root,folder,comparison)
    bg <- loadtab(path,"Background.txt")$gene_id
    mapping <- loadtab(root,"02.Annotation",if(db=="GO") "Gene2GO.txt" else "Gene2Pathway.txt")
    stopifnot(!anyDuplicated(bg),setequal(bg,intersect(mapping$gene_id,res$gene_id[ok])))
    mapping <- mapping[mapping$gene_id %in% bg,,drop=FALSE]
    freq <- table(mapping[[2]])
    for(direction in c("All","Up","Down")){
      stem <- paste0(db,".enrich.",direction)
      results <- loadtab(path,paste0(stem,".txt"))
      sig <- loadtab(path,paste0(stem,".significant.txt"))
      hits <- intersect(bg, if(direction=="All") ids else res$gene_id[res$status==direction])
      expected <- if(length(hits)) names(freq)[freq>=as.numeric(args[6]) & freq<=as.numeric(args[7])] else character()
      stopifnot(!anyDuplicated(results$term_id),setequal(expected,results$term_id))
      metrics[paste(db,direction,"terms",sep="_")] <- nrow(results)
      if(!nrow(results)){stopifnot(!nrow(sig)); next}
      actual <- table(factor(mapping[[2]][mapping$gene_id %in% hits],levels=results$term_id))
      N <- length(bg)
      K <- as.numeric(freq[results$term_id])
      p <- phyper(as.numeric(actual)-1,K,N-K,length(hits),lower.tail=FALSE)
      q <- p.adjust(p,"BH")
      stopifnot(all(as.numeric(results$hits)==actual),
                all(as.numeric(results$term_background)==K),
                all(as.numeric(results$background)==N),
                all(as.numeric(results$selected)==length(hits)),
                max(abs(as.numeric(results$P)-p))<1e-7,
                max(abs(as.numeric(results$FDR)-q))<1e-7,
                setequal(results$term_id[q<threshold],sig$term_id))
    }
  }
}
write.table(data.frame(metric=names(metrics),value=as.numeric(metrics),result="PASS"),out,
            row.names=FALSE,quote=FALSE,sep="\t")
