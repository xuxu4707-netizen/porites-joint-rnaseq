args <- commandArgs(TRUE)
options(scipen=999, digits=16)
x <- read.delim(args[1], quote="", comment.char="", check.names=FALSE,
                colClasses=c("character","character","numeric","numeric"),na.strings=NULL)
stopifnot(!anyDuplicated(x$gene_id), all(x$length>0), all(x$count>=0),
          all(x$count==floor(x$count)), setequal(unique(x$species), c("HOST","SYMB")))
x$TPM <- NA_real_
for (sp in c("HOST","SYMB")) {
  i <- x$species == sp
  z <- x$count[i]/x$length[i]
  if (sum(z)>0) x$TPM[i] <- z/sum(z)*1e6
}
write.table(x,args[2],sep="\t",quote=FALSE,row.names=FALSE,na="NA")
