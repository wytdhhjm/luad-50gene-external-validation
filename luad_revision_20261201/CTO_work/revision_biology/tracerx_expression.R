# Read the original region choices. Prefer exact current symbols over unique aliases.
args <- commandArgs(TRUE)
selected <- read.csv(args[1], check.names=FALSE)
target <- read.delim(args[2], stringsAsFactors=FALSE)
matrix <- fst::read_fst(args[3], columns=c("gene_id",selected$region))
stopifnot(!anyDuplicated(matrix$gene_id), !anyDuplicated(selected$region), nrow(selected)==129L)
target <- target[target$source %in% matrix$gene_id,]
target <- target[order(target$canonical, target$source != target$canonical, target$source),]
ambiguous <- duplicated(target$canonical) | duplicated(target$canonical,fromLast=TRUE)
exact <- target$canonical[target$source==target$canonical]
target <- target[!ambiguous | target$canonical %in% exact,]
target <- target[!duplicated(target$canonical),]
v <- as.matrix(matrix[match(target$source,matrix$gene_id),-1,drop=FALSE])
stopifnot(all(is.finite(v)),all(v>=0))
out <- data.frame(gene=target$canonical,log2(v+1),check.names=FALSE)
write.table(out,args[4],quote=FALSE,sep="\t",row.names=FALSE)
