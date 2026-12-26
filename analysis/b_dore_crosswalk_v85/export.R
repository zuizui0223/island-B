x <- readRDS(commandArgs(trailingOnly=TRUE)[1]);stopifnot(is.data.frame(x),nrow(x)==157)
write.csv(data.frame(r_rownames=rownames(x),x,check.names=FALSE),commandArgs(trailingOnly=TRUE)[2],row.names=FALSE)
