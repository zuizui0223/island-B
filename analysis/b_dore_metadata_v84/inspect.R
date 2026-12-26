# Read the author-pinned RData natively; pyreadr cannot decode nested R objects.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
e <- new.env(parent=emptyenv())
objs <- load(args[1], envir=e)
cat("V84_OBJECTS ", paste(objs,collapse=" | "), "\n", sep="")
describe <- function(x, path, depth=0) {
  cat("V84_NODE ", path, " class=", paste(class(x),collapse=","), " length=", length(x), " dim=", paste(dim(x),collapse="x"), "\n",sep="")
  nm <- names(x)
  if (!is.null(nm)) cat("V84_NAMES ", path, " ", paste(head(nm,25),collapse=" | "), "\n",sep="")
  rn <- rownames(x)
  if (!is.null(rn)) cat("V84_ROWNAME_SAMPLE ", path," ",paste(head(rn,5),collapse=" | "),"\n",sep="")
  if (is.data.frame(x)) {
    for (k in grep("(^id$|id_|network|web|(^lat|latitude)|(^lon|longitude)|site|ref|study|coordinate)", names(x),ignore.case=TRUE,value=TRUE)) {
      y <- x[[k]]
      if (is.atomic(y)) cat("V84_FIELD ",path,"/",k," n_unique=",length(unique(y))," missing=",sum(is.na(y))," sample=",paste(head(unlist(y),4),collapse=" | "),"\n",sep="")
    }
  } else if (is.list(x) && depth < 2) {
    idx <- seq_len(min(length(x), 8L))
    for (i in idx) describe(x[[i]],paste0(path,"/",if (is.null(nm)) i else nm[i]),depth+1)
  }
}
for (k in objs) describe(get(k,envir=e),k)
