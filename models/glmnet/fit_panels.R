# Fit glmnet paths on each explicitly training-only partition.
suppressPackageStartupMessages(library(glmnet))
args <- commandArgs(trailingOnly=TRUE)
root <- args[1]
meta <- read.csv(file.path(root,"meta.csv"), colClasses=c(group="character"))
parts <- read.csv(file.path(root,"parts.csv"), colClasses=c(part="character"))
genes <- scan(file.path(root,"genes.txt"), what="character", quiet=TRUE)
ks <- as.integer(strsplit(args[2],",",fixed=TRUE)[[1]])
n <- nrow(meta); p <- length(genes)
con <- file(file.path(root,"x.bin"),"rb")
x <- matrix(readBin(con,"double",n=n*p,size=8,endian="little"),nrow=n,ncol=p,byrow=TRUE)
close(con)
ratios <- exp(seq(log(1),log(0.005),length.out=25))
alphas <- c(1,0.1,0.25,0.5,0.75,0.9)
out <- list()
for(part in unique(parts$part)) {
  tr <- parts$row[parts$part==part]+1L
  xx <- x[tr,,drop=FALSE]; yy <- meta$label[tr]
  g <- meta$group[tr]; w <- as.numeric(1/table(g)[g])
  # Standardized coefficient magnitude for comparable ordering across genes.
  mu <- colSums(xx*w)/sum(w)
  sd <- sqrt(colSums(sweep(xx,2,mu)^2*w)/sum(w))
  for(a in alphas) {
    pilot <- glmnet(xx,yy,family="binomial",alpha=a,weights=w,standardize=TRUE,
                    nlambda=5,lambda.min.ratio=0.5,maxit=1000000)
    stopifnot(pilot$jerr==0)
    lam <- max(pilot$lambda)*ratios
    f <- glmnet(xx,yy,family="binomial",alpha=a,lambda=lam,
                weights=w,standardize=TRUE,maxit=1000000)
    stopifnot(f$jerr==0,length(f$lambda)==length(lam))
    b <- as.matrix(f$beta)
    nz <- abs(b)>1e-12
    counts <- colSums(nz)
    for(k in ks) {
      j <- which(counts>=k)[1]
      if(is.na(j)) next # No zero-coefficient padding.
      ids <- which(nz[,j])
      ids <- ids[order(-abs(b[ids,j]*sd[ids]),genes[ids],method="radix")][seq_len(k)]
      out[[length(out)+1L]] <- data.frame(part=part,alpha=a,k=k,
          rank=seq_len(k),gene_index=ids-1L,gene=genes[ids],
          lambda_ratio=ratios[j],path_nonzero=counts[j])
    }
  }
}
empty <- data.frame(part=character(),alpha=numeric(),k=integer(),rank=integer(),
                    gene_index=integer(),gene=character(),lambda_ratio=numeric(),path_nonzero=integer())
write.csv(if(length(out)) do.call(rbind,out) else empty,file.path(root,"panels.csv"),row.names=FALSE)
