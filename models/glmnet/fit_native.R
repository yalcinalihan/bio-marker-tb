# Native binomial glmnet nested CV. Inputs are temporary numeric data only.
suppressPackageStartupMessages(library(glmnet))
args <- commandArgs(trailingOnly=TRUE)
root <- args[1]
method <- args[2]
meta <- read.csv(file.path(root,"design.csv"), colClasses=c(group="character"))
genes <- scan(file.path(root,"genes.txt"), what="character", quiet=TRUE)
n <- nrow(meta); p <- length(genes)
con <- file(file.path(root,"x.bin"),"rb")
x <- matrix(readBin(con,"double",n=n*p,size=8,endian="little"), nrow=n, ncol=p, byrow=TRUE)
close(con)
y <- meta$label
groups <- meta$group
alphas <- if (method=="lasso") 1 else c(0.1,0.25,0.5,0.75,0.9)
ratios <- exp(seq(log(1), log(0.005), length.out=25))
weights <- function(idx) as.numeric(1/table(groups[idx])[groups[idx]])
auc <- function(y, score) {
  n1 <- sum(y==1); n0 <- sum(y==0)
  stopifnot(n1>0,n0>0)
  (sum(rank(score,ties.method="average")[y==1])-n1*(n1+1)/2)/(n1*n0)
}
patient_auc <- function(idx, pred) {
  tab <- aggregate(cbind(y=y[idx], prob=pred), list(group=groups[idx]), mean)
  auc(tab$y, tab$prob)
}
fit_path <- function(tr, a, rr) {
  # Each fit obtains lambda_max from training only. A ratio grid enables
  # comparable regularization choices across different training subsets.
  w <- weights(tr)
  pilot <- glmnet(x[tr,,drop=FALSE], y[tr], family="binomial", alpha=a,
                  weights=w, standardize=TRUE, nlambda=5, lambda.min.ratio=0.5,
                  maxit=1000000)
  if(pilot$jerr != 0) stop("Pilot glmnet convergence failure")
  lam <- max(pilot$lambda)*rr
  f <- glmnet(x[tr,,drop=FALSE],y[tr],family="binomial",alpha=a,
              lambda=lam,weights=w,standardize=TRUE,maxit=1000000)
  if(f$jerr != 0 || length(f$lambda)!=length(lam)) stop("glmnet path incomplete")
  f
}
preds <- list(); selected <- list(); tune <- list()
for(k in sort(unique(meta$outer))) {
  tr <- which(meta$outer != k); te <- which(meta$outer==k)
  inner <- meta[[paste0("inner",k)]]
  rows <- list()
  for(a in alphas) {
    scores <- matrix(NA_real_,nrow=length(tr),ncol=length(ratios))
    for(j in sort(unique(inner[tr]))) {
      fit_idx <- tr[inner[tr]!=j]; val_idx <- tr[inner[tr]==j]
      f <- fit_path(fit_idx,a,ratios)
      scores[match(val_idx,tr),] <- predict(f,newx=x[val_idx,,drop=FALSE],type="response")
    }
    stopifnot(all(is.finite(scores)))
    v <- apply(scores,2,function(v) patient_auc(tr,v))
    rows[[length(rows)+1]] <- data.frame(alpha=a,ratio=ratios,inner_auroc=v)
  }
  tuning <- do.call(rbind,rows)
  # Exact ties favor stronger regularization, then larger alpha.
  best <- tuning[order(-round(tuning$inner_auroc,12),-tuning$ratio,-tuning$alpha),][1,]
  f <- fit_path(tr,best$alpha,ratios)
  chosen <- which.min(abs(ratios-best$ratio))
  lambda <- f$lambda[chosen]
  prob <- as.numeric(predict(f,newx=x[te,,drop=FALSE],s=lambda,type="response"))
  beta <- as.numeric(coef(f,s=lambda))[-1]
  nz <- which(abs(beta)>1e-12)
  preds[[length(preds)+1]] <- data.frame(row=te-1,fold=k,probability=prob)
  selected[[length(selected)+1]] <- data.frame(fold=rep(k,length(nz)),gene=genes[nz],coefficient=beta[nz])
  tune[[length(tune)+1]] <- data.frame(fold=k,alpha=best$alpha,lambda_ratio=best$ratio,lambda=lambda,inner_auroc=best$inner_auroc,n_genes=length(nz))
  cat(sprintf("%s fold %d: alpha %.2f, ratio %.5f, genes %d\n",method,k,best$alpha,best$ratio,length(nz)))
}
write.csv(do.call(rbind,preds),file.path(root,"predictions.csv"),row.names=FALSE)
write.csv(do.call(rbind,selected),file.path(root,"selected.csv"),row.names=FALSE)
write.csv(do.call(rbind,tune),file.path(root,"tuning.csv"),row.names=FALSE)
