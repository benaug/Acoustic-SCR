#Rscript --vanilla Testing/summarize.R Testing/results/posterior
#Rank-normalized split R-hat, including the folded statistic for scale differences.
split.rhat <- function(x){
  h <- nrow(x)%/%2
  z <- cbind(x[1:h,,drop=FALSE],x[(nrow(x)-h+1):nrow(x),,drop=FALSE])
  rank.rhat <- function(a){
    scores <- matrix(qnorm((rank(a,ties.method="average")-3/8)/(length(a)+1/4)),nrow(a))
    within <- mean(apply(scores,2,var))
    if(within==0) return(Inf)
    sqrt((h-1)/h+var(colMeans(scores))/within)
  }
  max(rank.rhat(z),rank.rhat(abs(z-median(z))))
}
summarize.draws <- function(x){
  #Use both within-chain autocorrelation and variability of independent chain means.
  total <- length(x)
  ess <- sum(apply(x,2,function(v){
    if(var(v)==0) return(0)
    min(length(v),unname(coda::effectiveSize(v)))
  }))
  spread <- sd(as.vector(x))
  se <- if(ess>0) spread/sqrt(ess) else Inf
  se <- max(se,sd(colMeans(x))/sqrt(ncol(x)))
  data.frame(mean=mean(x),sd=spread,q05=unname(quantile(x,.05)),median=median(x),
             q95=unname(quantile(x,.95)),rhat=split.rhat(x),ess=ess,mcse=se)
}

summarize.study <- function(out){
  plan <- read.csv(file.path(out,"plan.csv"),stringsAsFactors=FALSE)
  settings <- read.csv(file.path(out,"settings.csv"))
  status <- read.csv(file.path(out,"status.csv"))
  stopifnot(all(status$status==0),all(plan$job %in% status$job))
  meta <- summaries <- list()
  for(model in unique(plan$model)){
    ref <- NULL
    for(job in plan$job[plan$model==model]){
      task <- plan[plan$job==job,]
      inputs <- readRDS(file.path(out,paste0(job,"-inputs.rds")))
      chains <- readRDS(file.path(out,paste0(job,".rds")))
      info <- do.call(rbind,lapply(chains,function(b) b$info))
      stopifnot(nrow(info)==settings$chains,all(info$job==job),
                all(info$iterations==settings$iterations),all(info$warmup==settings$warmup))
      if(task$option=="reference"){
        ref <- inputs
        lp <- info$initial[1]
      }
      #Different summation orders can cause small roundoff differences.
      if(!identical(inputs,ref)) stop("Different inputs in ",job)
      info$lp.diff <- info$initial-lp
      if(any(abs(info$lp.diff)>1e-7)) stop("Initial log probabilities differ for ",job)
      info$capacity <- status$capacity[match(job,status$job)]|info$max.N>=info$slots|
        (!is.na(info$call.slots)&info$max.calls>=info$call.slots)
      meta[[job]] <- info
      if(settings$mode=="smoke") next
      keep <- (settings$warmup+1):settings$iterations
      summaries[[job]] <- do.call(rbind,lapply(colnames(chains[[1]]$draws),function(p){
        x <- vapply(chains,function(b) b$draws[keep,p],numeric(length(keep)))
        stopifnot(all(is.finite(x)))
        data.frame(model=model,option=task$option,parameter=p,capacity=any(info$capacity),
                   summarize.draws(x))
      }))
    }
  }
  info <- do.call(rbind,meta)
  stopifnot(!anyDuplicated(info$seed))
  write.csv(info,file.path(out,"chains.csv"),row.names=FALSE)
  if(settings$mode=="smoke") return(invisible(NULL))
  estimates <- do.call(rbind,summaries)
  write.csv(estimates,file.path(out,"estimates.csv"),row.names=FALSE)
  base <- subset(estimates,option=="reference",select=-option)
  other <- subset(estimates,option!="reference")
  tab <- merge(other,base,by=c("model","parameter"),suffixes=c("",".ref"))
  stopifnot(nrow(tab)==nrow(other),all(is.finite(tab$mean)),all(is.finite(tab$mean.ref)))
  tab$diff <- tab$mean-tab$mean.ref
  tab$diff.sd <- tab$diff/sqrt((tab$sd^2+tab$sd.ref^2)/2)
  tab$diff.mcse <- sqrt(tab$mcse^2+tab$mcse.ref^2)
  tab$z <- tab$diff/tab$diff.mcse
  tab$high.z <- is.finite(tab$z)&abs(tab$z)>4
  tab$poor.mixing <- !is.finite(tab$z)|!is.finite(tab$diff.mcse)|
                    pmax(tab$rhat,tab$rhat.ref)>1.05|pmin(tab$ess,tab$ess.ref)<100
  tab$result <- "no flag"
  tab$result[tab$high.z] <- "review"
  tab$result[tab$poor.mixing] <- "inconclusive"
  tab$result[tab$capacity|tab$capacity.ref] <- "capacity"
  tab <- tab[order(tab$model,tab$option,tab$parameter),]
  write.csv(tab,file.path(out,"comparisons.csv"),row.names=FALSE)
  counts <- aggregate(cbind(parameters=rep(1,nrow(tab)),clear=as.numeric(tab$result=="no flag"),
                            review=as.numeric(tab$result=="review"),
                            inconclusive=as.numeric(tab$result=="inconclusive"),
                            capacity=as.numeric(tab$result=="capacity")),
                      by=tab[c("model","option")],FUN=sum)
  write.csv(counts,file.path(out,"overview.csv"),row.names=FALSE)
  print(counts,row.names=FALSE)
  cat("Review high discrepancies, poor mixing and capacity separately. No flag does not establish equivalence.\n")
  invisible(tab)
}
if(sys.nframe()==0){
  args <- commandArgs(TRUE)
  if(length(args)!=1) stop("Supply a results directory.")
  summarize.study(args[1])
}
