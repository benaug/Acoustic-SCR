#Compute diagnostics separately for each parameter on each simulated survey.
summarize.survey <- function(fit){
  keep <- seq.int(fit$burnin+1,fit$iterations)
  seconds <- sum(vapply(fit$runs,function(b) b$seconds,numeric(1)))
  max.N <- max(vapply(fit$runs,function(b) max(b$draws[,"N.ind"]),numeric(1)))
  max.calls <- max(vapply(fit$runs,function(b) max(b$draws[,"N.call"]),numeric(1)))
  p <- fit$job
  do.call(rbind,lapply(names(fit$truth),function(parameter){
    truth <- unname(fit$truth[parameter])
    x <- vapply(fit$runs,function(b) b$draws[keep,parameter],numeric(length(keep)))
    ci <- unname(quantile(x,c(.025,.975)))
    rhat <- posterior::rhat(x)
    ess <- posterior::ess_bulk(x)
    tail <- posterior::ess_tail(x)
    mcse <- posterior::mcse_mean(x)
    data.frame(id=p$id,model=p$model,expected=round(fit$truth[["lambda.ind"]],6),
               replicate=p$replicate,seed=p$survey.seed,detected=fit$detected,recorded=fit$recorded,
               iterations=fit$iterations,burnin=fit$burnin,chains=ncol(x),seconds,
               M=fit$M,max.N,M.u=fit$M.u,max.calls,parameter,truth,estimate=mean(x),median=median(x),
               sd=sd(as.vector(x)),lo=ci[1],hi=ci[2],covered=ci[1]<=truth&&truth<=ci[2],
               rhat,ess,tail,mcse,ess.second=ess/seconds,
               flag=!all(is.finite(c(rhat,ess,tail)))||rhat>1.01||ess<400||tail<400)
  }))
}

summarize.surveys <- function(out){
  p <- readRDS(file.path(out,"plan.rds"))
  status <- read.csv(file.path(out,"status.csv"))
  stopifnot(identical(status$id,p$id))
  failed <- status$status!=0|status$capacity
  if(any(failed)){
    print(status[failed,])
    stop("Inspect failed fits or capacity warnings before summarizing. No surveys dropped.")
  }
  estimates <- do.call(rbind,lapply(p$id,function(id){
    fit <- readRDS(file.path(out,paste0(id,".rds")))
    stopifnot(identical(fit$job$id,id))
    summarize.survey(fit)
  }))
  write.csv(estimates,file.path(out,"estimates.csv"),row.names=FALSE)
  groups <- split(estimates,estimates[c("model","expected","parameter")],drop=TRUE)
  metrics <- do.call(rbind,lapply(groups,function(z){
    delta <- z$estimate-z$truth
    data.frame(model=z$model[1],expected=z$expected[1],parameter=z$parameter[1],
               surveys=nrow(z),truth=mean(z$truth),estimate=mean(z$estimate),
               bias=mean(delta),bias.se=sd(delta)/sqrt(nrow(z)),rmse=sqrt(mean(delta^2)),
               mae=mean(abs(delta)),sd=mean(z$sd),coverage=mean(z$covered),width=mean(z$hi-z$lo),
               median.rhat=median(z$rhat),max.rhat=max(z$rhat),median.ess=median(z$ess),
               median.tail=median(z$tail),ess.second=median(z$ess.second),flagged=sum(z$flag))
  }))
  rownames(metrics) <- NULL
  write.csv(metrics,file.path(out,"recovery.csv"),row.names=FALSE)
  metrics
}
