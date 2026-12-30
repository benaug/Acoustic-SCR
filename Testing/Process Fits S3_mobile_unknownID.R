testing <- "D:/Sync/Cornell/Github/Acoustic-SCR/Testing"
scenario <- "S3_mobile_unknownID"
library(coda)
burnin <- 5000 #iterations to discard before summarizing each chain
n.datasets <- 100
if(exists("study.n",inherits=FALSE)){
  n.datasets <- study.n
}
if(dir.exists(file.path("Testing",paste0(scenario,"_fits")))){
  testing <- "Testing"
}else if(dir.exists(paste0(scenario,"_fits"))){
  testing <- "."
}
stopifnot(length(burnin)==1,is.finite(burnin),burnin>=0,burnin==floor(burnin))

#Use the biological parameters and counts. The fitted intercept alpha depends on the pivot.
par.names <- c("N.ind","lambda.ind","N.call","D0","D.beta1","lambda.C",
               "beta0","beta1","sigma.d","sigma.u","n.ind.obs")
n.par <- length(par.names)
true <- matrix(NA_real_,n.datasets,n.par,dimnames=list(NULL,par.names))

ests <- bias <- cover <- sds <- true
means <- ess <- true
N.diff <- call.diff <- time <- rep(NA_real_,n.datasets)
HPDs <- array(NA_real_,c(n.datasets,n.par,2),dimnames=list(NULL,par.names,c("lower","upper")))
limits <- vector("list",n.datasets)
for(d in 1:n.datasets){
  data.file <- file.path(testing,paste0(scenario,"_datasets/S3_data_",d,".RData"))
  load(data.file)
  filename <- file.path(testing,paste0(scenario,"_fits/S3_",d,".chain_1.RData"))
  load(filename)
  if(!identical(data$scenario,scenario)||!isTRUE(data$seed==32347+d)||
     !isTRUE(abs(data$truth$lambda-50)<1e-6)||!identical(out$scenario,scenario)||
     !identical(out$data.seed,data$seed)||!identical(out$data.md5,unname(tools::md5sum(data.file)))){
    stop("Dataset and fit do not match for replicate ",d)
  }
  if(!is.matrix(out$mvSamples)||!all(par.names %in% colnames(out$mvSamples))||
     nrow(out$mvSamples)!=out$n.iters%/%out$nt||any(!is.finite(out$mvSamples))||
     !isTRUE(out$adapt.until>=0&&out$adapt.until<out$n.iters)) stop("Check samples for replicate ",d)
  burnin.draws <- burnin%/%out$nt
  if(nrow(out$mvSamples)<=burnin.draws+1) stop("Not enough samples for dataset ",d)
  keep <- seq.int(burnin.draws+1,nrow(out$mvSamples))
  post <- mcmc(out$mvSamples[keep,par.names,drop=FALSE])
  #plot(post)
  M <- out$M
  N.diff[d] <- M-max(out$mvSamples[,"N.ind"])
  M.u <- out$M.u
  call.diff[d] <- M.u-max(out$mvSamples[,"N.call"])
  time[d] <- as.numeric(out$time,units="mins")
  true[d,] <- with(data$truth,
                   c(N.ind=N,lambda.ind=lambda,N.call=n.call,
                     D0=exp(D.beta0),D.beta1=D.beta1,lambda.C=lambda.C,
                     beta0=beta0,beta1=beta1,sigma.d=sigma.d,sigma.u=sigma.u,n.ind.obs=n.ind.obs))[par.names]
  if(any(!is.finite(true[d,]))) stop("Missing true value for replicate ",d)
  ests[d,] <- MCMCglmm::posterior.mode(post,adjust=1)
  bias[d,] <- (ests[d,]-true[d,])/true[d,]
  HPDs[d,,] <- HPDinterval(post)
  sds[d,] <- apply(post,2,sd)
  cover[d,] <- 1*(HPDs[d,,1]<=true[d,]&HPDs[d,,2]>=true[d,])
  means[d,] <- colMeans(post)
  ess[d,] <- effectiveSize(post)

  #A proposal can exceed capacity even if no saved draw reaches the limit.
  messages <- out$capacity
  log.file <- file.path(testing,paste0(scenario,"_fits/S3_",d,".log"))
  if(file.exists(log.file)&&!out$refit){
    messages <- c(messages,grep("exceeded capacity|Insufficient call slots|Too few .*slots|Increase M[. ]",
                                readLines(log.file,warn=FALSE),value=TRUE))
  }
  limits[[d]] <- data.frame(d,seed=data$seed,N=data$truth$N,n.call=data$truth$n.call,
                            n.iters=out$n.iters,adapt.until=out$adapt.until,burnin,retained=length(keep),
                            M,M.u=out$M.u,max.N=M-N.diff[d],max.call=max(out$mvSamples[,"N.call"]),
                            N.diff=N.diff[d],call.diff=call.diff[d],warnings=length(messages),
                            minutes=time[d],min.ess=min(ess[d,]),
                            refit=length(messages)>0||N.diff[d]<=0||call.diff[d]<=0)
}
limits <- do.call(rbind,limits)
write.csv(limits,file.path(testing,paste0(scenario,"_limits.csv")),row.names=FALSE)
if(any(limits$refit)){
  stop("Check augmentation and refit datasets ",paste(limits$d[limits$refit],collapse=", "))
}

CVs <- 100*colMeans(sds/abs(ests))

summary <- rbind(colMeans(true),colMeans(ests),100*colMeans(bias),colMeans(cover),CVs)
colnames(summary) <- par.names
rownames(summary) <- c("true","est","rel.bias","cover","CV")
print(round(summary,3))

print(sort(N.diff))
print(which(N.diff==0)) #replicates that reached M
print(sort(call.diff))
print(which(call.diff==0)) #replicates that reached M.u
print(mean(time)) #minutes

diagnostics <- rbind(mean=colMeans(means),RMSE=sqrt(colMeans((ests-true)^2)),
                     median.ESS=apply(ess,2,median))
save(summary,true,ests,bias,cover,sds,HPDs,CVs,N.diff,time,burnin,n.datasets,
     diagnostics,means,ess,call.diff,limits,
     file=file.path(testing,paste0(scenario,"_summary.RData")))
