# Source after running any known- or unknown-ID test script.
# These checks use the unthinned, aligned primary and secondary monitors.
stopifnot(nrow(mvSamples)==nrow(mvSamples2), all(is.finite(mvSamples)),
          all(is.finite(mvSamples2)), length(conf$getUnsampledNodes())==0)
local({
  pivot <- constants$pivot
  mindB <- data$constants$mindB
  X <- data$constants$X
  InSS <- data$constants$InSS
  D.cov <- data$constants$D.cov
  res <- data$constants$res
  n.cells.x <- data$constants$n.cells.x
  mobile <- "sigma.u" %in% colnames(mvSamples)
  unknown <- "ID" %in% Rmodel$getVarNames() || (mobile && "n.ind.obs" %in% colnames(mvSamples))
  stopifnot(nrow(data$capture$dB.obs)==data$capture$n.obs)
  if(!unknown){
    stopifnot(length(data$capture$clusterID.obs)==data$capture$n.obs,
              length(unique(data$capture$clusterID.obs))==data$capture$n.ind.obs)
  }
  # Recover the original intercept and verify its prior support for every draw.
  beta0 <- mvSamples[,"alpha"]+mindB-pivot*mvSamples[,"beta1"]
  stopifnot(max(abs(beta0-mvSamples[,"beta0"]))<1e-9,all(beta0>=50 & beta0<=100))
  size <- if(mobile) M.s else M
  pull <- function(v,n) mvSamples2[,paste0(v,"[",seq_len(n),"]"),drop=FALSE]
  member <- pull(if(mobile) "z.s" else "z",size)
  total <- pull("calls",size)
  if(unknown && mobile){
    parents <- pull("callID",M.u)
    ids <- parents[,seq_len(n.calls),drop=FALSE]
    observed <- pull("calls.detected",size)
    lastID <- ids[nrow(ids),]
    stopifnot(all(parents==floor(parents)),all(parents>=1 & parents<=size),
              all(observed==t(apply(ids,1,tabulate,nbins=size))),
              all(mvSamples[,"n.ind.obs"]==rowSums(observed>0)),
              all(parents[nrow(parents),]==Cmodel$callID),
              all(observed[nrow(observed),]==Cmodel$calls.detected))
  }else if(unknown){
    ids <- pull("ID",data$capture$n.obs)
    observed <- pull("calls.detected",size)
    lastID <- ids[nrow(ids),]
    stopifnot(all(ids==floor(ids)),all(ids>=1 & ids<=size),
              all(observed==t(apply(ids,1,tabulate,nbins=size))),
              all(mvSamples[,"n.ind.obs"]==rowSums(observed>0)),
              all(lastID==Cmodel$ID))
    grouped <- aggregateStationary(data$capture$dB.obs,lastID,size,mindB)
    for(v in names(grouped)) stopifnot(max(abs(grouped[[v]]-Cmodel[[v]]))<1e-8)
    stopifnot(all(Cmodel$logProb_history[Cmodel$z==0]==0))
  }else{
    lastID <- data$capture$clusterID.obs
    observed <- matrix(tabulate(lastID,nbins=size),nrow(member),size,byrow=TRUE)
  }
  stopifnot(all(member %in% 0:1), all(member[observed>0]==1),
            all(mvSamples[,"N.ind"]==rowSums(member)),
            all(total[member==0]==0), all(total==floor(total)),
            all(mvSamples[,"N.call"]==rowSums(total)),
            all(total>=observed))
  # Integrate the cell intensities independently for every saved draw.
  slope <- mvSamples[,"D.beta1"]
  exposure <- vapply(slope,function(b) sum(InSS*exp(b*D.cov))*res^2,numeric(1))
  stopifnot(all(abs(mvSamples[,"lambda.ind"]-mvSamples[,"D0"]*exposure)<1e-7))
  weights <- InSS*exp(Cmodel$D.beta1*D.cov)
  prob <- weights/sum(weights)
  stopifnot(max(abs(Cmodel$pi.cell-prob))<1e-10,
            max(abs(Cmodel$cdf.cell-cumsum(prob)))<1e-10,
            abs(Cmodel$pi.denom-sum(weights))<1e-7,
            abs(Cmodel$logProb_N.ind-dpois(Cmodel$N.ind,Cmodel$lambda.ind,log=TRUE))<1e-8)
  positive <- "theta.C" %in% colnames(mvSamples)
  if(positive) stopifnot(all(total[member==1]>=1))
  if(mobile){
    zeros <- constants$zeros
    dB <- Nimdata$dB
    count.lp <- numeric(size)
    active.last <- member[nrow(member),]==1
    count.lp[active.last] <- dpois(Cmodel$calls[active.last],Cmodel$lambda.C,log=TRUE)
    stopifnot(max(abs(count.lp-Cmodel$logProb_calls))<1e-8)
  }else{
    stopifnot(!any(c("calls","N.call","calls.zero") %in% Rmodel$getVarNames()),
              all(Cmodel$logProb_call.factor[Cmodel$z==0]==0))
  }
  cell <- matrix(1,nrow(member),size)
  for(d in 1:2){
    lim <- if(d==1) data$constants$xlim else data$constants$ylim
    coord <- mvSamples2[,paste0("s[",seq_len(size),", ",d,"]"),drop=FALSE]
    stopifnot(all(coord[member==0]==0), all(coord[member==1]>=lim[1]),
              all(coord[member==1]<lim[2]))
    stride <- if(d==1) 1 else n.cells.x
    cell <- cell+stride*floor((coord-lim[1])/res)
  }
  stopifnot(all(InSS[cell[member==1]]==1))
  active <- which(member[nrow(member),]==1)
  expected <- numeric(size)
  expected[active] <- log(prob[cell[nrow(cell),active]]/res^2)
  stopifnot(max(abs(expected-Cmodel$logProb_s[,1]))<1e-8)
  if(mobile){
    active <- pull("z.u",M.u)
    if(unknown){
      for(r in seq_len(nrow(active))){
        counts <- tabulate(parents[r,active[r,]==1],nbins=size)
        stopifnot(all(counts==total[r,]))
      }
    }
    stopifnot(all(active %in% 0:1), all(active[,seq_len(n.calls)]==1),
              all(mvSamples[,"sigma.u"]>0 & mvSamples[,"sigma.u"]<=constants$sigma.u.max),
              all(mvSamples[,"N.call"]==rowSums(active)),
              all(Cmodel$callID[seq_len(n.calls)]==lastID),
              all(tabulate(Cmodel$callID[Cmodel$z.u==1],nbins=size)==Cmodel$calls*Cmodel$z.s))
    # Recompute the final movement and signal densities from raw locations.
    # This also checks that recycled slots have no stale contributions.
    on <- which(Cmodel$z.u==1)
    loc <- Cmodel$u[on,,drop=FALSE]
    center <- Cmodel$s[Cmodel$callID[on],,drop=FALSE]
    move <- rowSums(dnorm(loc,center,Cmodel$sigma.u,log=TRUE))
    dist <- sqrt(outer(loc[,1],X[,1],"-")^2+outer(loc[,2],X[,2],"-")^2)
    mu <- Cmodel$beta0+Cmodel$beta1*dist
    lp <- matrix(pnorm(mindB,mu,Cmodel$sigma.d,log.p=TRUE),nrow=length(on))
    hit <- !zeros[on,,drop=FALSE]
    lp[hit] <- dnorm(dB[on,,drop=FALSE][hit],mu[hit],Cmodel$sigma.d,log=TRUE)
    off <- which(Cmodel$z.u==0)
    if("mu" %in% Rmodel$getVarNames()){
      stopifnot(max(abs(Cmodel$mu[on,,drop=FALSE]-mu))<1e-8,all(Cmodel$mu[off,,drop=FALSE]==0))
    }
    if(!isTRUE(constants$sparse.obs)){
      stopifnot(max(abs(Cmodel$D[on,,drop=FALSE]-dist))<1e-8,all(Cmodel$D[off,,drop=FALSE]==0))
    }
    stopifnot(
              all(Cmodel$logProb_u[off,1]==0), all(Cmodel$logProb_dB[off,1]==0),
              max(abs(move-Cmodel$logProb_u[on,1]))<1e-8,
              max(abs(rowSums(lp)-Cmodel$logProb_dB[on,1]))<1e-8)
  }else{
    # Compare the final grouped likelihood with the raw call histories.
    # Sum the former augmented likelihood over possible missed counts.
    raw <- data$capture$dB.obs
    max.error <- 0
    for(i in which(Cmodel$z==1)){
      y <- raw[lastID==i,,drop=FALSE]
      dist <- sqrt((X[,1]-Cmodel$s[i,1])^2+(X[,2]-Cmodel$s[i,2])^2)
      if(!isTRUE(constants$sparse.obs)) stopifnot(max(abs(dist-Cmodel$D[i,]))<1e-8)
      mu <- Cmodel$beta0+Cmodel$beta1*dist
      lf <- pnorm(data$constants$mindB,mu,Cmodel$sigma.d,log.p=TRUE)
      # Check the error against the full CDF before comparing the cache
      # and raw call histories under the same nondetection approximation.
      skip <- mu < data$constants$mindB-8.3*Cmodel$sigma.d
      stopifnot(all(abs(lf[skip]) < 5.21e-17))
      lf[skip] <- 0
      if(!isTRUE(constants$sparse.obs)) stopifnot(max(abs(lf-Cmodel$logF[i,]))<1e-9)
      k <- nrow(y)
      lambda <- Cmodel$lambda.C
      if(positive){
        theta <- Cmodel$theta.C
        p <- (theta+lambda*(-expm1(sum(lf))))/(theta+lambda)
        hi <- max(1,qnbinom(1e-13,size=theta+k,prob=p,lower.tail=FALSE))
        m <- seq.int(max(k,1),k+hi)
        prior <- dnbinom(m,size=theta,mu=lambda,log=TRUE) -
          pnbinom(0,size=theta,mu=lambda,lower.tail=FALSE,log.p=TRUE)
      }else{
        hi <- qpois(1e-13,lambda*exp(sum(lf)),lower.tail=FALSE)
        m <- seq.int(k,k+hi)
        prior <- dpois(m,lambda,log=TRUE)
      }
      weights <- prior+lchoose(m,k)+(m-k)*sum(lf)
      # Truncating the reference sum leaves a tiny absolute error, even
      # when the true log probability of no detections is exactly zero.
      marginal <- max(weights)+log(sum(exp(weights-max(weights))))
      max.error <- max(max.error,abs(marginal-Cmodel$logProb_call.factor[i]))
      direct <- 0
      for(j in seq_along(mu)){
        seen <- !is.na(y[,j])
        direct <- direct+sum(!seen)*lf[j]+sum(dnorm(y[seen,j],mu[j],Cmodel$sigma.d,log=TRUE))
      }
      if(unknown){
        # Indexed call assignments cancel the factorial in the count factor.
        max.error <- max(max.error,abs(direct+lgamma(k+1)-Cmodel$logProb_history[i]))
      }else{
        if(isTRUE(constants$sparse.obs)){
          max.error <- max(max.error,abs(direct-Cmodel$logProb_history[i]))
        }else{
          max.error <- max(max.error,abs(direct-Cmodel$logProb_n.detect[i,1]))
        }
      }
      stopifnot(isTRUE(all.equal(sum(lf),Cmodel$log.q[i],tolerance=1e-9)))
    }
    message("Largest absolute log likelihood difference: ",signif(max.error,4))
    stopifnot(max.error<1e-9)
  }
  # An inactive center is a point mass, even when the origin is habitat.
  grid <- constants$grid
  cdf <- cumsum(prob)
  stopifnot(all(rAC(1,prob,cdf,grid,0)==0),
            dAC(c(0,0),prob,cdf,grid,0,TRUE)==0,
            dAC(c(1,0),prob,cdf,grid,0,TRUE)==-Inf)
  #The survey limits and the grid can round differently by one unit in
  #the last place. Test both edges using the geometry supplied to dAC.
  lower <- grid[1:2]
  upper <- lower+grid[3]*grid[4:5]
  bounds <- rbind(data$constants$xlim,data$constants$ylim)
  tol <- 16*.Machine$double.eps*pmax(1,abs(lower),abs(upper))
  stopifnot(all(abs(lower-bounds[,1])<=tol),all(abs(upper-bounds[,2])<=tol))
  uniform <- rep(1/length(prob),length(prob))
  for(axis in 1:2){
    point <- lower+grid[3]/2
    point[axis] <- lower[axis]
    stopifnot(is.finite(dAC(point,uniform,cumsum(uniform),grid,1,TRUE)))
    point[axis] <- lower[axis]-tol[axis]
    stopifnot(dAC(point,uniform,cumsum(uniform),grid,1,TRUE)==-Inf)
    point[axis] <- upper[axis]-tol[axis]
    stopifnot(is.finite(dAC(point,uniform,cumsum(uniform),grid,1,TRUE)))
    point[axis] <- upper[axis]
    if((upper[axis]-lower[axis])/grid[3]<grid[axis+3]){
      point[axis] <- upper[axis]+tol[axis]
    }
    stopifnot(dAC(point,uniform,cumsum(uniform),grid,1,TRUE)==-Inf)
  }
  # Compare forward and reverse corrections against the exact count weight.
  for(k in c(0,1,5)){
    for(m in k:(k+15)){
      delta <- lchoose(m+1,k)-lchoose(m,k)
      stopifnot(abs(logCountCorrection(m,m+1,k)-delta)<1e-12,
                abs(logCountCorrection(m+1,m,k)+delta)<1e-12)
    }
  }
  message("DA checks passed for ",nrow(mvSamples)," draws.")
})
