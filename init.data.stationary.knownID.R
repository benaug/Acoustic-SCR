source("init.data.common.R")

# One row per detected call, one column per ARU. Raw histories stay in data.
# Center at the threshold to keep the moments small and additive. A future
# reassignment can subtract one call's contributions and add them elsewhere.
aggregateStationary <- function(dB.obs, callID, M, mindB){
  if(!is.matrix(dB.obs) || nrow(dB.obs)!=length(callID) || !length(callID) ||
     any(!is.finite(callID)) || any(callID!=floor(callID) | callID<1 | callID>M))
    stop("Supply one individual ID in 1:M for each detected call.")
  hit <- !is.na(dB.obs)
  if(any(rowSums(hit)==0) || any(!is.finite(dB.obs[hit])) || any(dB.obs[hit]<mindB))
    stop("Each call needs at least one valid detection at or above mindB.")
  excess <- dB.obs-mindB
  excess[!hit] <- 0
  byID <- function(v){
    out <- matrix(0,M,ncol(dB.obs))
    out[unique(callID),] <- rowsum(v,callID,reorder=FALSE)
    out
  }
  list(calls.detected=tabulate(callID,nbins=M), n.detect=byID(1*hit),
       sum.excess=byID(excess), ss.excess=byID(excess^2))
}

init.data.stationary.knownID <- function(data,M,trim="adaptive",tile.width=NULL,radius.cap=NULL,
                                         radius.ref=NULL,inits=NULL){
  callID <- data$capture$clusterID.obs
  if(M<=length(unique(callID))) stop("Raise M above the number of detected individuals.")
  grouped <- aggregateStationary(data$capture$dB.obs,callID,M,data$constants$mindB)
  z <- as.numeric(grouped$calls.detected>0)
  s <- matrix(0,M,2)
  X <- data$constants$X
  for(i in which(z==1)){
    s[i,] <- colMeans(X[grouped$n.detect[i,]>0,,drop=FALSE])
  }

  s <- init.Dcov(s,z,data$constants$dSS,data$constants$InSS,data$constants$grid)
  d <- data$constants
  search <- recorder.search(d,trim,tile.width,radius.cap,radius.ref,inits,packed=FALSE)
  trimming <- search$trimming
  constants <- c(list(M=M,trim.mode=trimming$trim.mode),acoustic.constants(d),search$constants)
  Nimdata <- c(grouped,list(call.factor=rep(1,M),z=z))
  if(constants$sparse.obs){
    Nimdata$detected <- positive.traps(grouped$n.detect)
    constants$n.detected.cols <- ncol(Nimdata$detected)
    Nimdata$history <- rep(1,M)
  }
  b <- c(list(N.ind=sum(z),s=s,z=z,trimming=trimming,constants=constants,Nimdata=Nimdata),grouped)
  if(!is.null(inits)){
    starts <- acoustic.starts(d,inits,b$N.ind,mean(b$calls.detected[z==1])+1)
    b$constants$pivot <- starts$pivot
    b$Niminits <- c(starts$Niminits,list(s=s))
  }
  b
}
