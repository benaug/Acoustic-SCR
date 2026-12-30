source("init.data.common.R")

# Start with the detected parents and calls active. z.s and z.u are
# membership vectors updated by the N-prior and call samplers.
init.data <- function(data,M.s,M.u){
  dB.obs <- data$capture$dB.obs
  callID.obs <- data$capture$clusterID.obs
  X <- as.matrix(data$constants$X)
  n.u <- nrow(dB.obs)
  if(n.u<1 || length(callID.obs)!=n.u || any(rowSums(!is.na(dB.obs))==0))
    stop("Supply one nonempty detection history per observed call.")
  if(M.u<=n.u) stop("Raise M.u above the observed call count.")
  if(any(callID.obs<1 | callID.obs>M.s) || M.s<=length(unique(callID.obs)))
    stop("Raise M.s and check the individual IDs.")

  u <- matrix(0,M.u,2)
  for(l in seq_len(n.u)){
    detected <- !is.na(dB.obs[l,])
    trps <- X[detected,1:2,drop=FALSE]
    weights <- dB.obs[l,detected]/sum(dB.obs[l,detected])
    u[l,] <- colSums(trps*weights)
    if(nrow(trps)==1) u[l,] <- u[l,]+rnorm(2,0,0.1)
  }
  s <- matrix(0,M.s,2)
  for(i in unique(callID.obs)){
    s[i,] <- colMeans(u[which(callID.obs==i),,drop=FALSE])
    s[i,1] <- min(max(s[i,1],data$constants$xlim[1]),data$constants$xlim[2])
    s[i,2] <- min(max(s[i,2],data$constants$ylim[1]),data$constants$ylim[2])
  }
  calls <- tabulate(callID.obs,nbins=M.s)
  z.s <- as.numeric(calls>0)
  z.u <- as.numeric(seq_len(M.u)<=n.u)
  # Inactive call slots need a legal index even when the likelihood is off.
  callID <- c(callID.obs,rep(1,M.u-n.u))
  list(z.s=z.s,z.u=z.u,N.ind=sum(z.s),callID=callID,s=s,u=u,calls=calls)
}

init.data.mobile.knownID <- function(data,M.s,M.u,trim="adaptive",tile.width=NULL,
                                     radius.cap=NULL,radius.ref=NULL,inits=NULL,fast.obs=TRUE,
                                     sigma.u=NULL){
  active <- init.data(data,M.s,M.u)
  active$s <- init.Dcov(active$s,active$z.s,data$constants$dSS,data$constants$InSS,data$constants$grid)

  # NIMBLE receives a finite placeholder at nondetections and unused call slots.
  dB <- data$capture$dB.obs
  zeros <- is.na(dB)
  dummydB <- 99999
  dB[zeros] <- dummydB
  extra <- M.u-nrow(dB)
  zeros <- rbind(zeros,matrix(TRUE,extra,data$constants$J))
  dB <- rbind(dB,matrix(dummydB,extra,data$constants$J))

  if(!fast.obs){
    trim <- "all"
  }
  d <- data$constants
  search <- recorder.search(d,trim,tile.width,radius.cap,radius.ref,inits)
  if(search$constants$sparse.obs){
    search$constants$nHits <- rowSums(!zeros)
  }
  b <- c(active,list(zeros=zeros,dB=dB),search)
  b$Nimdata <- list(dB=dB,z.s=b$z.s,z.u=b$z.u,callID=b$callID)
  if(!is.null(inits)){
    #Evaluate a supplied movement start after initializing the known-ID call locations.
    if(!is.null(sigma.u)){
      inits$sigma.u <- sigma.u
    }
    starts <- acoustic.starts(d,inits,b$N.ind,mean(b$calls[b$z.s==1]))
    b$constants <- c(list(fast.obs=fast.obs,pivot=starts$pivot,sigma.u.max=10,
                          M.s=M.s,M.u=M.u,zeros=zeros),acoustic.constants(d),search$constants)
    b$Niminits <- c(starts$Niminits,list(s=b$s,u=b$u,calls=b$calls))
  }
  b
}
