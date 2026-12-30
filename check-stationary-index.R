# Run from the repository root with Rscript check-stationary-index.R.
# The two count models share these detection and miss calculations.
library(nimble)
source("Nimble Functions stationary.R")
source("init.data.stationary.knownID.R")
stopifnot(trim.settings()$trim.mode==1,trim.settings("all")$trim.mode==0,
          inherits(try(trim.settings("fixed"),silent=TRUE),"try-error"),
          inherits(try(trim.settings(tile.width=0),silent=TRUE),"try-error"),
          inherits(try(trim.settings(radius.cap=NA),silent=TRUE),"try-error"))
settings <- trim.settings()
settings$mindB <- 60
settings$indexed <- TRUE
draws <- cbind(beta0=rep(70,4),beta1=c(-15,-10,-8,0),sigma.d=rep(2,4))
stopifnot(check.radius.cap(draws,settings)$share.above==0.5,
          is.null(check.radius.cap(draws,trim.settings("all"))))
report <- check.radius.cap(draws,settings,burnin=1)
stopifnot(abs(report$radius.median-26.6/8)<1e-12,report$share.above==2/3,
          inherits(try(check.radius.cap(draws,settings,burnin=4),silent=TRUE),"try-error"))

# A five-tile reference radius with three times that range in the index.
starts <- list(beta0=70,beta1=-15,sigma.d=2)
r <- 26.6/15
auto <- trim.settings(inits=starts,mindB=60)
wide <- trim.settings(inits=starts,mindB=60,tile.width=1)
short <- trim.settings(inits=starts,mindB=60,radius.cap=2)
common <- trim.settings(inits=starts,mindB=60,radius.ref=2.5)
zero <- suppressWarnings(trim.settings(inits=starts,mindB=90))
stopifnot(abs(auto$radius.ref-r)<1e-12,abs(auto$tile.width-r/5)<1e-12,
          abs(auto$radius.cap-3*r)<1e-12,wide$tile.width==1,wide$radius.cap==auto$radius.cap,
          short$radius.cap==2,short$tile.width==auto$tile.width,
          common$tile.width==0.5,common$radius.cap==7.5,
          zero$tile.width==0.5,zero$radius.cap==3,
          inherits(try(trim.settings(radius.ref=0),silent=TRUE),"try-error"),
          inherits(try(trim.settings(inits=starts[-1],mindB=60),silent=TRUE),"try-error"),
          inherits(try(trim.settings(inits=modifyList(starts,list(beta1=0)),mindB=60),
                       silent=TRUE),"try-error"))

# Check the resolved geometry reaches the index and changes with map units.
example <- list(constants=list(X=rbind(c(0,0),c(1,0)),J=2,mindB=60,
                               xlim=c(-1,2),ylim=c(-1,2),grid=c(-1,-1,3,1,1),
                               dSS=matrix(c(0.5,0.5),1),InSS=1),
                capture=list(clusterID.obs=1,dB.obs=matrix(c(62,NA),1)))
b <- init.data.stationary.knownID(example,3,inits=starts)
manual <- init.data.stationary.knownID(example,3,tile.width=auto$tile.width,
                                       radius.cap=auto$radius.cap)
all.aru <- init.data.stationary.knownID(example,3,trim="all",inits=starts)
stopifnot(identical(b$constants$tile.info,manual$constants$tile.info),
          identical(b$constants$trap.order,manual$constants$trap.order),
          b$constants$tile.info[3]==auto$tile.width,b$constants$tile.info[6]==auto$radius.cap^2,
          is.null(all.aru$constants$tile.info),identical(b$s,all.aru$s))
# Both formats use the same tile bounds and cap, including the no-index fallback.
packed <- recorder.search(example$constants,inits=starts)
override <- recorder.search(example$constants,radius.ref=2.5,inits=starts)
fallback <- suppressWarnings(recorder.search(example$constants,radius.ref=0.001))
stopifnot(identical(packed$trimming,b$trimming),
          packed$constants$aruIndex[3]==-auto$tile.width,
          packed$constants$aruIndex[6]==auto$radius.cap^2,
          override$trimming$radius.ref==2.5,override$constants$aruIndex[3]==-0.5,
          override$constants$aruIndex[6]==7.5^2,!fallback$trimming$indexed,
          aruRange(c(0,0),fallback$constants$aruIndex,70,-15,43.4)[1]==0,
          !recorder.search(example$constants,trim="all")$constants$sparse.obs)
scaled <- trim.settings(inits=modifyList(starts,list(beta1=-1.5)),mindB=60)
stopifnot(abs(scaled$tile.width/auto$tile.width-10)<1e-12,
          abs(scaled$radius.cap/auto$radius.cap-10)<1e-12)
message("Automatic radius, independent overrides, map units and fallback settings passed.")
set.seed(3218)
arrays <- list(as.matrix(expand.grid(0:10,0:10)),
               cbind(runif(140,-8,8),runif(140,-3,3)),
               cbind(rep(2,60),seq(-12,12,length.out=60)),
               rbind(matrix(0,60,2),c(10,10)))
for(mode in c("coarse","fine","adaptive","tile")) for(X in arrays){
  fine <- mode!="coarse"
  storage.mode(X) <- "double"
  J <- nrow(X)
  index <- aruSpatialIndex(X,fine=fine)
  # The local list must cover the whole search disk, even at bin edges.
  radius <- index[6]
  width <- index[3]
  stopifnot(width==radius/(if(fine) 4 else 1))
  for(b in seq_len(index[4]*index[5])){
    corner <- index[1:2]+width*c((b-1)%%index[4],(b-1)%/%index[4])
    d <- pmax(abs(sweep(X,2,corner+width/2))-width/2,0)
    required <- which(rowSums(d*d)<(radius*(1-1e-10))^2)
    lo <- index[6+b]
    hi <- index[7+b]-1
    ids <- if(lo<=hi) index[lo:hi] else numeric()
    stopifnot(all(required %in% ids),all(ids>=1 & ids<=J),all(diff(ids)>0))
  }
  # Just inside the cutoff, on the cutoff and beyond it.
  for(delta in c(-1e-8,0,1e-8)){
    slope <- -(10+8.3*2)/(radius+delta)
    span <- stationaryRange(index[1:2],index,70,slope,60-8.3*2)
    stopifnot((span[1]==0)==(delta>=0))
  }
  edge <- index[1:2]+index[3]
  if(mode=="tile"){
    tiles <- make.tile.index(X,c(-10,10),c(-10,10),rep(1,J),0.5,0.5,3)
    index <- stationaryTileIndex(X,c(-10,10),c(-10,10),0.5,3)
    edge <- c(1,0)
    # As the radius grows, the retained IDs must be successively longer
    # prefixes of the same list. Compare to direct distances to the tile.
    for(s in list(c(-10,-10),c(0,0),c(0.49,0.49),c(9.5,9.5))){
      corner <- floor(s/0.5)*0.5
      dx <- pmax(0,corner[1]-X[,1],X[,1]-corner[1]-0.5)
      dy <- pmax(0,corner[2]-X[,2],X[,2]-corner[2]-0.5)
      previous <- numeric()
      for(r in c(0.25,1,1.773,2.99)){
        span <- stationaryRange(s,index,70,-26.6/r,60-8.3*2)
        stopifnot(span[1]>0)
        ids <- if(span[1]<=span[2]) index[span[1]:span[2]] else numeric()
        stopifnot(identical(ids[seq_along(previous)],previous),
                  identical(sort(as.integer(ids)),which(dx*dx+dy*dy<=r*r)))
        previous <- ids
      }
    }
    for(s in list(c(10,5),c(0,-10.001),c(15,15))){
      stopifnot(stationaryRange(s,index,70,-15,43.4)[1]==0)
    }
    for(slope in c(-8,0,1)){
      stopifnot(stationaryRange(c(1,1),index,70,slope,43.4)[1]==0)
    }
  }
  if(mode=="adaptive"){
    index <- aruSpatialIndex(X,adaptive=TRUE)
    # Include an exact circular boundary, no neighbors, repeated locations
    # and a radius beyond the largest fixed list.
    for(s in list(X[1,]+c(1,0),X[nrow(X),],c(100,100))){
      for(slope in c(-100,-(10+8.3*2),-0.01,0)){
        ids <- adaptiveARUs(s,X,index,70,slope,60-8.3*2)
        r <- if(slope==0) Inf else (10+8.3*2+1e-10)/(-slope)
        ref <- which(rowSums(sweep(X,2,s)^2)<=r*r)
        stopifnot(identical(as.integer(sort(ids[1+seq_len(ids[1])])),ref))
      }
    }
  }
  for(i in 1:100){
    # Include bin edges, empty neighborhoods and centers outside the array.
    s <- if(i<=3) edge+c(-1e-10,0,1e-10)[i] else runif(2,-12,12)
    dist <- GetD(s,X,1)
    x <- numeric(J)
    if(i%%3!=0) x[which.min(dist)] <- 3
    if(i%%3==2) x[which.max(dist)] <- 1
    k <- max(x)
    if(mode=="tile"){
      detected <- positive.traps(matrix(x,nrow=1))[1,]
      stopifnot(detected[1]==sum(x>0),all(detected[1+seq_len(detected[1])]==which(x>0)))
    }
    excess <- 5*x
    ss <- 25*x+2*(x>1)
    for(slope in c(-50,-(10+8.3*2)/radius,-0.05,0)){
      lf <- logMissARU(dist,70,slope,2,60,1)
      near <- localMissARU(s,X,index,70,slope,2,60)
      lp <- dStationary(x,k,excess,ss,dist,70,slope,2,60,lf,1,TRUE)
      ans <- stationaryLocal(s,X,index,x,k,excess,ss,70,slope,2,60,1)
      scalar <- stationaryScalar(s,X,index,x,k,excess,ss,70,slope,2,60,1,sum(x))
      if(mode=="tile"){
        current <- localAcoustic(s,X,tiles$trap.order,tiles$tile.info,detected,
                                 x,k,excess,ss,70,slope,2,60,1)
        stopifnot(abs(current[1]-sum(lf))<1e-9,abs(current[2]-lp)<1e-9)
      }
      off <- stationaryScalar(s,X,index,x,k,excess,ss,70,slope,2,60,0,sum(x))
      inactive <- stationaryLocal(s,X,index,x,k,excess,ss,70,slope,2,60,0)
      stopifnot(max(abs(scalar-ans))<1e-9,identical(off,inactive))
      stopifnot(max(abs(lf-near))<1e-10,abs(sum(lf)-ans[1])<1e-9,
                abs(lp-ans[2])<1e-9,inactive[1]==0,
                inactive[2]==(if(k==0) 0 else -Inf))
    }
  }
}
message("Scalar, vector and full stationary likelihoods agree for 6,400 configurations across all four searches.")
message("The adaptive known-ID likelihood passed 1,600 dense comparisons.")
