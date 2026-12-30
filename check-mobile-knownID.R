# Rscript --vanilla check-mobile-knownID.R [--compiled] [--sparse [--coarse | --adaptive] | --legacy-obs]
# Use --tiles for the adaptive tile search in the example scripts.
# Replay the location kernel against the full conditional using all recorders.
library(nimble)
source("Nimble Functions mobile knownID.R")
source("init.data.common.R")
source("NimbleModel Acoustic SCR Mobile knownID.R")
nimbleOptions(determinePredictiveNodesInModel=FALSE)
X <- rbind(c(0,0),c(1,0),c(0,1))
y <- rbind(c(63,NA,NA),c(62,61,NA),c(NA,63,NA),matrix(NA,3,3))
constants <- list(fast.obs=!("--legacy-obs" %in% commandArgs(TRUE)),pivot=.4,
                  sigma.u.max=10,M.s=3,M.u=6,J=3,X=X,grid=c(-.5,-.5,.5,4,4),
                  n.cells=16,cellArea=.25,D.cov=rep(0,16),InSS=rep(1,16),
                  mindB=60,zeros=is.na(y))
tiles <- "--tiles" %in% commandArgs(TRUE)
constants$sparse.obs <- constants$fast.obs && (tiles || "--sparse" %in% commandArgs(TRUE))
if(constants$sparse.obs){
  if(tiles){
    constants$aruIndex <- recorder.search(constants,radius.ref=1.8)$constants$aruIndex
    stopifnot(constants$aruIndex[3]<0)
  }else{
    constants$aruIndex <- aruSpatialIndex(X,fine=!("--coarse" %in% commandArgs(TRUE)),
                                         adaptive="--adaptive" %in% commandArgs(TRUE))
  }
  constants$indexSize <- length(constants$aruIndex)
  constants$nHits <- rowSums(!is.na(y))
}
u <- rbind(c(-.08,.04),c(.45,.18),c(1.1,.33),c(.1,.51),c(0,0),c(0,0))
s <- rbind(c(.3,.28),c(.65,.25),c(0,0))
id <- c(1,2,1,1,1,1)
dat <- list(z.s=c(1,1,0),z.u=c(1,1,1,1,0,0),dB=replace(y,is.na(y),0),callID=id)
starts <- list(N.ind=2,s=s,u=u,calls=c(3,1,0),D0=.85,D.beta1=.7,
               alpha=4,beta1=-15,sigma.d=2,sigma.u=.35,lambda.C=1.5)
model <- nimbleModel(NimModel,constants=constants,inits=starts,data=dat,check=FALSE)
saved <- modelValues(model)
resize(saved,1)
score <- function(pt,l,parent){
  mu <- 70-15*sqrt(rowSums(sweep(X,2,pt)^2))
  hit <- !is.na(y[l,])
  sum(dnorm(pt,parent,.35,log=TRUE))+sum(dnorm(y[l,hit],mu[hit],2,log=TRUE))+
    sum(pnorm(60,mu[!hit],2,log.p=TRUE))
}
stopifnot(is.finite(model$calculate()))
modes <- expand.grid(rotate=c(FALSE,TRUE),single=c(FALSE,TRUE))
samplers <- lapply(1:4,function(i) uSampler(model,saved,"u",list(n.calls=3,J=3,mindB=60,
                      rotate=modes$rotate[i],reflect.single=modes$single[i],reflect=TRUE,
                      scale=.22,adaptive=FALSE,adaptUntil=0)))
if("--compiled" %in% commandArgs(TRUE)){
  Rmodel <- model
  model <- compileNimble(Rmodel)
  samplers <- compileNimble(samplers,project=Rmodel)
}
for(i in 1:4){
  sampler <- samplers[[i]]
  rotate <- modes$rotate[i]
  single <- modes$single[i]
  model$u <- u
  model$s <- s
  counts <- matrix(0,4,2)
  for(seed in 1:50){
    if(seed==20) model$s[1,] <- c(0,0) # no reflection axis for call 1
    if(seed==21) model$s[1,] <- c(.21,.31)
    stopifnot(is.finite(model$calculate()))
    loc <- model$u
    set.seed(seed+100)
    for(l in 1:3){
      hit <- which(!is.na(y[l,]))
      center <- X[hit[1],]
      parent <- model$s[id[l],]
      moves <- 1
      if(length(hit)==2){
        moves <- c(moves,4)
      }else{
        if(rotate) moves <- c(moves,2)
        if(single && any(center!=parent)) moves <- c(moves,3)
      }
      for(move in moves){
        pt <- loc[l,]
        if(move==1){
          cand <- rnorm(2,pt,.22)
        }else if(move==2){
          angle <- runif(1,0,2*pi)
          cand <- center+sqrt(sum((pt-center)^2))*c(cos(angle),sin(angle))
        }else{
          # Use the unit normal as an independent construction of the mirror.
          axis <- (if(move==3) parent else X[hit[2],])-center
          normal <- c(-axis[2],axis[1])/sqrt(sum(axis^2))
          cand <- pt-2*normal*sum((pt-center)*normal)
        }
        delta <- score(cand,l,parent)-score(pt,l,parent)
        counts[move,2] <- counts[move,2]+1
        if(delta>0 || log(runif(1))<delta){
          loc[l,] <- cand
          counts[move,1] <- counts[move,1]+1
        }
      }
    }
    set.seed(seed+100)
    sampler$run()
    cached <- model$getLogProb()
    stopifnot(max(abs(loc-model$u))<1e-11,all(model$callID==id),
              abs(cached-model$calculate())<1e-8)
  }
  stopifnot(all(sampler$getRotations()==counts[2,]),
            all(sampler$getSingleReflections()==counts[3,]),
            all(sampler$getReflections()==counts[4,]))
  sampler$reset()
  stopifnot(all(sampler$getSingleReflections()==0),all(sampler$getRotations()==0))
}
message("All four known-ID location updates agree with full likelihood replay.")
