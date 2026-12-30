# Run from the repository root with Rscript check-ID.R or Rscript check-ID.R ztNB.
# Use --tiles for the adaptive tile search in the example scripts.
# Add --adaptive with --sparse for the SCR-Dcov row search.
# Add --sparse for indexed observations or --original to check the previous ID sampler.
# Add --coarse with --sparse for the original nine-bin lookup.
# Compare all allocations of three calls to two active labels. A third label
# is inactive. This test does not need the compiler or simulated true IDs.
library(nimble)
zt <- "ztNB" %in% commandArgs(TRUE)
suffix <- if(zt) " ztNB.R" else ".R"
source(paste0("Nimble Functions stationary unknownID",suffix))
source(paste0("NimbleModel Acoustic SCR Stationary unknownID",suffix))
source("init.data.stationary.unknownID.R")
nimbleOptions(determinePredictiveNodesInModel=FALSE)
set.seed(42)

M <- 3
J <- 3
X <- rbind(c(0,0),c(1,0),c(0,1))
cells <- as.matrix(expand.grid(seq(-0.75,1.75,0.5),seq(-0.75,1.75,0.5)))
habitat <- as.numeric(cells[,1]<1.5)
grid <- c(-1,-1,0.5,6,6)
y <- rbind(c(64,NA,NA),c(62,61,NA),c(NA,63,NA))
example <- list(constants=list(X=X,mindB=60,dSS=cells,InSS=habitat,grid=grid),
                capture=list(dB.obs=y,n.obs=nrow(y)))
b <- init.data.stationary.unknownID(example,10,70,-15,2)
stopifnot(all(b$s[b$z==0,]==0),sum(b$calls.detected)==nrow(y))
constants <- list(pivot=0.4,M=M,J=J,mindB=60,X=X,n.cells=nrow(cells),grid=grid,
                  cellArea=0.25,InSS=habitat,D.cov=cells[,2],
                  n.calls=nrow(y),n.hits=length(b$aru),n.stats=1+3*J,
                  first=b$first,aru=b$aru,excess=b$excess)
tiles <- "--tiles" %in% commandArgs(TRUE)
constants$sparse.obs <- (tiles || "--sparse" %in% commandArgs(TRUE))
if(constants$sparse.obs){
  if(tiles){
    constants$aruIndex <- b$constants$aruIndex
    stopifnot(constants$aruIndex[3]<0)
  }else{
    constants$aruIndex <- aruSpatialIndex(X,fine=!("--coarse" %in% commandArgs(TRUE)),
                                         adaptive="--adaptive" %in% commandArgs(TRUE))
  }
  constants$indexSize <- length(constants$aruIndex)
}
starts <- list(N.ind=2,D0=1,D.beta1=0,alpha=4,beta1=-15,sigma.d=2,lambda.C=3,
               s=rbind(c(0.25,0.2),c(0.75,0.2),c(0,0)),ID=c(1,1,2))
if(zt) starts$theta.C <- 1.2
model <- nimbleModel(NimModel,constants=constants,inits=starts,check=FALSE,
                     data=list(history=rep(1,M),call.factor=rep(1,M),z=c(1,1,0)))
weight <- logCountWeight(model)
# Reference likelihood from raw dB histories and a sum over total calls.
# The falling factorial counts assignments of k individually indexed calls.
ll <- matrix(0,2,nrow(y))
count <- matrix(0,2,nrow(y)+1)
for(i in 1:2){
  mu <- 70-15*sqrt(rowSums(sweep(X,2,starts$s[i,])^2))
  miss <- pnorm(60,mu,2,log.p=TRUE)
  for(l in seq_len(nrow(y))){
    hit <- !is.na(y[l,])
    ll[i,l] <- sum(miss[!hit])+sum(dnorm(y[l,hit],mu[hit],2,log=TRUE))
  }
  for(k in 0:nrow(y)){
    m <- seq.int(max(k,as.integer(zt)),500)
    prior <- if(zt) dnbinom(m,size=1.2,mu=3)/(1-dnbinom(0,size=1.2,mu=3)) else dpois(m,3)
    count[i,k+1] <- log(sum(prior*exp(lgamma(m+1)-lgamma(m-k+1)+(m-k)*sum(miss))))
  }
  for(k in 0:(nrow(y)-1)){
    expected <- count[i,k+2]-count[i,k+1]
    actual <- weight$run(k,sum(miss))
    if(!zt) actual <- actual+log(3)
    stopifnot(abs(expected-actual)<1e-9)
  }
}
ids <- as.matrix(expand.grid(rep(list(1:2),nrow(y))))
offset <- numeric(nrow(ids))
for(r in seq_len(nrow(ids))){
  id <- ids[r,]
  model$ID <- id
  k <- tabulate(id,nbins=2)
  raw <- sum(ll[cbind(id,seq_along(id))])+sum(count[cbind(1:2,k+1)])
  offset[r] <- model$calculate()-raw
  stopifnot(all(model$calls.detected==c(k,0)))
}
stopifnot(all(is.finite(offset)),diff(range(offset))<1e-9)
model$ID <- c(1,2,3)
stopifnot(model$calculate()==-Inf)
message("All eight allocations and the inactive-label check passed.")

# Replay Gibbs sweeps with the same uniforms, using the raw-history
# likelihoods and enumerated counts as the independent reference.
saved <- modelValues(model)
resize(saved,1)
update <- if("--original" %in% commandArgs(TRUE)){
  IDSampler(model,saved,"history",constants)
}else{
  IDSamplerFast(model,saved,"history",constants)
}
# Repeat with a gap between active labels. The enumerated scores use
# the same two centers, even when their actual labels change.
for(labels in list(c(1,2),c(1,3))){
  model$z <- as.numeric(seq_len(M) %in% labels)
  locations <- matrix(0,M,2)
  locations[labels,] <- starts$s[1:2,]
  model$s <- locations
  for(seed in 1:32){
    id <- ids[1+(seed-1)%%nrow(ids),]
    model$ID <- labels[id]
    stopifnot(is.finite(model$calculate()))
    set.seed(seed)
    for(l in seq_along(id)){
      k <- tabulate(id[-l],nbins=2)
      logp <- ll[,l]+count[cbind(1:2,k+2)]-count[cbind(1:2,k+1)]
      p <- exp(logp-max(logp))
      id[l] <- rcat(1,p/sum(p))
    }
    set.seed(seed)
    update$run()
    stopifnot(all(model$ID==labels[id]),all(model$calls.detected==tabulate(labels[id],nbins=M)),
              abs(model$getLogProb()-model$calculate())<1e-9)
  }
}
# If just one parent remains, every detected call must stay with it.
model$N.ind <- 1
model$z <- c(0,0,1)
model$s <- rbind(c(0,0),c(0,0),starts$s[2,])
model$ID <- rep(3,nrow(y))
stopifnot(is.finite(model$calculate()))
update$run()
stopifnot(all(model$ID==3),all(model$calls.detected==c(0,0,nrow(y))),
          abs(model$getLogProb()-model$calculate())<1e-9)
model$s <- starts$s
message("Gibbs sweeps matched the enumerated conditionals.")

# Replay the optional center moves against the raw recording histories.
# Change the assignments on the same slot to test dynamic ARU selection.
local({
  target <- "s[1, 1:2]"
  geom <- centerGeometrySampler(model,saved,target,
                                list(i=1,rotate=TRUE,reflect=TRUE,burnin=1))
  nodes <- model$getDependencies(target)
  model$N.ind <- 2
  model$z <- c(1,1,0)
  model$s <- starts$s
  model$D.beta1 <- 0.8
  score <- function(point,rows){
    bin <- floor((point-grid[1:2])/grid[3])
    if(any(bin<0 | bin>=grid[4:5])) return(-Inf)
    cell <- 1+bin[1]+grid[4]*bin[2]
    mu <- 70-15*sqrt(rowSums(sweep(X,2,point)^2))
    miss <- pnorm(60,mu,2,log.p=TRUE)
    # Sum over total calls independently of the model's marginal count code.
    k <- length(rows)
    m <- k:500
    prob <- if(zt) dnbinom(m,size=1.2,mu=3)/(1-dnbinom(0,size=1.2,mu=3)) else dpois(m,3)
    lp <- log(model$pi.cell[cell])+log(sum(prob*choose(m,k)*exp((m-k)*sum(miss))))
    for(l in rows){
      hit <- !is.na(y[l,])
      lp <- lp+sum(miss[!hit])+sum(dnorm(y[l,hit],mu[hit],2,log=TRUE))
    }
    lp
  }
  expected <- numeric(4)
  for(b in 1:121){
    which.move <- (b-1)%%3+1
    rows <- list(1,c(1,3),integer(0))[[which.move]]
    model$ID <- ifelse(seq_len(nrow(y)) %in% rows,1,2)
    point <- c(.25,if(b%%2==0) .35 else -.35)
    model$s[1,] <- point
    stopifnot(is.finite(model$calculate()))
    nimCopy(from=model,to=saved,row=1,nodes=nodes,logProb=TRUE)
    set.seed(8200+b)
    if(which.move<3){
      if(which.move==1){
        angle <- runif(1,0,2*pi)
        cand <- sqrt(sum(point^2))*c(cos(angle),sin(angle))
      }else{
        cand <- point*c(1,-1)
      }
      delta <- score(cand,rows)-score(point,rows)
      take <- delta>0 || log(runif(1))<delta
      if(take) point <- cand
      if(b>1){
        index <- 2*which.move
        expected[(index-1):index] <- expected[(index-1):index]+c(take,1)
      }
    }
    set.seed(8200+b)
    geom$run()
    stopifnot(max(abs(model$s[1,]-point))<1e-10,all(geom$getMoves()==expected),
              abs(model$getLogProb()-model$calculate())<1e-9)
  }
  stopifnot(all(expected[c(1,3)]>0),all(expected[c(1,3)]<expected[c(2,4)]))
  geom$reset()
  stopifnot(all(geom$getMoves()==0))
  model$D.beta1 <- starts$D.beta1
  model$s <- starts$s
  message("Stationary rotations, reflections, counters and cached probabilities passed.")
})

# If all slots have assigned calls, the direct update must leave them intact.
model$z <- rep(1,M)
model$N.ind <- M
model$s[3,] <- c(0.3,0.4)
model$ID <- 1:M
initial <- model$calculate()
stopifnot(is.finite(initial))
refresh <- directIndividualSampler(model,saved,c("N.ind","s"),constants)
refresh$run()
stopifnot(all(model$z==1),model$N.ind==M,all(model$ID==1:M),
          abs(initial-model$calculate())<1e-9)
message("Full-capacity membership check passed.")

# Check the split-merge score against the raw histories and count sum above.
# At full capacity the sampler can still merge. A merge frees a zeroed slot.
sm <- IDSamplerMergeSplit(model,saved,"history",
                          c(constants,list(cluster.ups=5,p.split=0.4,prop.multiplier=1)))
# For fixed anchors and centers, enumerate every allocation of the other
# calls. Independently sum over total counts to include the missed calls.
if(zt){
  check.split <- function(delta,a,b,q){
    n <- length(delta)
    scores <- cbind(rep(0,n),delta)
    odds <- sm$splitOdds(seq_len(n),a,b,c(scores[,1],log(q[1])),c(scores[,2],log(q[2])))
    free <- setdiff(seq_len(n),c(a,b))
    alloc <- matrix(1,2^length(free),n)
    alloc[,b] <- 2
    if(length(free)) alloc[,free] <- as.matrix(expand.grid(rep(list(1:2),length(free))))
    F <- sapply(q,function(miss) vapply(1:n,function(k){
      m <- k:500
      prior <- dnbinom(m,size=model$theta.C,mu=model$lambda.C)/
               (1-dnbinom(0,size=model$theta.C,mu=model$lambda.C))
      log(sum(prior*exp(lgamma(m+1)-lgamma(m-k+1))*miss^(m-k)))
    },numeric(1)))
    target <- apply(alloc,1,function(id){
      sum(scores[cbind(seq_len(n),id)])+F[sum(id==1),1]+F[sum(id==2),2]
    })
    target <- target-max(target)
    target <- target-log(sum(exp(target)))
    # Replay the assignments as on a reverse merge, in call-index order.
    proposal <- apply(alloc,1,function(id){
      lp <- 0
      r <- 0
      for(ii in free){
        lp <- lp+plogis(odds[ii,r+1],lower.tail=id[ii]==2,log.p=TRUE)
        r <- r+(id[ii]==2)
      }
      lp
    })
    stopifnot(max(abs(target-proposal))<1e-9,abs(sum(exp(proposal))-1)<1e-12)
  }
  check.split(c(1,-1),1,2,c(.1,.9))
  check.split(c(.5,0,1),3,1,c(.95,.01))
  check.split(c(-3,0,1,0,4,-2,.5,1),6,3,c(.02,.85))
  check.split(c(-800,0,1,800,2,-1),2,5,c(.99,.01))
  message("Count-aware split probabilities agree with enumerated assignments.")
}
for(i in 1:2){
  score <- sm$callScores(starts$s[i,],seq_len(nrow(y)))
  stopifnot(max(abs(score[1:3]-ll[i,]))<1e-9)
  for(k in 1:3) stopifnot(abs(weight$logFactor(k,score[4])-count[i,k+1])<1e-9)
}
set.seed(144)
for(iter in 1:150){
  sm$run()
  k <- tabulate(model$ID,nbins=M)
  stopifnot(all(model$z==(k>0)),sum(model$z)==model$N.ind,
            all(model$calls.detected==k),all(model$s[model$z==0,]==0))
  cached <- model$getLogProb()
  stopifnot(is.finite(cached),abs(cached-model$calculate())<1e-8)
}
moves <- sm$getMoves()
stopifnot(all(moves[1:2]>0),moves[3]==750,model$N.ind==M+moves[1]-moves[2])
message("Split-merge scores, accepted moves and state checks passed.")

# Independently reconstruct the learned distribution from the monitored IDs.
# Keep the original sampler check above to cover both proposal types.
adaptive <- IDSamplerMergeSplit(model,saved,"history",
    c(constants,list(cluster.ups=5,p.split=0.4,prop.multiplier=1,
                     count.split=zt,adaptive.anchors=TRUE,sm.adapt=100,p.uncertain=0.8,anchor.sd=0.4)))
initial.cdf <- adaptive$getAnchorCDF()
same <- matrix(FALSE,100,3)
set.seed(942)
for(iter in 1:200){
  adaptive$run()
  id <- model$ID
  if(iter<=100) same[iter,] <- id[c(1,1,2)]==id[c(2,3,3)]
  if(iter==100){
    p <- colMeans(same[26:100,])
    w <- p*(1-p)
    stopifnot(sum(w)>0)
    expected.cdf <- cumsum(w)/sum(w)
  }
  if(iter>=100) stopifnot(max(abs(adaptive$getAnchorCDF()-expected.cdf))<1e-12)
  k <- tabulate(id,nbins=M)
  cached <- model$getLogProb()
  stopifnot(all(model$z==(k>0)),all(model$calls.detected==k),model$N.ind==sum(model$z),
            all(model$s[model$z==0,]==0),is.finite(cached),abs(cached-model$calculate())<1e-8)
}
moves <- adaptive$getAnchorMoves()
stopifnot(moves[1,3]==500,sum(moves[2:3,3])==500,all(moves[2:3,3]>0),
          all(colSums(moves[2:3,1:2])>0),all(colSums(moves)==adaptive$getMoves()))
adaptive$reset()
stopifnot(all(adaptive$getAnchorMoves()==0),identical(adaptive$getAnchorCDF(),initial.cdf))
message("Adaptive anchor weights, freeze, state and reset checks passed.")

# A slot that first gains calls near the end of burn-in must not get
# extra adaptation sweeps. With two proposals per batch, the first
# eligible proposal alone cannot complete a batch before the cutoff.
local({
  set.seed(2705)
  target <- "s[1, 1:2]"
  nodes <- model$getDependencies(target)
  control <- list(i=1,grid=grid,xlim=c(-1,2),ylim=c(-1,2),direct=TRUE,
                  adaptInterval=2,adaptUntil=3)
  initial.scale <- 0.5*starts$sigma.d/abs(starts$beta1)
  override <- sSampler(model,saved,target,c(control,list(scale=0.3)))
  stopifnot(override$getScale()==0.3)
  walk <- sSampler(model,saved,target,control)
  model$N.ind <- 1
  model$z <- c(0,1,0)
  model$s <- rbind(c(0,0),starts$s[2,],c(0,0))
  model$ID <- rep(2,nrow(y))
  stopifnot(is.finite(model$calculate()))
  walk$run()
  walk$run()
  model$N.ind <- 2
  model$z <- c(1,1,0)
  model$s <- starts$s
  model$ID <- starts$ID
  stopifnot(is.finite(model$calculate()))
  nimCopy(from=model,to=saved,row=1,nodes=nodes,logProb=TRUE)
  for(i in 1:6){
    walk$run()
    stopifnot(walk$getScale()==initial.scale)
  }
  walk$reset()
  walk$run()
  walk$run()
  tuned <- walk$getScale()
  stopifnot(tuned!=initial.scale)
  for(i in 1:6){
    walk$run()
    stopifnot(walk$getScale()==tuned)
  }
  walk$reset()
  stopifnot(walk$getScale()==initial.scale)

  # A zero-length warmup skips tuning. A one-sweep warmup can tune
  # the walk once, but neither case has enough draws to learn ID pairs.
  for(warmup in 0:1){
    control$adaptUntil <- warmup
    control$adaptInterval <- 1
    walk <- sSampler(model,saved,target,control)
    walk$run()
    tuned <- walk$getScale()
    walk$run()
    stopifnot((tuned==initial.scale)==(warmup==0),walk$getScale()==tuned)
    split <- IDSamplerMergeSplit(model,saved,"history",
             c(constants,list(cluster.ups=2,p.split=.5,prop.multiplier=1,
                              adaptive.anchors=TRUE,sm.adapt=warmup)))
    for(i in 1:3) split$run()
    stopifnot(all(split$getAnchorMoves()[,3]==c(6,0,0)))
    model$N.ind <- 2
    model$z <- c(1,1,0)
    model$s <- starts$s
    model$ID <- starts$ID
    stopifnot(is.finite(model$calculate()))
    nimCopy(from=model,to=saved,row=1,nodes=nodes,logProb=TRUE)
  }
  message("Center tuning, late activation, reset and short burn-ins passed.")
})
