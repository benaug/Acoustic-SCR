# Run Rscript check-mobile-ID.R from the repository root. Add --compiled
# Use --tiles for the adaptive tile search in the example scripts.
# to compare a split-merge chain with all ten possible partitions below.
# Add --collapsed as well to integrate lambda.C and test its conditional draw.
# Add --sparse to test spatial indexing and its fallback to a full scan.
# Add --full-grid to use the original grid calculation in the split-merge checks.
fast.grid <- !("--full-grid" %in% commandArgs(TRUE))
# Add --adaptive with --sparse for the SCR-Dcov row search.
# Add --coarse with --sparse to test the original nine-bin lookup.
collapsed <- "--collapsed" %in% commandArgs(TRUE)
library(nimble)
source("Nimble Functions mobile unknownID.R")
source("NimbleModel Acoustic SCR Mobile unknownID.R")
source("init.data.mobile.unknownID.R")
nimbleOptions(determinePredictiveNodesInModel=FALSE)
set.seed(713)
M.s <- 3
M.u <- 6
n.calls <- 3
X <- rbind(c(0,0),c(1,0),c(0,1))
grid <- c(-0.5,-0.5,0.5,4,4)
cells <- as.matrix(expand.grid(seq(-.25,1.25,.5),seq(-.25,1.25,.5)))
habitat <- as.numeric(cells[,1]<1 | cells[,2]>.5)
y <- rbind(c(63,NA,NA),c(62,61,NA),c(NA,63,NA))
example <- list(constants=list(X=X,J=3,mindB=60,dSS=cells,InSS=habitat,grid=grid,
                               res=.5,xlim=c(-.5,1.5),ylim=c(-.5,1.5)),
                capture=list(dB.obs=y,n.obs=n.calls))
# No truth or observed identities are supplied.
b <- init.data.mobile.unknownID(example,8,M.u,.3)
stopifnot(all(b$s[b$z.s==0,]==0),sum(b$calls)==n.calls,all(b$z.u==c(1,1,1,0,0,0)))
constants <- list(fast.obs=!("--legacy-obs" %in% commandArgs(TRUE)),pivot=.4,sigma.u.max=10,M.s=M.s,M.u=M.u,n.calls=n.calls,
                  J=3,X=X,grid=grid,n.cells=nrow(cells),cellArea=.25,
                  D.cov=cells[,1],InSS=habitat,mindB=60,zeros=b$zeros)
tiles <- "--tiles" %in% commandArgs(TRUE)
constants$sparse.obs <- constants$fast.obs && (tiles || "--sparse" %in% commandArgs(TRUE))
if(constants$sparse.obs){
  if(tiles){
    constants$aruIndex <- b$constants$aruIndex
    stopifnot(constants$aruIndex[3]<0)
  }else{
    constants$aruIndex <- aruSpatialIndex(X,fine=!("--coarse" %in% commandArgs(TRUE)),
                                         adaptive="--adaptive" %in% commandArgs(TRUE))
  }
  constants$indexSize <- length(constants$aruIndex)
  constants$nHits <- rowSums(!b$zeros)
}
# Include a missed call and two unused slots. One call lies outside habitat.
u <- rbind(c(-.08,.04),c(.45,.18),c(1.10,.33),c(.1,.51),c(0,0),c(0,0))
s <- rbind(c(.2,.15),c(.68,.15),c(0,0))
starts <- list(N.ind=2,s=s,u=u,calls=c(3,1,0),callID=c(1,2,1,1,1,1))
dat <- list(z.s=c(1,1,0),z.u=c(1,1,1,1,0,0),dB=b$dB,D0=.85,D.beta1=.7,
            alpha=4,beta1=-15,sigma.d=2,sigma.u=.35,lambda.C=1.5)
model <- nimbleModel(NimModel,constants=constants,inits=c(starts,list(lambda.C=dat$lambda.C)),
                     data=dat[names(dat)!="lambda.C"],check=FALSE)
stopifnot(is.finite(model$calculate()))
saved <- modelValues(model)
resize(saved,1)
check.state <- function(){
  active <- model$z.u==1
  k <- tabulate(model$callID[1:n.calls],nbins=M.s)
  total <- tabulate(model$callID[active],nbins=M.s)
  lp <- model$getLogProb()
  stopifnot(all(model$calls.detected==k),all(model$calls==total),
            model$n.ind.obs==sum(k>0),model$N.ind==sum(model$z.s),
            all(model$z.s[total>0]==1),all(model$s[model$z.s==0,]==0),
            all(model$u==u),is.finite(lp),abs(lp-model$calculate())<1e-8)
}
# Enumerate assignments to the two active parents. The missed call keeps
# its label. Multiply by m! for each parent's indexed call allocations.
alloc <- as.matrix(expand.grid(rep(list(1:2),n.calls)))
weight <- apply(alloc,1,function(a){
  id <- c(a,1)
  m <- tabulate(id,2)
  prod(dpois(m,dat$lambda.C)*factorial(m))*prod(dnorm(u[1:4,],s[id,],dat$sigma.u))
})
gibbs <- IDSampler(model,saved,"calls",constants)
for(seed in 1:15){
  id <- model$callID
  set.seed(seed)
  for(l in 1:n.calls){
    ok <- rowSums(sweep(alloc[,-l],2,id[setdiff(1:n.calls,l)],"!="))==0
    w <- c(sum(weight[ok & alloc[,l]==1]),sum(weight[ok & alloc[,l]==2]),0)
    id[l] <- rcat(1,prob=w/sum(w))
  }
  set.seed(seed)
  gibbs$run()
  stopifnot(all(id==model$callID))
  check.state()
}
message("Detected-call Gibbs draws agree with enumeration.")

# Integrate each group's product of movement densities directly by
# numerical integration along the two axes of each habitat cell.
intensity <- dat$D0*habitat*exp(dat$D.beta1*cells[,1])
Z <- function(rows){
  one <- function(x,axis){
    v <- u[rows,axis]
    integrate(function(t) vapply(t,function(a) prod(dnorm(v,a,dat$sigma.u)),numeric(1)),
              x-.25,x+.25,rel.tol=1e-11)$value
  }
  exp(-dat$lambda.C)*sum(intensity*apply(cells,1,function(cen) one(cen[1],1)*one(cen[2],2)))
}
sets <- unlist(lapply(1:4,function(n) combn(1:4,n,simplify=FALSE)),recursive=FALSE)
key <- function(rows) paste(sort(rows),collapse="")
z <- setNames(vapply(sets,Z,numeric(1)),vapply(sets,key,character(1)))
for(rows in sets){
  if(length(rows)>1){
    for(a in sets){
      if(all(a %in% rows) && length(a)<length(rows)){
        h <- setdiff(rows,a)
        ref <- log(z[key(a)]*z[key(h)]/z[key(rows)])
        overlap <- function(v) logCenterOverlap(colMeans(u[v,,drop=FALSE]),
                                                dat$sigma.u/sqrt(length(v)),model$pi.cell,grid,fast.grid)
        ratio <- mobileSplitRatio(length(a),length(h),colMeans(u[a,,drop=FALSE]),
                                  colMeans(u[h,,drop=FALSE]),dat$sigma.u,
                                  model$lambda.ind,-dat$lambda.C,overlap(a),overlap(h),overlap(rows))
        stopifnot(abs(ref-ratio)<1e-8)
      }
    }
  }
}
message("Integrated split ratios agree with independent quadrature.")
# Check the gamma CDF correction even where the prior cuts off appreciable mass.
call.mass <- function(N,K,upper){
  integrate(function(r) r^K*exp(-N*r),0,upper,rel.tol=1e-11)$value
}
for(upper in c(.25,2,100)) for(N in 1:3){
  ref <- log(call.mass(N+1,4,upper)/call.mass(N,4,upper))
  stopifnot(abs(mobileLogCallRatio(N,4,upper)-ref)<1e-9)
}
# Start at capacity, with a detected call assigned to every active parent.
model$N.ind <- 3
model$z.s <- rep(1,3)
model$callID <- c(1,2,3,1,1,1)
model$calls <- c(2,1,1)
model$s[3,] <- c(.82,.4)
stopifnot(is.finite(model$calculate()))
control <- c(constants,list(cluster.ups=4,fast.grid=fast.grid))
sm <- IDSamplerMergeSplit(model,saved,"calls",control)
set.seed(916)
for(i in 1:80){
  sm$run()
  check.state()
}
moves <- sm$getMoves()
stopifnot(all(moves[1:2]>0),moves[3]==320,model$N.ind==3+moves[1]-moves[2])
sm$reset()
stopifnot(all(sm$getMoves()==0))
message("Split-merge state, cache and reset checks passed.")

# Moving the missed call across two unused slots must preserve the
# allocation path, even after a label is emptied and reused in a sweep.
perm <- c(1:3,6,5,4)
reference <- list(id=model$callID,s=model$s,z=model$z.s)
u <- u[perm,]
model$u <- u
model$z.u <- dat$z.u[perm]
model$N.ind <- 3
model$z.s <- rep(1,3)
model$s <- s
model$s[3,] <- c(.82,.4)
model$callID <- c(1,2,3,1,1,1)
model$calls <- c(2,1,1)
stopifnot(is.finite(model$calculate()))
set.seed(916)
for(i in 1:80){
  sm$run()
  check.state()
}
stopifnot(all(moves==sm$getMoves()),all(reference$id==model$callID[perm]),
          all(reference$s==model$s),all(reference$z==model$z.s))
u <- u[perm,]
model$u <- u
model$z.u <- dat$z.u
model$callID <- model$callID[perm]
sm$reset()
stopifnot(is.finite(model$calculate()))
message("Split-merge assignments agree across gaps in the active call slots.")

if("--compiled" %in% commandArgs(TRUE)){
  # With only this kernel, each active group retains a detected anchor.
  # Enumerate the five partitions of three detections and every placement
  # of the missed call among their occupied groups.
  partitions <- c("1111","1121","1122","1211","1212","1221","1222","1231","1232","1233")
  exact <- vapply(strsplit(partitions,""),function(ids){
    weight <- prod(vapply(split(1:4,ids),function(rows) z[key(rows)],numeric(1)))
    if(collapsed){
      N <- length(unique(ids))
      weight <- weight*exp(N*dat$lambda.C)*call.mass(N,4,100)
    }
    weight
  },numeric(1))
  exact <- exact/sum(exact)
  conf <- configureMCMC(model,nodes=character(),monitors=c("callID","lambda.C"),useConjugacy=FALSE)
  target <- if(collapsed) c("calls","lambda.C") else "calls"
  conf$addSampler(target=target,type="IDSamplerMergeSplit",
                  control=c(control,list(collapse.rate=collapsed)),silent=TRUE)
  chain <- buildMCMC(conf)
  Cmodel <- compileNimble(model)
  Cchain <- compileNimble(chain,project=model)
  set.seed(7571)
  Cchain$run(101000,progressBar=FALSE)
  id <- as.matrix(Cchain$mvSamples)[1001:101000,paste0("callID[",1:4,"]")]
  obs <- apply(id,1,function(v) paste(match(v,unique(v)),collapse=""))
  stopifnot(all(obs %in% partitions))
  if(collapsed){
    N <- apply(id,1,function(x) length(unique(x)))
    rate <- as.matrix(Cchain$mvSamples)[1001:101000,"lambda.C"]
    q <- pgamma(rate,5,rate=N)/pgamma(100,5,rate=N)
    stopifnot(all(diff(rate)!=0),all(abs(tapply(q,N,mean)-.5)<.02))
  }
  est <- as.numeric(table(factor(obs,levels=partitions)))/length(obs)
  se <- vapply(partitions,function(p) sd(colMeans(matrix(obs==p,500)))/sqrt(200),numeric(1))
  print(data.frame(partitions,exact,est,se),row.names=FALSE)
  stopifnot(all(abs(exact-est)<5*se+.0001),abs(Cmodel$getLogProb()-Cmodel$calculate())<1e-8)
  message("Compiled partition frequencies agree with quadrature.")
}

# Replay the fixed-parent and joint updates against independent normal densities and the
# raw thresholded recordings. Include a gap in the active labels.
model$N.ind <- 2
model$z.s <- c(1,0,1)
model$s <- s[c(1,3,2),]
model$callID <- c(1,3,1,1,1,1)
model$calls <- c(3,0,1)
stopifnot(is.finite(model$calculate()))
parents <- c(1L,3L)
score <- function(pt,l,labels=parents){
  p <- apply(model$s[labels,,drop=FALSE],1,function(center) prod(dnorm(pt,center,dat$sigma.u)))
  mu <- model$beta0+dat$beta1*sqrt(rowSums(sweep(X,2,pt)^2))
  hit <- !is.na(y[l,])
  seen <- sum(dnorm(y[l,hit],mu[hit],dat$sigma.d,log=TRUE))
  missed <- sum(pnorm(60,mu[!hit],dat$sigma.d,log.p=TRUE))
  list(p=p/sum(p),upper=log(sum(p))+seen,full=log(sum(p))+seen+missed)
}
replay.u <- model$u
for(reflect in c(FALSE,TRUE)) for(mode in 0:4){
  joint.ID <- mode>0
  rotate <- mode %in% c(2,4)
  fast <- mode>=3
  model$u <- replay.u
  model$callID <- c(1,3,1,1,1,1)
  model$calls <- c(3,0,1)
  stopifnot(is.finite(model$calculate()))
  joint <- uSampler(model,saved,"u",list(n.calls=n.calls,J=nrow(X),mindB=60,
                    joint.ID=joint.ID,fast.ID=fast,rotate=rotate,reflect=reflect,
                    scale=.22,adaptive=FALSE,adaptUntil=0))
  rotations <- c(0,0)
  reflections <- c(0,0)
  accepted <- numeric(n.calls)
  early <- 0
  changed.on.reject <- 0
  for(seed in 1:60){
    location <- model$u
    id <- model$callID
    set.seed(seed+500)
    for(l in 1:n.calls){
      hits <- which(!is.na(y[l,]))
      labels <- if(joint.ID) parents else id[l]
      mirror <- reflect && length(hits)==2
      for(move in seq_len(1+(mirror || (rotate && length(hits)==1)))){
        if(move==1){
          cand <- rnorm(2,location[l,],.22)
        }else if(mirror){
          # Independent construction using projection onto the recorder line.
          origin <- X[hits[1],]
          axis <- X[hits[2],]-origin
          foot <- origin+axis*sum((location[l,]-origin)*axis)/sum(axis^2)
          cand <- 2*foot-location[l,]
          reflections[2] <- reflections[2]+1
        }else{
          center <- X[hits,]
          angle <- runif(1,0,2*pi)
          cand <- center+sqrt(sum((location[l,]-center)^2))*c(cos(angle),sin(angle))
          rotations[2] <- rotations[2]+1
        }
        old <- score(location[l,],l,labels)
        new <- score(cand,l,labels)
        take <- TRUE
        if(new$upper<=old$full || new$full<=old$full){
          threshold <- old$full+log(runif(1))
          take <- threshold<new$full
          if(move==1) early <- early+(threshold>=new$upper)
        }
        if(take){
          location[l,] <- cand
          if(move==1) accepted[l] <- accepted[l]+1 else if(mirror){
            reflections[1] <- reflections[1]+1
          }else rotations[1] <- rotations[1]+1
        }
      }
      if(joint.ID){
        pick <- parents[rcat(1,score(location[l,],l)$p)]
        changed.on.reject <- changed.on.reject+(all(location[l,]==model$u[l,]) && pick!=id[l])
        id[l] <- pick
      }
    }
    set.seed(seed+500)
    joint$run()
    cached <- model$getLogProb()
    k <- tabulate(id[1:n.calls],M.s)
    stopifnot(max(abs(location-model$u))<1e-12,all(model$callID==id),
              all(model$calls==tabulate(id[1:4],M.s)),all(model$calls.detected==k),
              model$n.ind.obs==sum(k>0),model$N.ind==sum(model$z.s),abs(cached-model$calculate())<1e-8)
  }
  stopifnot(all(accepted>0),early>0,!joint.ID || changed.on.reject>0,
            max(abs(joint$getAcceptance()-accepted/60))<1e-12,
            abs(joint$getEarlyRejection()-early/(60*n.calls))<1e-12)
  stopifnot(all(joint$getRotations()==rotations),!rotate || rotations[1]>0)
  stopifnot(all(joint$getReflections()==reflections),
            !reflect || (reflections[1]>0 && reflections[1]<reflections[2]))
  if(joint.ID){
    # Compare the final draw probabilities and the unnormalized mixture sum.
    # Inspect the cache after the sweep has populated the active coordinates.
    point <- model$u[1,]
    prec <- .5/dat$sigma.u^2
    weights <- joint$parentWeights(point,parents,prec)
    raw <- exp(-prec*rowSums(sweep(model$s[parents,,drop=FALSE],2,point)^2))
    prob <- weights[1:2]
    if(fast) prob <- prob/weights[4]
    stopifnot(max(abs(prob-raw/sum(raw)))<1e-12,abs(weights[3]-log(sum(raw)))<1e-12,
              joint$parentWeights(c(100,200),1L,.5)[1]==1)
  }
  joint$reset()
  stopifnot(all(joint$getAcceptance()==0),joint$getEarlyRejection()==0,
            all(joint$getRotations()==0),all(joint$getReflections()==0))
}
warm <- uSampler(model,saved,"u",list(n.calls=n.calls,J=nrow(X),mindB=60,
                 joint.ID=TRUE,fast.ID=TRUE,rotate=TRUE,reflect=TRUE,scale=.22,passes=2,adaptive=FALSE,adaptUntil=2))
for(i in 1:3) warm$run()
stopifnot(warm$getRotations()[2]==4,warm$getReflections()[2]==2,abs(model$getLogProb()-model$calculate())<1e-8)
message("Fixed-parent and joint draws agree with independent likelihoods, including rotations and reflections.")

# Recompute far detections, misses at either side of the cutoff and
# inactive rows using the cached-mean and distance-only likelihoods.
stopifnot(("mu" %in% model$getVarNames())==!constants$fast.obs)
for(slope in c(-15,-1,0)){
  D <- c(0,.35,1.7,10,100,((70-60+8.3*2)/15)+c(-1e-8,0,1e-8))
  readings <- rep(62,length(D))
  zeros <- as.numeric(seq_along(D)!=4)
  for(active in 0:1){
    expected <- ddBmobile(readings,70+slope*D,zeros,2,60,active,TRUE)
    got <- ddBmobileD(readings,D,70,slope,zeros,2,60,active,TRUE)
    stopifnot(abs(expected-got)<1e-10)
  }
}

# Check an entire family's running threshold, including a rejected proposal
# followed by a retained call reusing the same scratch slot.
baseline <- missedCallProposal(model,nrow(X),60,3,FALSE)
screened <- missedCallProposal(model,nrow(X),60,3,TRUE)
for(pt in list(c(0,0),c(.2,.6),c(1,1),c(5,5))){
  full <- baseline$run(2,pt,-Inf,0)
  stopifnot(abs(screened$run(2,pt,-Inf,0)-full)<1e-12)
  for(prev in c(0,-.75)){
    for(level in c(-.02,-1,-5,-50)){
      if(prev>level){
        proposed <- screened$run(2,pt,level,prev)
        stopifnot((prev+full>level)==(prev+proposed>level))
        if(prev+proposed>level) stopifnot(abs(proposed-full)<1e-12)
      }
    }
  }
}
stopifnot(screened$run(2,c(0,0),-.1,0)==-Inf)
pt <- c(1.3,.95)
full <- baseline$run(2,pt,-Inf,0)
stopifnot(abs(screened$run(2,pt,-Inf,0)-full)<1e-12)
screened$activate(2,4,1)
dist4 <- sqrt(rowSums(sweep(X,2,pt)^2))
if(!constants$sparse.obs) stopifnot(max(abs(model$D[4,]-dist4))<1e-12)
stopifnot(abs(model$logProb_dB[4,1]-full)<1e-12)
if(!constants$fast.obs) stopifnot(max(abs(model$mu[4,]-(model$beta0+model$beta1*dist4)))<1e-12)
stopifnot(abs(model$getLogProb()-model$calculate())<1e-8)
message("Distance likelihood, family thinning and cache checks passed.")

# Exercise the spatial lookup on regular, irregular, empty and boundary
# bins. The dense likelihood includes every hit, even a very distant one.
if(constants$sparse.obs){
  set.seed(913)
  arrays <- list(as.matrix(expand.grid(0:10,0:10)),
                 cbind(runif(150,-7,7),runif(150,-4,4)),
                 cbind(rep(5,40),seq(-10,10,length.out=40)),
                 rbind(matrix(0,60,2),c(10,10)))
  for(coords in arrays){
    storage.mode(coords) <- "double"
    if(tiles){
      limits <- c(-11,11)
      lookup <- recorder.search(list(X=coords,xlim=limits,ylim=limits,mindB=60),
                                 radius.ref=1.8)$constants$aruIndex
    }else{
      lookup <- mobileARUindex(coords,fine=!("--coarse" %in% commandArgs(TRUE)),
                               adaptive="--adaptive" %in% commandArgs(TRUE))
    }
    J <- nrow(coords)
    # Use the same reference bin edges and slopes for both searches.
    bins <- mobileARUindex(coords,fine=!("--coarse" %in% commandArgs(TRUE)))
    width <- bins[3]
    readings <- runif(J,60,73)
    for(i in 1:100){
      pt <- if(i<=3) bins[1:2]+width+c(-1e-10,0,1e-10)[i] else runif(2,-12,12)
      distances <- GetD(pt,coords,1)
      for(slope in c(-50,-(10+8.3*2)/bins[6],-.1,0)){
        misses <- rep(1,J)
        if(i%%3==1) misses[which.min(distances)] <- 0
        if(i%%3==2) misses[c(which.min(distances),which.max(distances))] <- 0
        nHit <- sum(!misses)
        exact <- ddBmobileD(readings,distances,70,slope,misses,2,60,1,TRUE)
        localLP <- ddBmobileLocal(readings,pt,coords,lookup,nHit,70,slope,misses,2,60,1,TRUE)
        stopifnot(abs(exact-localLP)<1e-9,
                  ddBmobileLocal(readings,pt,coords,lookup,nHit,70,slope,misses,2,60,0,TRUE)==0)
        if(nHit==0){
          level <- -rexp(1)-.25
          screenedLP <- mobileLocalLog(readings,pt,coords,lookup,0,70,slope,misses,2,60,level,-.25)
          stopifnot((exact-.25>level)==(screenedLP-.25>level))
        }
      }
    }
  }
  message("Indexed and full recorder likelihoods agree for 1,600 test cases.")
}
# Change both membership and the surviving center between sweeps.
# The first cached row must now refer to label 3 alone.
model$N.ind <- 1
model$z.s <- c(0,0,1)
model$s <- rbind(c(0,0),c(0,0),c(.55,.25))
model$callID <- c(3,3,3,3,1,1)
model$calls <- c(0,0,4)
stopifnot(is.finite(model$calculate()))
warm$run()
only <- warm$parentWeights(c(.55,.25),3L,1)
stopifnot(all(only==c(1,0,1)),all(model$callID[1:4]==3),all(model$calls.detected==c(0,0,3)),
          abs(model$getLogProb()-model$calculate())<1e-8)
message("Joint parent weights passed both modes and a change in active labels.")

# Compare both mobile grid calculations at ordinary scales, near underflow,
# across masked habitat and with centers well outside the grid.
local({
  stopifnot(pnorm(-39)==0)
  for(center in c(-80,-40,-39,-38,-.5,0,.125,4,38,39,40,80)){
    for(sd in c(.001,.08,1,10)){
      full <- centerMass(center,sd,-4,.25,32,FALSE)
      fast <- centerMass(center,sd,-4,.25,32,TRUE)
      stopifnot(identical(full,fast[1:32]),all(which(full>0) %in% (fast[33]:fast[34])))
    }
  }
  g <- c(-4,-2,.25,32,16)
  p <- seq_len(32*16)^.7
  p[seq(2,length(p),by=3)] <- 0
  p <- p/sum(p)
  for(pt in list(c(0,0),c(-4,-2),c(4,2),c(.125,-.125),c(9,12),c(-2.875,-1.875))){
    for(sd in c(.002,.05,.2,1.2,10)){
      old <- logCenterOverlap(pt,sd,p,g,FALSE)
      new <- logCenterOverlap(pt,sd,p,g,TRUE)
      stopifnot(is.finite(old),identical(old,new))
      for(seed in 1:4){
        set.seed(seed)
        a <- rCenterDcovRows(pt,sd,p,g,FALSE)
        set.seed(seed)
        b <- rCenterDcovRows(pt,sd,p,g,TRUE)
        cell <- 1+sum(floor((b-g[1:2])/g[3])*c(1,g[4]))
        stopifnot(identical(a,b),cell>=1,cell<=length(p),p[cell]>0)
      }
    }
  }
  message("Full and bounded Gaussian masses, overlaps and center draws agree.")
})
