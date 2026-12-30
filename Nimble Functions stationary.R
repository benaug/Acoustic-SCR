source("Nimble Functions common.R")
source("localTraps.R")

GetD <- nimbleFunction(
  run = function(s = double(1), X=double(2),z=double(0)){
    returnType(double(1))
    J <- nimDim(X)[1]
    if(z==0){
      D <- rep(0,J)
    }else{
      D <- sqrt((s[1]-X[1:J,1])^2 + (s[2]-X[1:J,2])^2)
    }
    return(D)
  }
)

# Cache each log CDF once for both observed histories and missed calls.
# Inactive individuals contribute zero log likelihood.
logMissARU <- nimbleFunction(
  run = function(D=double(1),beta0=double(0),beta1=double(0),sigma.d=double(0),mindB=double(0),z=double(0)){
    returnType(double(1))
    J <- length(D)
    out <- rep(0,J)
    if(z==1){
      # Distant ARUs retain log CDF zero.
      cutoff <- mindB-8.3*sigma.d
      for(j in 1:J){
        mu <- beta0+beta1*D[j]
        if(mu>=cutoff) out[j] <- pnorm(mindB,mu,sigma.d,log=TRUE)
      }
    }
    return(out)
  }
)

# Joint likelihood of k detected call histories. x[j] counts detections at
# ARU j, so k-x[j] of those histories were censored there. Completely
# missed calls are handled separately and do not enter this function.
dStationary <- nimbleFunction(
  run = function(x=double(1),k=double(0),sum.excess=double(1),ss.excess=double(1),
                 D=double(1),beta0=double(0),beta1=double(0),sigma.d=double(0),mindB=double(0),logF=double(1),
                 z=double(0),log=integer(0)){
    returnType(double(0))
    lp <- 0
    if(k>0){
      if(z==0){
        lp <- -Inf
      }else{
        norm <- log(sigma.d)+0.5*log(2*pi)
        for(j in 1:length(x)){
          if(k>x[j]) lp <- lp+(k-x[j])*logF[j]
          if(x[j]>0){
            avg <- sum.excess[j]/x[j]
            ss <- ss.excess[j]-avg*sum.excess[j]
            if(ss<0) ss <- 0 # roundoff for identical readings
            mu <- beta0+beta1*D[j]
            rss <- ss+x[j]*(avg-(mu-mindB))^2
            lp <- lp-x[j]*norm-rss/(2*sigma.d^2)
          }
        }
      }
    }
    if(log) return(lp)
    return(exp(lp))
  }
)

# Likelihood-only data nodes. Simulate raw calls with sim.Acoustic.ss*.
rStationary <- nimbleFunction(
  run = function(n=integer(0),k=double(0),sum.excess=double(1),ss.excess=double(1),
                 D=double(1),beta0=double(0),beta1=double(0),sigma.d=double(0),mindB=double(0),logF=double(1),z=double(0)){
    returnType(double(1))
    return(rep(0,length(D)))
  }
)

# Retain the original entry points for the historical benchmarks.
stationaryTileIndex <- function(X,xlim,ylim,tile.width=0.5,radius.cap=3){
  X <- as.matrix(X)
  pack.tile.index(make.tile.index(X,xlim,ylim,rep(1,nrow(X)),tile.width,tile.width,radius.cap))
}
stationaryRange <- aruRange

# One pass gives log P(all ARUs miss) and the grouped history log likelihood.
# Only these two scalars are cached per parent. A detected ARU is never
# dropped, even if an activity center is proposed far from its recordings.
stationaryLocal <- nimbleFunction(
  run=function(s=double(1),X=double(2),index=double(1),x=double(1),k=double(0),
               sum.excess=double(1),ss.excess=double(1),beta0=double(0),beta1=double(0),
               sigma.d=double(0),mindB=double(0),z=double(0)){
    returnType(double(1))
    if(z==0){
      if(k>0) return(c(0.0,-Inf))
      return(c(0.0,0.0))
    }
    cutoff <- mindB-8.3*sigma.d
    adaptive <- index[3]==0
    first <- 1
    last <- length(x)
    indexed <- FALSE
    if(adaptive){
      ids <- adaptiveARUs(s,X,index,beta0,beta1,cutoff)
      last <- ids[1]
      indexed <- TRUE
    }else{
      span <- stationaryRange(s,index,beta0,beta1,cutoff)
      if(span[1]>0){
        first <- span[1]
        last <- span[2]
        indexed <- TRUE
      }
    }
    lp <- 0.0
    hits <- 0.0
    norm <- log(sigma.d)+0.5*log(2*pi)
    lf <- numeric(length(x))
    if(last>=first){
      for(p in first:last){
        j <- p
        if(adaptive) j <- ids[p+1] else if(indexed) j <- index[p]
        dx <- s[1]-X[j,1]
        dy <- s[2]-X[j,2]
        mu <- beta0+beta1*sqrt(dx*dx+dy*dy)
        if(mu>=cutoff) lf[j] <- pnorm(mindB,mu,sigma.d,log=TRUE)
        if(k>x[j]) lp <- lp+(k-x[j])*lf[j]
        if(x[j]>0){
          hits <- hits+x[j]
          avg <- sum.excess[j]/x[j]
          ss <- max(0,ss.excess[j]-avg*sum.excess[j])
          rss <- ss+x[j]*(avg-(mu-mindB))^2
          lp <- lp-x[j]*norm-rss/(2*sigma.d^2)
        }
      }
    }
    if(k>0 & indexed){
      if(hits!=sum(x)){
        dist <- GetD(s,X,1)
        lp <- dStationary(x,k,sum.excess,ss.excess,dist,beta0,beta1,sigma.d,mindB,lf,1,TRUE)
      }
    }
    return(c(sum(lf),lp))
  }
)

# Known IDs have a fixed total number of recorded signals per individual.
# Accumulate log q and the grouped history without a recorder-length buffer.
stationaryScalar <- nimbleFunction(
  run=function(s=double(1),X=double(2),index=double(1),x=double(1),k=double(0),
               sum.excess=double(1),ss.excess=double(1),beta0=double(0),beta1=double(0),
               sigma.d=double(0),mindB=double(0),z=double(0),nHits=double(0)){
    returnType(double(1))
    if(z==0){
      if(k>0) return(c(0.0,-Inf))
      return(c(0.0,0.0))
    }
    cutoff <- mindB-8.3*sigma.d
    norm <- log(sigma.d)+0.5*log(2*pi)
    first <- 1
    last <- nimDim(X)[1]
    adaptive <- index[3]==0
    indexed <- FALSE
    if(adaptive){
      ids <- adaptiveARUs(s,X,index,beta0,beta1,cutoff)
      last <- ids[1]
      indexed <- TRUE
    }else{
      span <- stationaryRange(s,index,beta0,beta1,cutoff)
      if(span[1]>0){
        first <- span[1]
        last <- span[2]
        indexed <- TRUE
      }
    }
    # Repeat once over all recorders only if a hit was outside the list.
    for(pass in 1:2){
      logQ <- 0.0
      lp <- 0.0
      hits <- 0.0
      if(last>=first){
        for(p in first:last){
          j <- p
          if(adaptive) j <- ids[p+1] else if(indexed) j <- index[p]
          dx <- s[1]-X[j,1]
          dy <- s[2]-X[j,2]
          mu <- beta0+beta1*sqrt(dx*dx+dy*dy)
          if(mu>=cutoff){
            lf <- pnorm(mindB,mu,sigma.d,log=TRUE)
            logQ <- logQ+lf
            if(k>x[j]) lp <- lp+(k-x[j])*lf
          }
          if(x[j]>0){
            hits <- hits+x[j]
            avg <- sum.excess[j]/x[j]
            ss <- max(0,ss.excess[j]-avg*sum.excess[j])
            rss <- ss+x[j]*(avg-(mu-mindB))^2
            lp <- lp-x[j]*norm-rss/(2*sigma.d^2)
          }
        }
      }
      if(!indexed | hits==nHits) return(c(logQ,lp))
      first <- 1
      last <- nimDim(X)[1]
      adaptive <- FALSE
      indexed <- FALSE
    }
    return(c(logQ,lp))
  }
)

# The history node keeps its own likelihood, separate from the count factor.
# Only individually indexed calls contribute the allocation factorial.
dLocalHistory <- nimbleFunction(
  run=function(x=double(0),lp=double(0),indexedCalls=double(0),log=integer(0)){
    returnType(double(0))
    value <- lp+lgamma(indexedCalls+1)
    if(log) return(value)
    return(exp(value))
  }
)

rLocalHistory <- nimbleFunction(
  run=function(n=integer(0),lp=double(0),indexedCalls=double(0)){
    returnType(double(0))
    return(1)
  }
)

# Scratch miss terms for proposed births and split-merge centers.
localMissARU <- nimbleFunction(
  run=function(s=double(1),X=double(2),index=double(1),beta0=double(0),beta1=double(0),
               sigma.d=double(0),mindB=double(0)){
    returnType(double(1))
    cutoff <- mindB-8.3*sigma.d
    adaptive <- index[3]==0
    if(adaptive){
      ids <- adaptiveARUs(s,X,index,beta0,beta1,cutoff)
      first <- 1
      last <- ids[1]
    }else{
      span <- stationaryRange(s,index,beta0,beta1,cutoff)
      if(span[1]==0) return(logMissARU(GetD(s,X,1),beta0,beta1,sigma.d,mindB,1))
      first <- span[1]
      last <- span[2]
    }
    lf <- numeric(nimDim(X)[1])
    if(last>=first){
      for(p in first:last){
        if(adaptive) j <- ids[p+1] else j <- index[p]
        dx <- s[1]-X[j,1]
        dy <- s[2]-X[j,2]
        mu <- beta0+beta1*sqrt(dx*dx+dy*dy)
        if(mu>=cutoff) lf[j] <- pnorm(mindB,mu,sigma.d,log=TRUE)
      }
    }
    return(lf)
  }
)


# Stable 1-exp(x) for log probabilities near zero (NIMBLE 1.3 lacks expm1).
oneMinusExp <- nimbleFunction(
  run = function(x=double(0)){
    returnType(double(0))
    if(x > -0.0001) return(-x*(1+x*(0.5+x*(1.0/6+x/24))))
    return(1-exp(x))
  }
)

# Draw total calls conditional on each saved state, outside the sampler.
# k can be a fixed known-ID vector or an aligned draw-by-individual matrix.
reconstructCalls <- function(primary,secondary,k){
  if(nrow(primary)!=nrow(secondary)) stop("Align the two sets of monitors first.")
  n <- nrow(primary)
  M <- if(is.matrix(k)) ncol(k) else length(k)
  if(!is.matrix(k)) k <- matrix(k,n,M,byrow=TRUE)
  if(nrow(k)!=n || any(k<0 | k!=floor(k))) stop("Invalid detected counts.")
  pull <- function(name) secondary[,paste0(name,"[",seq_len(M),"]"),drop=FALSE]
  active <- pull("z")==1
  log.q <- pull("log.q")
  if(any(k[!active]!=0) || any(log.q[active]>0)) stop("Inconsistent count monitors.")
  id <- row(k)[active]
  rate <- primary[id,"lambda.C"]
  observed <- k[active]
  q <- exp(log.q[active])
  if("theta.C" %in% colnames(primary)){
    theta <- primary[id,"theta.C"]
    # Conditional missed counts have size theta+k. For k=0 draw
    # directly from the positive tail to respect zero truncation.
    p <- (theta+rate*(-expm1(log.q[active])))/(theta+rate)
    p <- pmin(1,p)
    hit <- observed>0
    missed <- numeric(length(id))
    missed[hit] <- rnbinom(sum(hit),size=theta[hit]+observed[hit],prob=p[hit])
    zero <- !hit
    tail.p <- pnbinom(0,size=theta[zero],prob=p[zero],lower.tail=FALSE)
    # When the tail rounds to zero the conditional draw is one.
    u <- runif(sum(zero))*tail.p
    pos <- rep(1,sum(zero))
    ok <- u>0
    pos[ok] <- pmax(1,qnbinom(u[ok],size=theta[zero][ok],prob=p[zero][ok],lower.tail=FALSE))
    missed[zero] <- pos
  }else{
    missed <- rpois(length(id),rate*q)
  }
  calls <- k
  calls[active] <- observed+missed
  colnames(calls) <- paste0("calls[",seq_len(M),"]")
  list(primary=cbind(primary,N.call=rowSums(calls)),secondary=cbind(secondary,calls))
}

# Unordered N-prior data augmentation.
# Propose a birth or death with equal probability, rejecting at boundaries.
# Draw s from the current density surface. A birth needs the marginal probability
# of observing no calls at that location, with total calls integrated out.
zSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control){
    M <- control$M
    J <- control$J
    grid <- control$grid
    mindB <- control$mindB
    z.ups <- control$z.ups
    logZero <- logNoCalls(model)
    sparse <- "local.obs" %in% model$getVarNames()
    tiles <- isTRUE(model$getConstants()$trim.mode==1)
    scalar <- tiles || (sparse && isTRUE(model$getConstants()$scalar.obs))
    trap.order <- if(tiles) model$getConstants()$trap.order else c(1,1)
    tile.info <- if(tiles) model$getConstants()$tile.info else c(0,0)
    empty <- if(scalar) numeric(J) else c(0,0)
    aruIndex <- if(sparse && !tiles) model$getConstants()$aruIndex else c(0,0)
    # NIMBLE resolves nodes in both branches at compile time.
    localNode <- if(sparse) "local.obs" else "s"
    dNode <- if(sparse) "s" else "D"
    lfNode <- if(sparse) "s" else "logF"
    saveNodes <- model$getDependencies(c("N.ind","s"))
  },
  run = function(){
    # Read current counts instead of freezing a detection mask at setup.
    n.detected <- 0
    # Maintain compact lists of eligible indices throughout the sweep.
    on <- rep(0,M)
    off <- rep(0,M)
    n.on <- 0
    n.off <- 0
    for(i in 1:M){
      if(model$calls.detected[i]>0){
        n.detected <- n.detected+1
      }else{
        if(model$z[i]==1){
          n.on <- n.on+1
          on[n.on] <- i
        }else{
          n.off <- n.off+1
          off[n.off] <- i
        }
      }
    }
    for(up in 1:z.ups){
      add <- rbinom(1,1,0.5)
      if((add==1 & n.off>0) | (add==0 & n.on>0)){
        if(add==1){
          pos <- 1+floor(runif(1,0,n.off))
          pick <- off[pos]
        }else{
          pos <- 1+floor(runif(1,0,n.on))
          pick <- on[pos]
        }
        N.old <- model$N.ind[1]
        N.new <- N.old + 2*add-1
        # Proposing s from its current prior cancels the spatial density.
        cand <- rAC(1,model$pi.cell,model$cdf.cell,grid,add)
        lp.new <- 0
        if(add==1){
          if(tiles){
            miss <- localAcoustic(cand,model$X,trap.order,tile.info,empty,empty,0,empty,empty,
                                  model$beta0[1],model$beta1[1],model$sigma.d[1],mindB,1)
            logQ <- miss[1]
          }else if(scalar){
            miss <- stationaryScalar(cand,model$X,aruIndex,empty,0,empty,empty,
                                     model$beta0[1],model$beta1[1],model$sigma.d[1],mindB,1,0)
            logQ <- miss[1]
          }else if(sparse){
            logF <- localMissARU(cand,model$X,aruIndex,model$beta0[1],model$beta1[1],model$sigma.d[1],mindB)
            logQ <- sum(logF)
          }else{
            dist <- GetD(cand,model$X[1:J,1:2],1)
            logF <- logMissARU(dist,model$beta0[1],model$beta1[1],model$sigma.d[1],mindB,1)
            logQ <- sum(logF)
          }
          lp.new <- logZero$run(logQ)
        }
        # Keep D0 fixed. For a Poisson prior the corrected prior ratio
        # is lambda.ind/(n.on+1) on birth and n.on/lambda.ind on death.
        lp.N <- dpois(N.new,model$lambda.ind[1],log=TRUE)
        logMH <- lp.N-model$logProb_N.ind[1]+logCountCorrection(N.old,N.new,n.detected)+
                 lp.new-model$logProb_call.factor[pick]
        if(decide(logMH)){
          model$N.ind[1] <<- N.new
          model$logProb_N.ind[1] <<- lp.N
          model$z[pick] <<- add
          model$s[pick,1:2] <<- cand
          model$logProb_s[pick,1] <<- dAC(cand,model$pi.cell,model$cdf.cell,grid,add,TRUE)
          # Only zero-history rows can change membership. Their observed
          # history log density stays zero. Reuse the proposed miss terms.
          model$logProb_call.factor[pick] <<- lp.new
          if(add==1){
            if(sparse){
              model[[localNode]][pick,1:2] <<- c(logQ,0.0)
            }else{
              model[[dNode]][pick,1:J] <<- dist
              model[[lfNode]][pick,1:J] <<- logF
            }
            model$log.q[pick] <<- logQ
            off[pos] <- off[n.off]
            n.off <- n.off-1
            n.on <- n.on+1
            on[n.on] <- pick
          }else{
            if(sparse){
              model[[localNode]][pick,1:2] <<- c(0.0,0.0)
            }else{
              model[[dNode]][pick,1:J] <<- rep(0,J)
              model[[lfNode]][pick,1:J] <<- rep(0,J)
            }
            model$log.q[pick] <<- 0
            on[pos] <- on[n.on]
            n.on <- n.on-1
            n.off <- n.off+1
            off[n.off] <- pick
          }
        }
      }
    }
    nimCopy(from=model,to=mvSaved,row=1,nodes=saveNodes,logProb=TRUE)
  },
  methods = list(reset=function(){})
)

# Conditional on the parameters, independently thin a Poisson population
# by P(no detections | s). The count correction is implicit in this draw.
directIndividualSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    J <- control$J
    grid <- control$grid
    mindB <- control$mindB
    M <- control$M
    logZero <- logNoCalls(model)
    sparse <- "local.obs" %in% model$getVarNames()
    tiles <- isTRUE(model$getConstants()$trim.mode==1)
    scalar <- tiles || (sparse && isTRUE(model$getConstants()$scalar.obs))
    trap.order <- if(tiles) model$getConstants()$trap.order else c(1,1)
    tile.info <- if(tiles) model$getConstants()$tile.info else c(0,0)
    aruIndex <- if(sparse && !tiles) model$getConstants()$aruIndex else c(0,0)
    # NIMBLE resolves nodes in both branches at compile time.
    localNode <- if(sparse) "local.obs" else "s"
    dNode <- if(sparse) "s" else "D"
    lfNode <- if(sparse) "s" else "logF"
    saveNodes <- model$getDependencies(target)
    empty <- numeric(J)
    fast.miss <- extractControlElement(control,"fast.miss",TRUE)
  },
  run = function(){
    # A call reassignment can change which labels have zero detected calls.
    # Draw unused labels uniformly without replacement, including inactive slots.
    pool <- numeric(M)
    attempts <- 0
    overflow <- TRUE
    while(overflow){
      attempts <- attempts+1
      overflow <- FALSE
      free <- 0
      for(i in 1:M){
        if(model$calls.detected[i]==0){
          free <- free+1
          pool[free] <- i
          if(model$z[i]==1){
            model$z[i] <<- 0
            model$s[i,1:2] <<- c(0,0)
            model$logProb_s[i,1] <<- 0
            if(sparse){
              model[[localNode]][i,1:2] <<- c(0.0,0.0)
            }else{
              model[[dNode]][i,1:J] <<- empty
              model[[lfNode]][i,1:J] <<- empty
            }
            model$log.q[i] <<- 0
            model$logProb_call.factor[i] <<- 0
          }
        }
      }
      # If every label has detections, the conditional draw has no free slots.
      n <- 0
      if(free>0) n <- rpois(1,model$lambda.ind[1])
      while(n>0 & !overflow){
        n <- n-1
        cand <- rAC(1,model$pi.cell,model$cdf.cell,grid,1)
        threshold <- log(runif(1,0,1))
        rejected <- FALSE
        if(fast.miss | scalar){
          if(!scalar) logF <- numeric(J)
          # A partial recorder product bounds q from above. Both count
          # models have P(no detections | q) increasing in q.
          partial <- 0.0
          b0 <- model$beta0[1]
          b1 <- model$beta1[1]
          sd <- model$sigma.d[1]
          cutoff <- mindB-8.3*sd
          radius2 <- Inf
          # Round outwards, then verify the usual 8.3-SD cutoff.
          if(b1<0) radius2 <- (max(0,(b0-cutoff+1e-10)/(-b1)))^2
          p <- 1
          last <- J
          indexed <- FALSE
          adaptive <- FALSE
          if(sparse & !tiles) adaptive <- aruIndex[3]==0
          if(tiles){
            span <- acousticRange(cand,b0,b1,cutoff,tile.info)
            if(span[1]>0){
              p <- span[1]
              last <- span[2]
              indexed <- TRUE
            }
          }else if(adaptive){
            ids <- adaptiveARUs(cand,model$X,aruIndex,b0,b1,cutoff)
            last <- ids[1]
          }else if(sparse){
            span <- stationaryRange(cand,aruIndex,b0,b1,cutoff)
            if(span[1]>0){
              p <- span[1]
              last <- span[2]
              indexed <- TRUE
            }
          }
          while(p<=last & !rejected){
            j <- p
            if(adaptive){
              j <- ids[p+1]
            }else if(indexed){
              if(tiles) j <- trap.order[p] else j <- aruIndex[p]
            }
            dx <- cand[1]-model$X[j,1]
            dy <- cand[2]-model$X[j,2]
            d2 <- dx*dx+dy*dy
            if(d2<=radius2){
              mu <- b0+b1*sqrt(d2)
              if(mu>=cutoff){
                term <- pnorm(mindB,mu,sd,log=TRUE)
                if(!scalar) logF[j] <- term
                partial <- partial+term
                # Only spend a zero-count evaluation on strong signals.
                # Recheck close decisions using the full recorder sum.
                if(fast.miss & mu>=mindB-sd){
                  if(logZero$run(partial)<threshold-1e-10) rejected <- TRUE
                }
              }
            }
            p <- p+1
          }
        }else{
          if(sparse){
            logF <- localMissARU(cand,model$X,aruIndex,model$beta0[1],model$beta1[1],model$sigma.d[1],mindB)
          }else{
            dist <- GetD(cand,model$X[1:J,1:2],1)
            logF <- logMissARU(dist,model$beta0[1],model$beta1[1],model$sigma.d[1],mindB,1)
          }
        }
        lp <- -Inf
        if(!rejected){
          if(scalar){
            logQ <- partial
          }else{
            logQ <- sum(logF)
          }
          lp <- logZero$run(logQ)
        }
        if(threshold<lp){
          if(fast.miss & !sparse){
            dist <- GetD(cand,model$X[1:J,1:2],1)
          }
          if(free==0){
            overflow <- TRUE
          }else{
            pos <- 1+floor(runif(1,0,free))
            i <- pool[pos]
            pool[pos] <- pool[free]
            free <- free-1
            model$z[i] <<- 1
            model$s[i,1:2] <<- cand
            model$logProb_s[i,1] <<- dAC(cand,model$pi.cell,model$cdf.cell,grid,1,TRUE)
            if(sparse){
              model[[localNode]][i,1:2] <<- c(logQ,0.0)
            }else{
              model[[dNode]][i,1:J] <<- dist
              model[[lfNode]][i,1:J] <<- logF
            }
            model$log.q[i] <<- logQ
            model$logProb_call.factor[i] <<- lp
          }
        }
      }
      if(overflow){
        if(attempts==1) print("Undetected individuals exceeded capacity. Increase M and refit.")
        if(attempts>=100) nimStop("Too few individual slots for a full draw. Increase M.")
      }
    }
    model$N.ind[1] <<- M-free
    model$logProb_N.ind[1] <<- dpois(model$N.ind[1],model$lambda.ind[1],log=TRUE)
    nimCopy(from=model,to=mvSaved,row=1,nodes=saveNodes,logProb=TRUE)
  },
  methods = list(reset=function(){})
)

# With known IDs the strongest ARU for each detected parent is fixed by
# the data. Choose the largest mean observed dB (ties go to the first ARU).
stationaryAnchors <- function(n.detect,sum.excess,X){
  ids <- which(rowSums(n.detect)>0)
  if(!length(ids)) stop("The joint slope move needs at least one detected individual.")
  j <- vapply(ids,function(i){
    hit <- which(n.detect[i,]>0)
    hit[which.max(sum.excess[i,hit]/n.detect[i,hit])]
  },integer(1))
  cbind(id=ids,as.matrix(X[j,1:2,drop=FALSE]))
}

# Joint dB slope and center move. Keep alpha, the anchor bearing and
# the predicted signal at each anchor fixed. Ordinary s moves are still
# needed to change bearings and explore the rest of the state space.
slopeCenterSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    pivot <- control$pivot
    initialScale <- extractControlElement(control,"scale",2)
    adaptive <- extractControlElement(control,"adaptive",TRUE)
    adaptInterval <- extractControlElement(control,"adaptInterval",50)
    adaptUntil <- extractControlElement(control,"adaptUntil",500)
    targetRate <- extractControlElement(control,"targetRate",0.44)
    if(!is.finite(initialScale) || initialScale<=0) stop("Supply a positive slope proposal scale.")
    if(!is.finite(adaptInterval) || adaptInterval<1 || adaptInterval!=floor(adaptInterval))
      stop("adaptInterval must be a positive integer.")
    if(!is.finite(adaptUntil) || adaptUntil<0 || adaptUntil!=floor(adaptUntil))
      stop("adaptUntil must be a nonnegative integer.")
    if(!is.finite(targetRate) || targetRate<=0 || targetRate>=1) stop("Invalid target acceptance rate.")
    scale <- initialScale
    iterations <- 0
    batchAccepted <- 0
    accepted <- 0
    proposals <- 0
    anchors <- control$anchors
    dynamic <- is.null(anchors)
    J <- ncol(model$n.detect)
    if(dynamic){
      anchors <- matrix(0,control$M,3)
      centers <- "s"
    }else{
      centers <- paste0("s[",anchors[,1],", 1:2]")
    }
    n.rows <- nrow(anchors)
    # Include all centers whose likelihoods can change in this move.
    calcNodes <- model$getDependencies(c(target,centers))
  },
  run = function(){
    # Count every proposal, including invalid slopes and radii.
    if(iterations==adaptUntil){
      accepted <<- 0
      proposals <<- 0
    }
    proposals <<- proposals+1
    iterations <<- iterations+1
    tuning <- adaptive & iterations<=adaptUntil
    old <- model$beta1[1]
    proposed <- rnorm(1,old,scale)
    if(old<0 & proposed<0){
      a <- old/proposed
      valid <- TRUE
      logJac <- 0.0
      # For unknown IDs use the strongest mean recorded signal in the
      # current group. IDs stay fixed during this reversible move.
      current <- anchors
      n <- n.rows
      if(dynamic){
        n <- 0
        for(i in 1:n.rows){
          if(model$calls.detected[i]>0){
            n <- n+1
            best <- -Inf
            anchor <- 1
            for(j in 1:J){
              if(model$n.detect[i,j]>0){
                avg <- model$sum.excess[i,j]/model$n.detect[i,j]
                if(avg>best){
                  best <- avg
                  anchor <- j
                }
              }
            }
            current[n,1] <- i
            current[n,2:3] <- model$X[anchor,1:2]
          }
        }
      }
      cand <- matrix(0,n,2)
      for(k in 1:n){
        i <- current[k,1]
        dx <- model$s[i,1]-current[k,2]
        dy <- model$s[i,2]-current[k,3]
        r <- sqrt(dx*dx+dy*dy)
        r.new <- pivot+a*(r-pivot)
        # A single-ARU start can have radius zero. Wait for the regular
        # center sampler to move it before proposing a radial change.
        if(r<=0 | r.new<=0){
          valid <- FALSE
        }else{
          ratio <- r.new/r
          cand[k,1] <- current[k,2]+ratio*dx
          cand[k,2] <- current[k,3]+ratio*dy
          # Radial derivative a times the tangential stretch r.new/r.
          logJac <- logJac+log(a*ratio)
        }
      }
      if(valid){
        initial <- model$getLogProb(calcNodes)
        model$beta1[1] <<- proposed
        for(k in 1:n){
          i <- current[k,1]
          model$s[i,1:2] <<- cand[k,1:2]
        }
        # The model gives proposals outside habitat or prior support -Inf.
        logMH <- model$calculate(calcNodes)-initial+logJac
        if(decide(logMH)){
          accepted <<- accepted+1
          if(tuning) batchAccepted <<- batchAccepted+1
          nimCopy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
        }else{
          nimCopy(from=mvSaved,to=model,row=1,nodes=calcNodes,logProb=TRUE)
        }
      }
    }
    # The slope is the only random dimension. The center shifts follow from it.
    if(tuning & iterations %% adaptInterval==0){
      gain <- 2/sqrt(iterations/adaptInterval)
      scale <<- scale*exp(gain*(batchAccepted/adaptInterval-targetRate))
      batchAccepted <<- 0
    }
  },
  methods = list(
    getScale = function(){
      returnType(double(0))
      return(scale)
    },
    getAcceptance = function(){
      returnType(double(0))
      return(accepted/max(1,proposals))
    },
    reset = function(){
      scale <<- initialScale
      iterations <<- 0
      batchAccepted <<- 0
      accepted <<- 0
      proposals <<- 0
    }
  )
)

# Count every sweep toward burn-in, even if this slot has no detections.
# Only detected-center random walks contribute to the acceptance batches.
sSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    i <- control$i
    direct <- extractControlElement(control,"direct",FALSE)
    grid <- control$grid
    xlim <- control$xlim
    ylim <- control$ylim
    calcNodes <- model$getDependencies(target)
    adaptive            <- extractControlElement(control, 'adaptive',            TRUE)
    adaptInterval       <- extractControlElement(control, 'adaptInterval',       200)
    adaptUntil          <- extractControlElement(control, 'adaptUntil',          500)
    if(!is.finite(adaptUntil) || adaptUntil<0 || adaptUntil!=floor(adaptUntil))
      stop("adaptUntil must be a nonnegative integer.")
    iterations <- 0
    adaptFactorExponent <- extractControlElement(control, 'adaptFactorExponent', 0.8)
    # A label first assigned calls after burn-in keeps this starting scale.
    scale <- extractControlElement(control,"scale",0.5*model$sigma.d[1]/abs(model$beta1[1]))
    if(!is.finite(scale) || scale<=0) stop("Supply a positive center proposal scale.")
    scaleOriginal <- scale
    timesRan      <- 0
    timesAccepted <- 0
    timesAdapted  <- 0
    scaleHistory  <- c(0, 0)
    acceptanceHistory  <- c(0, 0)
    if(nimbleOptions('MCMCsaveHistory')) {
      saveMCMChistory <- TRUE
    } else saveMCMChistory <- FALSE
    optimalAR     <- 0.44
    gamma1        <- 0
    if(adaptFactorExponent < 0)      stop('cannot use RW sampler with adaptFactorExponent control parameter less than 0')

  },
  run = function() {
    iterations <<- iterations+1
    if(!direct & model$z[i]==1 & model$calls.detected[i]==0){
      # An independence proposal can jump between disconnected patches.
      # The dAC terms cancel. Only the probability of no detections remains.
      old <- model$logProb_call.factor[i]
      model$s[i,1:2] <<- rAC(1,model$pi.cell,model$cdf.cell,grid,1)
      model$calculate(calcNodes)
      if(decide(model$logProb_call.factor[i]-old)){
        nimCopy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
      }else{
        nimCopy(from=mvSaved,to=model,row=1,nodes=calcNodes,logProb=TRUE)
      }
    }else if(model$z[i]==1 & model$calls.detected[i]>0){
      # The symmetric random walk includes the change in dAC via calcNodes.
      s.cand <- c(rnorm(1,model$s[i,1],scale), rnorm(1,model$s[i,2],scale))
      inbox <- s.cand[1]< xlim[2] & s.cand[1]> xlim[1] & s.cand[2] < ylim[2] & s.cand[2] > ylim[1]
      accept <- FALSE
      if(inbox){
        cell <- 1+floor((s.cand[1]-grid[1])/grid[3])+grid[4]*floor((s.cand[2]-grid[2])/grid[3])
        inbox <- model$pi.cell[cell]>0
      }
      if(inbox){
        model_lp_initial <- model$getLogProb(calcNodes)
        model$s[i, 1:2] <<- s.cand
        model_lp_proposed <- model$calculate(calcNodes)
        log_MH_ratio <- model_lp_proposed - model_lp_initial
        accept <- decide(log_MH_ratio)
        if(accept) {
          copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
        } else {
          copy(from = mvSaved, to = model, row = 1, nodes = calcNodes, logProb = TRUE)
        }
      }
      # Count every random-walk proposal, including rejections outside the state space.
      if(adaptive & iterations<=adaptUntil){
        adaptiveProcedure(accept)
      }
    }
  },
  methods = list(
    adaptiveProcedure = function(jump = logical()) {
      timesRan <<- timesRan + 1
      if(jump)     timesAccepted <<- timesAccepted + 1
      if(timesRan %% adaptInterval == 0) {
        acceptanceRate <- timesAccepted / timesRan
        timesAdapted <<- timesAdapted + 1
        if(saveMCMChistory) {
          setSize(scaleHistory, timesAdapted)
          scaleHistory[timesAdapted] <<- scale
          setSize(acceptanceHistory, timesAdapted)
          acceptanceHistory[timesAdapted] <<- acceptanceRate
        }
        gamma1 <<- 1/((timesAdapted + 3)^adaptFactorExponent)
        gamma2 <- 10 * gamma1
        adaptFactor <- exp(gamma2 * (acceptanceRate - optimalAR))
        scale <<- scale * adaptFactor
        timesRan <<- 0
        timesAccepted <<- 0
      }
    },
    getScale = function() {
      returnType(double(0))
      return(scale)
    },
    getScaleHistory = function() {
      returnType(double(1))
      if(saveMCMChistory) {
        return(scaleHistory)
      } else {
        print("Please set 'nimbleOptions(MCMCsaveHistory = TRUE)' before building the MCMC")
        return(numeric(1, 0))
      }
    },
    getAcceptanceHistory = function() {
      returnType(double(1))
      if(saveMCMChistory) {
        return(acceptanceHistory)
      } else {
        print("Please set 'nimbleOptions(MCMCsaveHistory = TRUE)' before building the MCMC")
        return(numeric(1, 0))
      }
    },
    reset = function() {
      scale <<- scaleOriginal
      iterations <<- 0
      timesRan      <<- 0
      timesAccepted <<- 0
      timesAdapted  <<- 0
      if(saveMCMChistory) {
        scaleHistory  <<- c(0, 0)
        acceptanceHistory  <<- c(0, 0)
      }
      gamma1 <<- 0
    }
  )
)

# Extra center move after the random walk. Condition on the current IDs,
# so the set of detecting recorders is unchanged by the proposal.
centerGeometrySampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    i <- control$i
    rotate <- control$rotate
    reflect <- control$reflect
    warmup <- control$burnin
    J <- ncol(model$n.detect)
    calcNodes <- model$getDependencies(target)
    iterations <- 0
    rotations <- 0
    rotationAccepts <- 0
    reflections <- 0
    reflectionAccepts <- 0
  },
  run = function(){
    iterations <<- iterations+1
    if(model$z[i]==1 & model$calls.detected[i]>0){
      # Count distinct ARUs across all calls assigned to this individual.
      n <- 0
      first <- 1
      second <- 1
      for(j in 1:J){
        if(model$n.detect[i,j]>0){
          n <- n+1
          if(n==1) first <- j
          if(n==2) second <- j
        }
      }
      if((rotate & n==1) | (reflect & n==2)){
        x <- model$X[first,1]
        y <- model$X[first,2]
        dx <- model$s[i,1]-x
        dy <- model$s[i,2]-y
        cand <- model$s[i,1:2]
        propose <- FALSE
        if(n==1){
          r <- sqrt(dx*dx+dy*dy)
          if(r>0){
            angle <- runif(1,0,2*pi)
            cand[1] <- x+r*cos(angle)
            cand[2] <- y+r*sin(angle)
            propose <- TRUE
          }
        }else{
          vx <- model$X[second,1]-x
          vy <- model$X[second,2]-y
          len2 <- vx*vx+vy*vy
          if(len2>0){
            # Mirror across the line between the two recorders.
            twice <- 2*(dx*vx+dy*vy)/len2
            cand[1] <- x+twice*vx-dx
            cand[2] <- y+twice*vy-dy
            propose <- TRUE
          }
        }
        if(propose){
          # Both kernels are symmetric. Recalculate this parent's full
          # contribution, including dAC, missed ARUs and missed calls.
          old <- model$getLogProb(calcNodes)
          model$s[i,1:2] <<- cand
          accepted <- decide(model$calculate(calcNodes)-old)
          if(accepted){
            nimCopy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
          }else{
            nimCopy(from=mvSaved,to=model,row=1,nodes=calcNodes,logProb=TRUE)
          }
          if(iterations>warmup){
            if(n==1){
              rotations <<- rotations+1
              if(accepted) rotationAccepts <<- rotationAccepts+1
            }else{
              reflections <<- reflections+1
              if(accepted) reflectionAccepts <<- reflectionAccepts+1
            }
          }
        }
      }
    }
  },
  methods = list(
    getMoves = function(){
      returnType(double(1))
      return(c(rotationAccepts,rotations,reflectionAccepts,reflections))
    },
    reset = function(){
      iterations <<- 0
      rotations <<- 0
      rotationAccepts <<- 0
      reflections <<- 0
      reflectionAccepts <<- 0
    }
  )
)
