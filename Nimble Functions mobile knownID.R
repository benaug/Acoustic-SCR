source("Nimble Functions common.R")

#function to get distance from call to all ARUs (only if z.u=1)
GetD <- nimbleFunction(
  run = function(u=double(1),X=double(2),z.u=double(0)){
    returnType(double(1))
    J <- nimDim(X)[1]
    if(z.u==0){
      D <- rep(0,J)
    }else{
      D <- sqrt((u[1]-X[1:J,1])^2 + (u[2]-X[1:J,2])^2)
    }
    return(D)
  }
)

#function to get expected dB level for each call-ARU (only if z.u=1)
GetMu <- nimbleFunction(
  run = function(beta0=double(0),beta1=double(0), D = double(1),z.u=double(0)){
    returnType(double(1))
    J <- nimDim(D)[1]
    if(z.u==0){
      mu <- rep(0,J)
    }else{
      mu <- beta0 + beta1*D[1:J]
    }
    return(mu)
  }
)

#observation model (cannot be observed if z.u=0)
ddBmobile <- nimbleFunction(
  run = function(x = double(1),mu = double(1), zeros = double(1),sigma.d = double(0),
                 mindB = double(0), z.u = double(0), log = integer(0)){
    returnType(double(0))
    J <- nimDim(x)[1]
    logProb <- 0
    if(z.u==1){
      # Use the 8.3 SD cutoff for nondetections only.
      cutoff <- mindB-8.3*sigma.d
      for(j in 1:J){
        if(zeros[j]){ #below dB threshold
          if(mu[j]>=cutoff) logProb <- logProb + pnorm(mindB,mu[j],sigma.d,log=TRUE)
        }else{ #above dB threshold
          logProb <- logProb + dnorm(x[j],mu[j],sigma.d,log=TRUE)
        }
      }
    }
    if(log){
      return(logProb)
    }else{
      return(exp(logProb))
    }
  }
)

#dummy RNG not used. makes nimble happy.
rdBmobile <- nimbleFunction(
  run = function(n = integer(0),mu = double(1), zeros = double(1),sigma.d = double(0),
                 mindB = double(0), z.u = double(0)) {
    returnType(double(1))
    J <- nimDim(mu)[1]
    return(rep(0,J))
  }
)

# Distance-only cache shared by both mobile observation models.
# Apply the same cutoff to misses as ddBmobile. Never screen a detection.
ddBmobileD <- nimbleFunction(
  run=function(x=double(1),D=double(1),beta0=double(0),beta1=double(0),zeros=double(1),
               sigma.d=double(0),mindB=double(0),z.u=double(0),log=integer(0)){
    returnType(double(0))
    lp <- 0.0
    if(z.u==1){
      cutoff <- mindB-8.3*sigma.d
      for(j in 1:length(D)){
        mu <- beta0+beta1*D[j]
        if(zeros[j]){
          if(mu>=cutoff) lp <- lp+pnorm(mindB,mu,sigma.d,log=TRUE)
        }else{
          lp <- lp+dnorm(x[j],mu,sigma.d,log=TRUE)
        }
      }
    }
    if(log) return(lp)
    return(exp(lp))
  }
)

rdBmobileD <- nimbleFunction(
  run=function(n=integer(0),D=double(1),beta0=double(0),beta1=double(0),zeros=double(1),
               sigma.d=double(0),mindB=double(0),z.u=double(0)){
    returnType(double(1))
    return(rep(0,length(D)))
  }
)

# Retain the mobile entry point for existing scripts.
mobileARUindex <- aruSpatialIndex

# If a candidate list misses a hit, score the entire history over all ARUs.
# Only completely missed proposals use a finite rejection threshold.
mobileLocalLog <- nimbleFunction(
  run=function(x=double(1),u=double(1),X=double(2),index=double(1),hits=double(0),
               beta0=double(0),beta1=double(0),zeros=double(1),sigma.d=double(0),
               mindB=double(0),threshold=double(0),previous=double(0)){
    returnType(double(0))
    cutoff <- mindB-8.3*sigma.d
    width <- index[3]
    adaptive <- width==0
    localOnly <- FALSE
    first <- 1
    last <- length(x)
    if(adaptive){
      ids <- adaptiveARUs(u,X,index,beta0,beta1,cutoff)
      last <- ids[1]
    }else{
      span <- aruRange(u,index,beta0,beta1,cutoff)
      if(span[1]>0){
        localOnly <- TRUE
        first <- span[1]
        last <- span[2]
      }
    }
    lp <- 0.0
    observed <- 0
    if(last>=first){
      for(k in first:last){
        j <- k
        if(adaptive) j <- ids[k+1] else if(localOnly) j <- index[k]
        dx <- u[1]-X[j,1]
        dy <- u[2]-X[j,2]
        mu <- beta0+beta1*sqrt(dx*dx+dy*dy)
        if(zeros[j]){
          if(mu>=cutoff){
            lp <- lp+pnorm(mindB,mu,sigma.d,log=TRUE)
            if(previous+lp<=threshold) return(-Inf)
          }
        }else{
          observed <- observed+1
          lp <- lp+dnorm(x[j],mu,sigma.d,log=TRUE)
        }
      }
    }
    if(observed!=hits){
      d <- GetD(u,X,1)
      return(ddBmobileD(x,d,beta0,beta1,zeros,sigma.d,mindB,1,TRUE))
    }
    return(lp)
  }
)

ddBmobileLocal <- nimbleFunction(
  run=function(x=double(1),u=double(1),X=double(2),index=double(1),hits=double(0),
               beta0=double(0),beta1=double(0),zeros=double(1),sigma.d=double(0),
               mindB=double(0),z.u=double(0),log=integer(0)){
    returnType(double(0))
    lp <- 0.0
    if(z.u==1) lp <- mobileLocalLog(x,u,X,index,hits,beta0,beta1,zeros,sigma.d,mindB,-Inf,0)
    if(log) return(lp)
    return(exp(lp))
  }
)

rdBmobileLocal <- nimbleFunction(
  run=function(n=integer(0),u=double(1),X=double(2),index=double(1),hits=double(0),
               beta0=double(0),beta1=double(0),zeros=double(1),sigma.d=double(0),
               mindB=double(0),z.u=double(0)){
    returnType(double(1))
    return(rep(0,length(zeros)))
  }
)


#distrubution for dispersion of calls (children)
#bivariate normal, but only used if z.u=1
dnorm_censor <- nimbleFunction(
  run = function(x = double(1), s = double(1), sd= double(0),
                 z.u = double(0), log = integer(0)) {
    returnType(double(0))
    logProb=0
    if(z.u==1){
      logProb <- logProb + dnorm(x[1],s[1],sd=sd,log=TRUE)
      logProb <- logProb + dnorm(x[2],s[2],sd=sd,log=TRUE)
    }#otherwise, 0
    if(log){
      return(logProb)
    }else{
      return(exp(logProb))
    }
  }
)

#dummy function to make nimble happy
rnorm_censor <- nimbleFunction(
  run = function(n = integer(0), s = double(1), sd= double(0),
                 z.u = double(0)) {
    returnType(double(1))
    return(rep(0,2))
  }
)

# Keep the proposal separate from the model until it is accepted. A birth
# needs one row per proposed call, while thinning reuses a single row.
missedCallProposal <- nimbleFunction(
  setup = function(model,J,mindB,capacity,fast.miss=FALSE){
    cache.mu <- "mu" %in% model$getVarNames()
    sparse <- !("D" %in% model$getVarNames())
    # NIMBLE resolves both branches. In sparse mode the cache writes are skipped.
    dNode <- if(sparse) "u" else "D"
    muNode <- if(cache.mu) "mu" else dNode
    aruIndex <- if(sparse) model$getConstants()$aruIndex else c(0,0)
    loc <- matrix(0,capacity,2)
    # Screening needs no family-sized buffers for distances or means.
    dist <- matrix(0,if(fast.miss) 1 else capacity,J)
    meanDB <- matrix(0,if(fast.miss || !cache.mu) 1 else capacity,J)
    # NIMBLE treats a length-one setup vector as a scalar.
    lp <- numeric(max(2,capacity))
    empty <- numeric(J)
    missed <- rep(1,J)
  },
  run = function(k=double(0),point=double(1),threshold=double(0),previous=double(0)){
    returnType(double(0))
    loc[k,1:2] <<- point
    if(sparse){
      level <- -Inf
      if(fast.miss) level <- threshold
      lp[k] <<- mobileLocalLog(empty,point,model$X,aruIndex,0,model$beta0[1],model$beta1[1],
                              missed,model$sigma.d[1],mindB,level,previous)
      return(lp[k])
    }
    if(fast.miss){
      # One uniform for a call or an entire family. Each remaining log
      # miss probability is nonpositive, so rejection here is final.
      b0 <- model$beta0[1]
      b1 <- model$beta1[1]
      sd <- model$sigma.d[1]
      cutoff <- mindB-8.3*sd
      radius2 <- Inf
      if(b1<0){
        # Round the screening bound outwards and check mu at the boundary.
        radius <- max(0,(b0-cutoff+1e-10)/(-b1))
        radius2 <- radius*radius
      }
      value <- 0.0
      for(j in 1:J){
        dx <- point[1]-model$X[j,1]
        dy <- point[2]-model$X[j,2]
        d2 <- dx*dx+dy*dy
        if(d2<=radius2){
          mu <- b0+b1*sqrt(d2)
          if(mu>=cutoff){
            value <- value+pnorm(mindB,mu,sd,log=TRUE)
            if(previous+value<=threshold) return(-Inf)
          }
        }
      }
      lp[k] <<- value
    }else{
      dist[k,1:J] <<- GetD(point,model$X[1:J,1:2],1)
      if(cache.mu){
        meanDB[k,1:J] <<- GetMu(model$beta0[1],model$beta1[1],dist[k,1:J],1)
        lp[k] <<- ddBmobile(empty,meanDB[k,1:J],missed,model$sigma.d[1],mindB,1,TRUE)
      }else{
        lp[k] <<- ddBmobileD(empty,dist[k,1:J],model$beta0[1],model$beta1[1],
                             missed,model$sigma.d[1],mindB,1,TRUE)
      }
    }
    return(lp[k])
  },
  methods = list(
    activate = function(k=double(0),slot=double(0),id=double(0)){
      model$callID[slot] <<- id
      model$z.u[slot] <<- 1
      model$u[slot,1:2] <<- loc[k,1:2]
      if(!sparse & fast.miss){
        # Materialize a full cache only for a retained call.
        d <- GetD(loc[k,1:2],model$X[1:J,1:2],1)
        model[[dNode]][slot,1:J] <<- d
        if(cache.mu) model[[muNode]][slot,1:J] <<- GetMu(model$beta0[1],model$beta1[1],d,1)
      }else if(!sparse){
        model[[dNode]][slot,1:J] <<- dist[k,1:J]
        if(cache.mu) model[[muNode]][slot,1:J] <<- meanDB[k,1:J]
      }
      model$logProb_dB[slot,1] <<- lp[k]
      model$logProb_u[slot,1] <<- dnorm_censor(loc[k,1:2],model$s[id,1:2],
                                              model$sigma.u[1],1,TRUE)
    },
    deactivate = function(slot=double(0)){
      model$z.u[slot] <<- 0
      if(!sparse) model[[dNode]][slot,1:J] <<- empty
      if(cache.mu) model[[muNode]][slot,1:J] <<- empty
      model$logProb_dB[slot,1] <<- 0
      model$logProb_u[slot,1] <<- 0
    }
  )
)

# Only save the affected call rows for subsequent sampler rollbacks.
# The dB data are fixed, so only their log probabilities need copying.
mobileSaveNodes <- function(model,first,last,other=character()){
  if(first>last) stop("Increase M.u to leave room for missed calls.")
  rows <- model$getDependencies(paste0("u[",first,":",last,", 1:2]"))
  obs <- startsWith(rows,"dB[")
  if(length(other)) other <- model$expandNodeNames(other)
  list(values=c(other,rows[!obs]),dB=rows[obs])
}

# Unordered N-prior data augmentation.
# Propose a birth or death with equal probability, rejecting at boundaries.
# Draw the center, count and any call locations from their priors on birth.
# These proposal densities cancel against the corresponding model factors.
zSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control){
    M <- control$M
    J <- control$J
    grid <- control$grid
    mindB <- control$mindB
    # Rebuild the protected set when parent IDs are sampled.
    fixed.detected <- extractControlElement(control,"detected",rep(0,M))
    unknown <- is.null(control$detected)
    z.ups <- control$z.ups
    M.u <- control$M.u
    n.calls <- control$n.calls
    fast.miss <- extractControlElement(control,"fast.miss",FALSE)
    proposal <- missedCallProposal(model,J,mindB,M.u,fast.miss)
    saved <- mobileSaveNodes(model,n.calls+1,M.u,c("N.ind","calls","s","N.call"))
    saveNodes <- saved$values
    obsNodes <- saved$dB
  },
  run = function(){
    detected <- fixed.detected
    if(unknown){
      detected <- numeric(M)
      for(l in 1:n.calls) detected[model$callID[l]] <- 1
    }
    n.detected <- sum(detected)
    # Maintain compact lists of eligible indices throughout the sweep.
    on <- rep(0,M)
    off <- rep(0,M)
    n.on <- 0
    n.off <- 0
    for(i in 1:M){
      if(detected[i]==0){
        if(model$z.s[i]==1){
          n.on <- n.on+1
          on[n.on] <- i
        }else{
          n.off <- n.off+1
          off[n.off] <- i
        }
      }
    }
    free <- rep(0,M.u)
    n.free <- 0
    lp.miss <- rep(0,M)
    for(l in (n.calls+1):M.u){
      if(model$z.u[l]==0){
        n.free <- n.free+1
        free[n.free] <- l
      }else{
        id <- model$callID[l]
        lp.miss[id] <- lp.miss[id]+model$logProb_dB[l,1]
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
        m <- model$calls[pick]
        if(add==1) m <- rActivePois(1,model$lambda.C[1],1)
        if(add==1 & m>n.free){
          print("Insufficient call slots for a birth. Increase M.u.")
        }else{
          N.old <- model$N.ind[1]
          N.new <- N.old + 2*add-1
          cand <- rAC(1,model$pi.cell,model$cdf.cell,grid,add)
          lp.new <- 0
          if(add==1 & m>0){
            for(k in 1:m){
              point <- c(rnorm(1,cand[1],model$sigma.u[1]),
                         rnorm(1,cand[2],model$sigma.u[1]))
              lp.new <- lp.new + proposal$run(k,point,-Inf,0)
            }
          }
          # Keep D0 fixed. For a Poisson prior the corrected prior ratio
          # is lambda.ind/(n.on+1) on birth and n.on/lambda.ind on death.
          lp.N <- dpois(N.new,model$lambda.ind[1],log=TRUE)
          logMH <- lp.N - model$logProb_N.ind[1] +
                   logCountCorrection(N.old,N.new,n.detected) + lp.new-lp.miss[pick]
          if(decide(logMH)){
            model$N.ind[1] <<- N.new
            model$logProb_N.ind[1] <<- lp.N
            model$z.s[pick] <<- add
            model$calls[pick] <<- add*m
            model$s[pick,1:2] <<- cand
            model$logProb_calls[pick] <<- dActivePois(add*m,model$lambda.C[1],add,TRUE)
            model$logProb_s[pick,1] <<- dAC(cand,model$pi.cell,model$cdf.cell,grid,add,TRUE)
            lp.miss[pick] <- lp.new
            if(add==1){
              off[pos] <- off[n.off]
              n.off <- n.off-1
              n.on <- n.on+1
              on[n.on] <- pick
              if(m>0){
                for(k in 1:m){
                  slot <- free[n.free]
                  n.free <- n.free-1
                  proposal$activate(k,slot,pick)
                }
              }
            }else{
              on[pos] <- on[n.on]
              n.on <- n.on-1
              n.off <- n.off+1
              off[n.off] <- pick
              if(m>0){
                slots <- which(model$callID==pick & model$z.u==1)
                for(k in 1:m){
                  n.free <- n.free+1
                  free[n.free] <- slots[k]
                  proposal$deactivate(slots[k])
                }
              }
            }
          }
        }
      }
    }
    model$N.call[1] <<- M.u-n.free
    nimCopy(from=model,to=mvSaved,row=1,nodes=saveNodes,logProb=TRUE)
    nimCopy(from=model,to=mvSaved,row=1,nodes=obsNodes,logProbOnly=TRUE)
  },
  methods = list(reset=function(){})
)

# Draw whole undetected families after the missed calls of detected parents.
# Return the last occupied call row, or a negative capacity code so the
# caller can retry BOTH parts of the draw. Candidate counts are uncapped.
drawUndetectedMobile <- nimbleFunction(
  setup = function(model,M.s,M.u,J,grid,mindB,fast.miss){
    family <- missedCallProposal(model,J,mindB,M.u,fast.miss)
  },
  run = function(observed=double(1),firstFree=double(0)){
    returnType(double(0))
    last <- firstFree-1
    pool <- numeric(M.s)
    free <- 0
    for(i in 1:M.s){
      if(observed[i]==0){
        free <- free+1
        pool[free] <- i
        if(model$z.s[i]==1){
          model$z.s[i] <<- 0
          model$s[i,1:2] <<- c(0,0)
          model$calls[i] <<- 0
          model$logProb_s[i,1] <<- 0
          model$logProb_calls[i] <<- 0
        }
      }
    }
    n <- rpois(1,model$lambda.ind[1])
    if(n>0){
      for(a in 1:n){
        center <- rAC(1,model$pi.cell,model$cdf.cell,grid,1)
        m <- rpois(1,model$lambda.C[1])
        # One uniform per family. Every additional call can only reduce
        # its probability of being missed, so rejection can happen early.
        threshold <- log(runif(1,0,1))
        lp <- 0
        k <- 0
        while(k<m & threshold<lp){
          k <- k+1
          point <- c(rnorm(1,center[1],model$sigma.u[1]),
                     rnorm(1,center[2],model$sigma.u[1]))
          # Even an oversized family may be rejected. Test its full miss
          # event before declaring overflow, without indexing past M.u.
          lp <- lp+family$run(min(k,M.u),point,threshold,lp)
        }
        if(threshold<lp){
          if(free==0) return(-1)
          if(last+m>M.u) return(-2)
          pos <- 1+floor(runif(1,0,free))
          i <- pool[pos]
          pool[pos] <- pool[free]
          free <- free-1
          model$z.s[i] <<- 1
          model$s[i,1:2] <<- center
          model$calls[i] <<- m
          model$logProb_s[i,1] <<- dAC(center,model$pi.cell,model$cdf.cell,grid,1,TRUE)
          model$logProb_calls[i] <<- dActivePois(m,model$lambda.C[1],1,TRUE)
          if(m>0){
            for(j in 1:m){
              last <- last+1
              family$activate(j,last,i)
            }
          }
        }
      }
    }
    model$N.ind[1] <<- M.s-free
    model$logProb_N.ind[1] <<- dpois(model$N.ind[1],model$lambda.ind[1],log=TRUE)
    return(last)
  }
)

# Given s, missed calls form a thinned Poisson process. Detected calls
# occupy rows 1:n.calls and keep their locations and current parent IDs.
callSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    M.s <- control$M.s
    M.u <- control$M.u
    n.calls <- control$n.calls
    J <- control$J
    mindB <- control$mindB
    direct <- control$direct
    grid <- control$grid
    fast.miss <- extractControlElement(control,"fast.miss",FALSE)
    proposal <- missedCallProposal(model,J,mindB,1,fast.miss)
    parents <- drawUndetectedMobile(model,M.s,M.u,J,grid,mindB,fast.miss)
    other <- c("calls","N.call")
    if(direct) other <- c(other,"N.ind","s")
    saved <- mobileSaveNodes(model,n.calls+1,M.u,other)
    saveNodes <- saved$values
    obsNodes <- saved$dB
  },
  run = function(){
    observed <- rep(0,M.s)
    for(l in 1:n.calls){
      id <- model$callID[l]
      observed[id] <- observed[id]+1
    }
    # Condition on the total fitting in M.u. Restart the entire draw on
    # overflow so later parents are never disadvantaged by slot order.
    overflow <- TRUE
    attempts <- 0
    while(overflow){
      overflow <- FALSE
      attempts <- attempts+1
      last <- n.calls
      for(i in 1:M.s){
        if(model$z.s[i]==1 & (!direct | observed[i]>0)){
          n <- rpois(1,model$lambda.C[1])
          kept <- 0
          if(n>0){
            for(k in 1:n){
              cand <- c(rnorm(1,model$s[i,1],model$sigma.u[1]),
                        rnorm(1,model$s[i,2],model$sigma.u[1]))
              # Observation model enters only via P(all ARUs miss | u).
              threshold <- log(runif(1,0,1))
              lp <- proposal$run(1,cand,threshold,0)
              if(threshold<lp){
                if(last==M.u){
                  overflow <- TRUE
                }else{
                  last <- last+1
                  kept <- kept+1
                  proposal$activate(1,last,i)
                }
              }
            }
          }
          total <- observed[i]+kept
          if(model$calls[i]!=total){
            model$calls[i] <<- total
            model$logProb_calls[i] <<- dActivePois(total,model$lambda.C[1],1,TRUE)
          }
        }
      }
      if(direct & !overflow){
        last <- parents$run(observed,last+1)
        overflow <- last<0
      }
      if(overflow){
        if(attempts==1){
          if(last== -1) print("Undetected individuals exceeded capacity. Increase M.s and refit.")
          else print("Missed calls exceeded capacity. Increase M.u and refit.")
        }
        if(attempts>=100) nimStop("Too few slots for a full draw. Check M.s and M.u.")
      }
    }
    if(last<M.u){
      for(l in (last+1):M.u){
        if(model$z.u[l]==1) proposal$deactivate(l)
      }
    }
    model$N.call[1] <<- last
    nimCopy(from=model,to=mvSaved,row=1,nodes=saveNodes,logProb=TRUE)
    nimCopy(from=model,to=mvSaved,row=1,nodes=obsNodes,logProbOnly=TRUE)
  },
  methods = list(reset=function(){})
)

# Each detected call has one proposal SD for its joint (x,y) random walk.
# Missed calls are already updated by thinning. Save the rows once per sweep.
uSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    n.calls <- control$n.calls
    mindB <- control$mindB
    J <- control$J
    scale <- extractControlElement(control,"scale",0.2)
    adaptive <- extractControlElement(control,"adaptive",TRUE)
    passes <- extractControlElement(control,"passes",1)
    joint.ID <- extractControlElement(control,"joint.ID",FALSE)
    fast.ID <- joint.ID && extractControlElement(control,"fast.ID",FALSE)
    # Only the joint sampler uses the center cache. Refill before every sweep.
    cacheSize <- if(fast.ID) max(2,nrow(model$s)) else 2
    centerX <- numeric(cacheSize)
    centerY <- numeric(cacheSize)
    extra <- if(fast.ID) 2 else 1
    cache.mu <- "mu" %in% model$getVarNames()
    sparse <- !("D" %in% model$getVarNames())
    # NIMBLE resolves both branches. In sparse mode the cache writes are skipped.
    dNode <- if(sparse) "u" else "D"
    muNode <- if(cache.mu) "mu" else dNode
    aruIndex <- if(sparse) model$getConstants()$aruIndex else c(0,0)
    rotate <- extractControlElement(control,"rotate",FALSE)
    reflect.single <- extractControlElement(control,"reflect.single",FALSE)
    if("calls.detected" %in% model$getVarNames()){
      if(rotate && !joint.ID) stop("Unknown-ID rotations require joint location and ID updates.")
      if(reflect.single) stop("Single-ARU reflection requires known caller IDs.")
    }
    singleAttempts <- 0
    singleAccepted <- 0
    rotations <- 0
    rotations.accepted <- 0
    reflect <- extractControlElement(control,"reflect",FALSE)
    reflections <- 0
    reflections.accepted <- 0
    idNodes <- model$expandNodeNames("calls")
    if(joint.ID){
      if(!("calls.detected" %in% model$getVarNames()))
        stop("The joint location and ID update requires the unknown-ID mobile model.")
      idNodes <- c(idNodes,model$expandNodeNames(c("calls.detected","n.ind.obs")))
    }
    adaptInterval <- extractControlElement(control,"adaptInterval",50)
    adaptUntil <- extractControlElement(control,"adaptUntil",500)
    targetRate <- extractControlElement(control,"targetRate",0.35)
    if(!is.finite(scale) || scale<=0) stop("Supply a positive u proposal scale.")
    if(!is.finite(passes) || passes<1 || passes!=floor(passes)) stop("passes must be a positive integer.")
    if(!is.finite(adaptInterval) || adaptInterval<1 || adaptInterval!=floor(adaptInterval))
      stop("adaptInterval must be a positive integer.")
    if(!is.finite(adaptUntil) || adaptUntil<0 || adaptUntil!=floor(adaptUntil))
      stop("adaptUntil must be a nonnegative integer.")
    if(!is.finite(targetRate) || targetRate<=0 || targetRate>=1) stop("Invalid target acceptance rate.")
    # Recorder indices for the fixed observations, grouped by detected call.
    hits <- lapply(seq_len(n.calls),function(l) which(!model$zeros[l,]))
    if(any(lengths(hits)==0)) stop("Each detected call must have at least one detection.")
    hitStart <- c(1,1+cumsum(lengths(hits)))
    # NIMBLE treats length-one setup vectors as scalars.
    hitARU <- c(unlist(hits),1L)
    # Precompute unit normals for the lines through two distinct ARUs.
    # A co-located pair has no unique line, so use the ordinary walk only.
    mirror <- matrix(0,max(2,n.calls),2)
    can.reflect <- rep(FALSE,max(2,n.calls))
    if(reflect){
      for(rowID in which(lengths(hits)==2)){
        pair <- hits[[rowID]]
        axisX <- model$X[pair[2],1]-model$X[pair[1],1]
        axisY <- model$X[pair[2],2]-model$X[pair[1],2]
        len <- sqrt(axisX*axisX+axisY*axisY)
        if(len>0){
          mirror[rowID,] <- c(-axisY,axisX)/len
          can.reflect[rowID] <- TRUE
        }
      }
    }
    scales <- rep(scale,max(2,n.calls))
    batchAccepted <- numeric(max(2,n.calls))
    accepted <- numeric(max(2,n.calls))
    iterations <- 0
    proposals <- 0
    earlyRejected <- 0
    saved <- mobileSaveNodes(model,1,n.calls)
    saveNodes <- saved$values
    obsNodes <- saved$dB
  },
  run = function() {
    # Report actual per-proposal acceptance after warmup, including all passes.
    if(iterations==adaptUntil){
      singleAttempts <<- 0
      singleAccepted <<- 0
      rotations <<- 0
      rotations.accepted <<- 0
      reflections <<- 0
      reflections.accepted <<- 0
      proposals <<- 0
      earlyRejected <<- 0
      for(l in 1:n.calls) accepted[l] <<- 0
    }
    iterations <<- iterations+1
    proposals <<- proposals+passes
    tuning <- adaptive & iterations<=adaptUntil
    if(joint.ID){
      active <- which(model$z.s==1)
      n.active <- length(active)
      if(fast.ID){
        # Neither z.s nor s changes between calls, rotations or passes.
        for(j in 1:n.active){
          centerX[j] <<- model$s[active[j],1]
          centerY[j] <<- model$s[active[j],2]
        }
      }
      prec <- 0.5/(model$sigma.u[1]*model$sigma.u[1])
    }
    for(pass in 1:passes){
      for(l in 1:n.calls){
        # All moves use the same active parents. Retain the marginalized
        # weights between moves and restore the parent once at the end.
        id <- model$callID[l]
        if(joint.ID) current <- parentWeights(model$u[l,1:2],active,prec)
        moves <- 1
        singleMirror <- FALSE
        if(hitStart[l+1]-hitStart[l]==1){
          if(rotate) moves <- moves+1
          if(reflect.single){
            # The center may change between sweeps. The ARU and center
            # define a fixed axis for the duration of this call update.
            aru <- hitARU[hitStart[l]]
            parentDX <- model$s[id,1]-model$X[aru,1]
            parentDY <- model$s[id,2]-model$X[aru,2]
            len2 <- parentDX*parentDX+parentDY*parentDY
            if(len2>0){
              singleMirror <- TRUE
              moves <- moves+1
            }
          }
        }
        if(can.reflect[l]) moves <- 2
        moved <- FALSE
        for(move in 1:moves){
          if(move==1){
            u.cand <- c(rnorm(1,model$u[l,1],scales[l]),rnorm(1,model$u[l,2],scales[l]))
          }else if(can.reflect[l]){
            # Reflect the retained location across the line through the two ARUs.
            # The reverse move is the same reflection, with unit absolute Jacobian.
            reflections <<- reflections+1
            aru <- hitARU[hitStart[l]]
            dx <- model$u[l,1]-model$X[aru,1]
            dy <- model$u[l,2]-model$X[aru,2]
            shift <- 2*(dx*mirror[l,1]+dy*mirror[l,2])
            u.cand <- c(model$u[l,1]-shift*mirror[l,1],model$u[l,2]-shift*mirror[l,2])
          }else if(singleMirror & move==moves){
            # Reflect the retained u after the walk and optional rotation.
            # Distances to both the detecting ARU and the parent are fixed.
            singleAttempts <<- singleAttempts+1
            aru <- hitARU[hitStart[l]]
            dx <- model$u[l,1]-model$X[aru,1]
            dy <- model$u[l,2]-model$X[aru,2]
            twice <- 2*(dx*parentDX+dy*parentDY)/len2
            u.cand <- c(model$X[aru,1]+twice*parentDX-dx,model$X[aru,2]+twice*parentDY-dy)
          }else{
            # Uniform angle on the circle about the sole detecting ARU.
            # The proposal is symmetric, including its radial Jacobian.
            rotations <<- rotations+1
            aru <- hitARU[hitStart[l]]
            if(sparse){
              dx <- model$u[l,1]-model$X[aru,1]
              dy <- model$u[l,2]-model$X[aru,2]
              radius <- sqrt(dx*dx+dy*dy)
            }else radius <- model[[dNode]][l,aru]
            angle <- runif(1,0,6.283185307179586)
            u.cand <- c(model$X[aru,1]+radius*cos(angle),model$X[aru,2]+radius*sin(angle))
          }
          if(joint.ID){
            candidate <- parentWeights(u.cand,active,prec)
            ll.u.cand <- candidate[n.active+1]
            logProb.initial <- current[n.active+1]+model$logProb_dB[l,1]
          }else{
            ll.u.cand <- dnorm_censor(u.cand,model$s[id,1:2],model$sigma.u[1],1,TRUE)
            logProb.initial <- model$logProb_u[l,1]+model$logProb_dB[l,1]
          }

          # Each omitted nondetection adds log P(miss) <= 0 to the proposed
          # likelihood. Keep the full likelihood in the denominator.
          ll.hit <- 0
          for(k in hitStart[l]:(hitStart[l+1]-1)){
            j <- hitARU[k]
            dx <- u.cand[1]-model$X[j,1]
            dy <- u.cand[2]-model$X[j,2]
            mu.hit <- model$beta0[1]+model$beta1[1]*sqrt(dx*dx+dy*dy)
            ll.hit <- ll.hit+dnorm(model$dB[l,j],mu.hit,model$sigma.d[1],log=TRUE)
          }
          upper <- ll.u.cand+ll.hit-logProb.initial
          # Match decide(): only draw early when the full ratio cannot be positive.
          draw <- 0
          early <- FALSE
          if(upper<=0){
            draw <- runif(1,0,1)
            early <- draw>=exp(upper)
          }
          accept <- FALSE
          if(early){
            if(move==1) earlyRejected <<- earlyRejected+1
          }else{
            # Evaluate the remaining proposals with the configured observation model.
            if(sparse){
              ll.dB.cand <- mobileLocalLog(model$dB[l,1:J],u.cand,model$X,aruIndex,
                                           hitStart[l+1]-hitStart[l],model$beta0[1],model$beta1[1],
                                           model$zeros[l,1:J],model$sigma.d[1],mindB,-Inf,0)
            }else{
              D.cand <- GetD(u=u.cand, X=model$X[1:J,1:2], z.u=1)
              if(cache.mu){
                mu.cand <- GetMu(beta0=model$beta0[1],beta1=model$beta1[1],D=D.cand,z.u=1)
                ll.dB.cand <- ddBmobile(model$dB[l,1:J],mu.cand,model$zeros[l,1:J],
                                        model$sigma.d[1],mindB,1,TRUE)
              }else{
                ll.dB.cand <- ddBmobileD(model$dB[l,1:J],D.cand,model$beta0[1],model$beta1[1],
                                         model$zeros[l,1:J],model$sigma.d[1],mindB,1,TRUE)
              }
            }

            log_MH_ratio <- ll.u.cand+ll.dB.cand-logProb.initial
            if(upper<=0){
              accept <- draw<exp(log_MH_ratio)
            }else{
              accept <- decide(log_MH_ratio)
            }

            if(accept) {
              moved <- TRUE
              if(joint.ID) current <- candidate
              if(move==1){
                accepted[l] <<- accepted[l]+1
                if(tuning) batchAccepted[l] <<- batchAccepted[l]+1
              }else if(can.reflect[l]){
                reflections.accepted <<- reflections.accepted+1
              }else if(singleMirror & move==moves){
                singleAccepted <<- singleAccepted+1
              }else{
                rotations.accepted <<- rotations.accepted+1
              }
              model$u[l,1:2] <<- u.cand
              if(!sparse) model[[dNode]][l,1:J] <<- D.cand
              if(cache.mu) model[[muNode]][l,1:J] <<- mu.cand
              if(!joint.ID) model$logProb_u[l,1] <<- ll.u.cand
              model$logProb_dB[l,1] <<- ll.dB.cand
            }
          }
        }
        if(joint.ID){
          # Restore the parent even if all location proposals were rejected.
          if(fast.ID){
            mass <- current[n.active+2]
            for(j in 1:n.active) current[j] <- current[j]/mass
          }
          pick <- active[rcat(1,prob=current[1:n.active])]
          if(pick!=id){
            model$calls[id] <<- model$calls[id]-1
            model$calls[pick] <<- model$calls[pick]+1
            model$callID[l] <<- pick
          }
          if(moved | pick!=id){
            model$logProb_u[l,1] <<- dnorm_censor(model$u[l,1:2],model$s[pick,1:2],
                                                 model$sigma.u[1],1,TRUE)
          }
        }
      }
    }
    if(tuning & iterations %% adaptInterval==0){
      gain <- 2/sqrt(iterations/adaptInterval)
      for(l in 1:n.calls){
        rate <- batchAccepted[l]/(passes*adaptInterval)
        scales[l] <<- scales[l]*exp(gain*(rate-targetRate))
        batchAccepted[l] <<- 0
      }
    }
    if(joint.ID){
      model$calculate(idNodes)
      nimCopy(from=model,to=mvSaved,row=1,nodes=idNodes,logProb=TRUE)
    }
    nimCopy(from=model,to=mvSaved,row=1,nodes=saveNodes,logProb=TRUE)
    nimCopy(from=model,to=mvSaved,row=1,nodes=obsNodes,logProbOnly=TRUE)
  },
  methods = list(
    # Entry n+1 is the log mixture sum. In fast mode keep shifted weights
    # and their mass (n+2) until the final draw, including after rejection.
    parentWeights = function(point=double(1),active=integer(1),prec=double(0)){
      returnType(double(1))
      n <- length(active)
      out <- numeric(n+extra)
      top <- -Inf
      if(fast.ID){
        for(j in 1:n){
          dx <- point[1]-centerX[j]
          dy <- point[2]-centerY[j]
          out[j] <- -prec*(dx*dx+dy*dy)
          if(out[j]>top) top <- out[j]
        }
      }else{
        for(j in 1:n){
          i <- active[j]
          dx <- point[1]-model$s[i,1]
          dy <- point[2]-model$s[i,2]
          out[j] <- -prec*(dx*dx+dy*dy)
          if(out[j]>top) top <- out[j]
        }
      }
      mass <- 0.0
      for(j in 1:n){
        out[j] <- exp(out[j]-top)
        mass <- mass+out[j]
      }
      if(fast.ID){
        out[n+2] <- mass
      }else{
        for(j in 1:n) out[j] <- out[j]/mass
      }
      out[n+1] <- top+log(mass)
      return(out)
    },
    getScales = function(){
      returnType(double(1))
      return(scales[1:n.calls])
    },
    getAcceptance = function(){
      returnType(double(1))
      return(accepted[1:n.calls]/max(1,proposals))
    },
    getEarlyRejection = function(){
      returnType(double(0))
      return(earlyRejected/max(1,n.calls*proposals))
    },
    getSingleReflections = function(){
      returnType(double(1))
      return(c(singleAccepted,singleAttempts))
    },
    getReflections = function(){
      returnType(double(1))
      return(c(reflections.accepted,reflections))
    },
    getRotations = function(){
      returnType(double(1))
      return(c(rotations.accepted,rotations))
    },
    reset = function(){
      iterations <<- 0
      singleAttempts <<- 0
      singleAccepted <<- 0
      rotations <<- 0
      rotations.accepted <<- 0
      reflections <<- 0
      reflections.accepted <<- 0
      proposals <<- 0
      earlyRejected <<- 0
      for(l in 1:n.calls){
        scales[l] <<- scale
        batchAccepted[l] <<- 0
        accepted[l] <<- 0
      }
    }
  )
)

# Exact truncated normal for one coordinate of an activity center.
# Reflect left tails and use an exponential envelope for right tails.
# A uniform envelope handles narrow intervals without slow rejection.
rCenterCoord <- nimbleFunction(
  run = function(center=double(0),sd=double(0),lo=double(0),hi=double(0)){
    returnType(double(0))
    a <- (lo-center)/sd
    b <- (hi-center)/sd
    signDir <- 1
    if(b<0){
      tmp <- a
      a <- -b
      b <- -tmp
      signDir <- -1
    }
    nearest <- max(0,a)
    x <- 0
    ok <- FALSE
    if((b-a)*(1+nearest)<1.5){
      while(!ok){
        x <- runif(1,a,b)
        ok <- log(runif(1,0,1)) < -0.5*(x-nearest)*(x+nearest)
      }
    }else if(a<=0){
      while(!ok){
        x <- rnorm(1,0,1)
        ok <- x>=a & x<=b
      }
    }else{
      rate <- 0.5*(a+sqrt(a*a+4))
      while(!ok){
        x <- a+rexp(1,rate=rate)
        if(x<=b) ok <- log(runif(1,0,1)) < -0.5*(x-rate)^2
      }
    }
    return(center+signDir*sd*x)
  }
)

# Under sigma.u ~ Uniform(0,upper), precision has a gamma conditional
# with shape n - 1/2 and rate SSE/2, restricted to tau >= 1/upper^2.
rMovementSD <- nimbleFunction(
  run = function(n=double(0),sse=double(0),upper=double(0)){
    returnType(double(0))
    if(n==0) return(runif(1,0,upper))
    if(sse<=0) nimStop("Zero movement residual. Check the initial call locations.")
    shape <- n-0.5
    # Work with a unit-rate gamma. Use a shifted exponential envelope
    # when only a remote upper tail is allowed by the prior.
    lower <- 0.5*sse/(upper*upper)
    g <- 0
    if(lower>shape+sqrt(shape)){
      rate <- 1-max(0,shape-1)/lower
      ok <- FALSE
      while(!ok){
        y <- rexp(1,rate=rate)
        g <- lower+y
        ok <- log(runif(1,0,1)) < (shape-1)*log(g/lower)-(1-rate)*y
      }
    }else{
      while(g<=lower) g <- rgamma(1,shape=shape,rate=1)
    }
    return(sqrt(0.5*sse/g))
  }
)

# Log normal mass of each cell interval along one axis. Evaluate each
# edge once in its smaller tail, even for call means outside the grid.
logCenterMass <- nimbleFunction(
  run = function(center=double(0),sd=double(0),origin=double(0),res=double(0),n=double(0)){
    returnType(double(1))
    out <- numeric(n)
    a <- (origin-center)/sd
    left <- pnorm(-abs(a),0,1,log=TRUE)
    for(i in 1:n){
      b <- (origin+i*res-center)/sd
      right <- pnorm(-abs(b),0,1,log=TRUE)
      if(b<=0){
        out[i] <- right+log1p(-exp(left-right))
      }else if(a>=0){
        out[i] <- left+log1p(-exp(right-left))
      }else{
        out[i] <- log(1-exp(left)-exp(right))
      }
      a <- b
      left <- right
    }
    return(out)
  }
)

# Given m calls, the center likelihood is a normal kernel about their
# mean. Integrate it over each cell and multiply by that cell's prior.
# The common inverse cell area cancels. Within the chosen cell the two
# coordinates are independent truncated normals.
rCenterDcov <- nimbleFunction(
  run = function(center=double(1),sd=double(0),log.pi=double(1),grid=double(1)){
    returnType(double(1))
    res <- grid[3]
    nx <- grid[4]
    ny <- grid[5]
    px <- logCenterMass(center[1],sd,grid[1],res,nx)
    py <- logCenterMass(center[2],sd,grid[2],res,ny)
    log.w <- numeric(nx*ny)
    for(j in 1:ny){
      for(i in 1:nx){
        cell <- i+(j-1)*nx
        log.w[cell] <- log.pi[cell]+px[i]+py[j]
      }
    }
    w <- exp(log.w-max(log.w))
    pick <- rcat(1,w/sum(w))
    iy <- floor((pick-1)/nx)
    ix <- pick-1-iy*nx
    x0 <- grid[1]+ix*res
    y0 <- grid[2]+iy*res
    x <- rCenterCoord(center[1],sd,x0,x0+res)
    y <- rCenterCoord(center[2],sd,y0,y0+res)
    return(c(x,y))
  }
)

# The final two entries in fast mode bound the nonzero cell masses.
# At 39 SD the smaller Gaussian tail is already zero in double precision.
# Keep the original edge arithmetic, including a cell straddling the mean.
centerMass <- nimbleFunction(
  run = function(center=double(0),sd=double(0),origin=double(0),res=double(0),n=double(0),
                 fast.grid=logical(0,default=FALSE)){
    returnType(double(1))
    first <- 1
    last <- n
    if(fast.grid){
      p <- numeric(n+2)
      # Skip an interval only if both edges are in the same underflow tail.
      while(first<n & (origin+first*res-center)/sd<= -39) first <- first+1
      while(last>first & (origin+(last-1)*res-center)/sd>=39) last <- last-1
    }else p <- numeric(n)
    a <- (origin+(first-1)*res-center)/sd
    left <- 0.0
    if(!fast.grid | abs(a)<39) left <- pnorm(-abs(a),0,1)
    for(i in first:last){
      b <- (origin+i*res-center)/sd
      right <- 0.0
      if(!fast.grid | abs(b)<39) right <- pnorm(-abs(b),0,1)
      if(a<0 & b>0){
        p[i] <- 1-left-right
      }else{
        p[i] <- abs(left-right)
      }
      a <- b
      left <- right
    }
    if(fast.grid){
      # A single zero element denotes an empty axis. The caller then uses
      # the full log-scale fallback, just as for a masked-out region.
      while(first<last & p[first]==0) first <- first+1
      while(last>first & p[last]==0) last <- last-1
      p[n+1] <- first
      p[n+2] <- last
    }
    return(p)
  }
)

# Draw from the same cell weights as rCenterDcov without constructing
# the full grid of log weights. Only the normal kernel is separable.
rCenterDcovRows <- nimbleFunction(
  run = function(center=double(1),sd=double(0),prob=double(1),grid=double(1),
                 fast.grid=logical(0,default=FALSE)){
    returnType(double(1))
    res <- grid[3]
    nx <- grid[4]
    ny <- grid[5]
    px <- centerMass(center[1],sd,grid[1],res,nx,fast.grid)
    py <- centerMass(center[2],sd,grid[2],res,ny,fast.grid)
    xlo <- 1
    xhi <- nx
    ylo <- 1
    yhi <- ny
    if(fast.grid){
      xlo <- px[nx+1]
      xhi <- px[nx+2]
      ylo <- py[ny+1]
      yhi <- py[ny+2]
    }
    row.cdf <- numeric(ny)
    total <- 0
    for(j in ylo:yhi){
      if(py[j]>0){
        mass <- 0
        for(i in xlo:xhi) mass <- mass+px[i]*prob[i+(j-1)*nx]
        total <- total+py[j]*mass
      }
      row.cdf[j] <- total
    }
    # A mean outside habitat can leave only extreme tail probabilities.
    if(total<1e-100) return(rCenterDcov(center,sd,log(prob),grid))

    # Invert one uniform in the original x-fastest cell order. Its
    # residual within the selected row determines the column.
    u <- runif(1,0,total)
    row <- ylo
    while(row.cdf[row]<u & row<yhi) row <- row+1
    if(row>ylo) u <- u-row.cdf[row-1]
    u <- u/py[row]
    col <- 1
    for(i in xlo:xhi){
      mass <- px[i]*prob[i+(row-1)*nx]
      if(u>0 & mass>0){
        col <- i
        u <- u-mass
      }
    }
    x0 <- grid[1]+(col-1)*res
    y0 <- grid[2]+(row-1)*res
    x <- rCenterCoord(center[1],sd,x0,x0+res)
    y <- rCenterCoord(center[2],sd,y0,y0+res)
    return(c(x,y))
  }
)

# Two successive Gibbs updates. Share a single refresh of the movement
# densities since neither update changes detection conditional on u.
sSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    M.s <- control$M.s
    M.u <- control$M.u
    grid <- control$grid
    upper <- control$sigma.u.max
    updateCenter <- control$updateCenter
    fast.grid <- extractControlElement(control,"fast.grid",FALSE)
    saveNodes <- model$expandNodeNames(target)
    moveNodes <- model$expandNodeNames("u")
  },
  run = function(){
    sums <- matrix(0,M.s,2)
    for(l in 1:M.u){
      if(model$z.u[l]==1){
        id <- model$callID[l]
        sums[id,1] <- sums[id,1]+model$u[l,1]
        sums[id,2] <- sums[id,2]+model$u[l,2]
      }
    }
    for(i in 1:M.s){
      # A direct draw has already refreshed all undetected families.
      if(model$z.s[i]==1 & updateCenter[i]==1){
        m <- model$calls[i]
        if(m==0){
          model$s[i,1:2] <<- rAC(1,model$pi.cell,model$cdf.cell,grid,1)
        }else{
          sd <- model$sigma.u[1]/sqrt(m)
          model$s[i,1:2] <<- rCenterDcovRows(sums[i,1:2]/m,sd,model$pi.cell,grid,fast.grid)
        }
        model$logProb_s[i,1] <<- dAC(model$s[i,1:2],model$pi.cell,model$cdf.cell,grid,1,TRUE)
      }
    }
    # Inactive centers remain (0,0). Use the newly sampled centers.
    sse <- 0
    n <- 0
    for(l in 1:M.u){
      if(model$z.u[l]==1){
        id <- model$callID[l]
        sse <- sse+(model$u[l,1]-model$s[id,1])^2+(model$u[l,2]-model$s[id,2])^2
        n <- n+1
      }
    }
    model$sigma.u[1] <<- rMovementSD(n,sse,upper)
    # The sigma.u prior stays constant. Refresh only active movement densities.
    for(l in 1:M.u){
      if(model$z.u[l]==1){
        id <- model$callID[l]
        model$logProb_u[l,1] <<- dnorm_censor(model$u[l,1:2],model$s[id,1:2],
                                             model$sigma.u[1],1,TRUE)
      }
    }
    nimCopy(from=model,to=mvSaved,row=1,nodes=saveNodes,logProb=TRUE)
    nimCopy(from=model,to=mvSaved,row=1,nodes=moveNodes,logProbOnly=TRUE)
  },
  methods = list(reset=function(){})
)
