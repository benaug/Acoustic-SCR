# Aggregate the raw histories once after each ID sweep. The first column
# counts calls. The remaining three blocks contain per-ARU counts and the first
# two sums of powers of dB above threshold, as in aggregateStationary().
groupCalls <- nimbleFunction(
  run = function(ID=double(1),first=double(1),aru=double(1),excess=double(1),
                 M=double(0),J=double(0)){
    returnType(double(2))
    out <- matrix(0,M,1+3*J)
    for(l in 1:length(ID)){
      i <- ID[l]
      out[i,1] <- out[i,1]+1
      for(h in first[l]:(first[l+1]-1)){
        j <- aru[h]+1
        out[i,j] <- out[i,j]+1
        out[i,j+J] <- out[i,j+J]+excess[h]
        out[i,j+2*J] <- out[i,j+2*J]+excess[h]*excess[h]
      }
    }
    return(out)
  }
)

# The marginal count factors include 1/k!. Assigning individually indexed
# calls to parents contributes k! for each parent, up to a global constant.
dIDhistory <- nimbleFunction(
  run = function(x=double(0),n.detect=double(1),k=double(0),sum.excess=double(1),
                 ss.excess=double(1),D=double(1),beta0=double(0),beta1=double(0),sigma.d=double(0),mindB=double(0),
                 logF=double(1),z=double(0),log=integer(0)){
    returnType(double(0))
    lp <- dStationary(n.detect,k,sum.excess,ss.excess,D,beta0,beta1,sigma.d,mindB,logF,z,TRUE)+lgamma(k+1)
    if(log) return(lp)
    return(exp(lp))
  }
)

rIDhistory <- nimbleFunction(
  run = function(n=integer(0),n.detect=double(1),k=double(0),sum.excess=double(1),
                 ss.excess=double(1),D=double(1),beta0=double(0),beta1=double(0),sigma.d=double(0),mindB=double(0),
                 logF=double(1),z=double(0)){
    returnType(double(0))
    return(1)
  }
)

# One Gibbs sweep over detected calls. The set of active individuals is
# fixed during the sweep. A currently undetected individual can gain an ID.
IDSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    M <- control$M
    n.calls <- control$n.calls
    first <- control$first
    aru <- c(control$aru,0)
    excess <- c(control$excess,0)
    mindB <- control$mindB
    sparse <- "local.obs" %in% model$getVarNames()
    weight <- logCountWeight(model)
    calcNodes <- model$getDependencies("ID")
    # All detecting recorders must be scored for every possible parent.
    # Reuse the terms across calls without a persistent parent-by-ARU cache.
    observed <- unique(as.numeric(control$aru))
    nObserved <- length(observed)
    hitARU <- c(observed,0)
    J <- nrow(model$X)
    dNode <- if(sparse) "s" else "D"
    lfNode <- if(sparse) "s" else "logF"
  },
  run = function(){
    ID.curr <- model$ID
    calls.detected <- model$calls.detected
    z <- model$z

    # Start with all ARUs missed and replace the terms for observed ARUs.
    # The first-call count weight can be reused even if the group empties.
    ll.y <- matrix(-Inf,M,n.calls)
    empty <- numeric(M)
    mu <- numeric(J)
    lf <- numeric(J)
    sd <- model$sigma.d[1]
    cutoff <- mindB-8.3*sd
    for(i in 1:M){
      if(z[i]==1){
        empty[i] <- weight$run(0,model$log.q[i])
        if(sparse){
          for(p in 1:nObserved){
            j <- hitARU[p]
            dx <- model$s[i,1]-model$X[j,1]
            dy <- model$s[i,2]-model$X[j,2]
            mu[j] <- model$beta0[1]+model$beta1[1]*sqrt(dx*dx+dy*dy)
            lf[j] <- 0.0
            if(mu[j]>=cutoff) lf[j] <- pnorm(mindB,mu[j],sd,log=TRUE)
          }
        }
        for(l in 1:n.calls){
          lp <- model$log.q[i]
          for(h in first[l]:(first[l+1]-1)){
            j <- aru[h]
            if(sparse){
              lp <- lp-lf[j]+dnorm(mindB+excess[h],mu[j],sd,log=TRUE)
            }else{
              lp <- lp-model[[lfNode]][i,j]+dnorm(mindB+excess[h],model$beta0[1]+model$beta1[1]*model[[dNode]][i,j],sd,log=TRUE)
            }
          }
          ll.y[i,l] <- lp
        }
      }
    }

    for(l in 1:n.calls){
      out <- ID.curr[l]
      calls.detected[out] <- calls.detected[out]-1
      log.probs <- ll.y[1:M,l]
      for(i in 1:M){
        if(z[i]==1){
          if(calls.detected[i]==0){
            log.probs[i] <- log.probs[i]+empty[i]
          }else{
            log.probs[i] <- log.probs[i]+weight$run(calls.detected[i],model$log.q[i])
          }
        }
      }
      total.probs <- exp(log.probs-max(log.probs))
      ID.curr[l] <- rcat(1,prob=total.probs/sum(total.probs))
      calls.detected[ID.curr[l]] <- calls.detected[ID.curr[l]]+1
    }

    model$ID <<- ID.curr
    model$calculate(calcNodes)
    nimCopy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods = list(reset=function(){})
)

# Same sequential Gibbs update, with rows only for active parents and
# columns only for ARUs with recordings. Rebuild after s or z can change.
IDSamplerFast <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    M <- control$M
    n.calls <- control$n.calls
    first <- control$first
    mindB <- control$mindB
    observed <- unique(as.numeric(control$aru))
    nObserved <- length(observed)
    # Pad setup vectors for the single-recording case in NIMBLE.
    hitARU <- c(observed,0)
    column <- c(match(control$aru,observed),0)
    reading <- c(mindB+control$excess,0)
    sparse <- "local.obs" %in% model$getVarNames()
    dNode <- if(sparse) "s" else "D"
    lfNode <- if(sparse) "s" else "logF"
    zt <- "theta.C" %in% model$getVarNames()
    weight <- logCountWeight(model)
    calcNodes <- model$getDependencies("ID")
  },
  run = function(){
    ID.curr <- model$ID
    active <- which(model$z==1)
    n <- length(active)
    slot <- numeric(M)
    mu <- matrix(0,n,nObserved)
    lf <- matrix(0,n,nObserved)
    base <- numeric(n)
    count <- numeric(n)
    logQ <- numeric(n)
    sd <- model$sigma.d[1]
    halfPrecision <- 0.5/(sd*sd)
    cutoff <- mindB-8.3*sd
    b0 <- model$beta0[1]
    b1 <- model$beta1[1]
    for(a in 1:n){
      i <- active[a]
      slot[i] <- a
      base[a] <- model$log.q[i]
      if(zt){
        logQ[a] <- base[a]
        count[a] <- model$calls.detected[i]
        base[a] <- logQ[a]+weight$run(count[a],logQ[a])
      }
      # Every recorded signal is scored, even for distant candidate parents.
      for(p in 1:nObserved){
        j <- hitARU[p]
        if(sparse){
          dx <- model$s[i,1]-model$X[j,1]
          dy <- model$s[i,2]-model$X[j,2]
          mu[a,p] <- b0+b1*sqrt(dx*dx+dy*dy)
          if(mu[a,p]>=cutoff) lf[a,p] <- pnorm(mindB,mu[a,p],sd,log=TRUE)
        }else{
          mu[a,p] <- b0+b1*model[[dNode]][i,j]
          lf[a,p] <- model[[lfNode]][i,j]
        }
      }
    }

    for(l in 1:n.calls){
      # Poisson weights cancel. For ztNB, remove the focal call before
      # scoring. logCountWeight handles the special zero-count ratio.
      if(zt){
        old <- slot[ID.curr[l]]
        saved <- base[old]
        count[old] <- count[old]-1
        base[old] <- logQ[old]+weight$run(count[old],logQ[old])
      }
      # Replace the missed terms for the recorded ARUs. The normal
      # density's normalization is constant across parents for this call.
      scores <- base
      for(h in first[l]:(first[l+1]-1)){
        p <- column[h]
        y <- reading[h]
        for(a in 1:n){
          residual <- y-mu[a,p]
          scores[a] <- scores[a]-lf[a,p]-halfPrecision*residual*residual
        }
      }
      probs <- exp(scores-max(scores))
      pick <- rcat(1,prob=probs/sum(probs))
      ID.curr[l] <- active[pick]
      if(zt){
        count[pick] <- count[pick]+1
        if(pick==old){
          base[pick] <- saved
        }else{
          base[pick] <- logQ[pick]+weight$run(count[pick],logQ[pick])
        }
      }
    }
    model$ID <<- ID.curr
    model$calculate(calcNodes)
    nimCopy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods = list(reset=function(){})
)


# Adapted from Group SCR's IDSamplerMergeSplit. Group members here are
# individually indexed calls. Their undetected counterparts are integrated out.
IDSamplerMergeSplit <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    M <- control$M
    ni <- control$n.calls
    J <- control$J
    grid <- control$grid
    mindB <- control$mindB
    first <- control$first
    aru <- c(control$aru,0)
    excess <- c(control$excess,0)
    cluster.ups <- control$cluster.ups
    p.split <- control$p.split
    prop.multiplier <- control$prop.multiplier
    count.split <- extractControlElement(control,"count.split",FALSE)
    if(p.split<=0 || p.split>=1 || prop.multiplier<=0 || cluster.ups<1 ||
       cluster.ups!=floor(cluster.ups)) stop("Invalid split-merge controls.")
    # Mean location of the ARUs detecting each call, as in Group SCR.
    xy <- matrix(0,ni,2)
    for(l in seq_len(ni)){
      hits <- control$aru[first[l]:(first[l+1]-1)]
      xy[l,] <- colMeans(control$X[hits,1:2,drop=FALSE])
    }
    sparse <- "local.obs" %in% model$getVarNames()
    weight <- logCountWeight(model)
    calcNodes <- model$getDependencies(c("ID","N.ind","z","s"))
    aruIndex <- if(sparse) model$getConstants()$aruIndex else c(0,0)
    # As in SCR-Classify-Pairwise, store call pairs in packed order (a<b).
    # The original proposal runs while we learn, or for the entire fit.
    adaptive.anchors <- extractControlElement(control,"adaptive.anchors",FALSE)
    sm.adapt <- extractControlElement(control,"sm.adapt",500)
    if(!is.finite(sm.adapt) || sm.adapt<0 || sm.adapt!=floor(sm.adapt))
      stop("sm.adapt must be a nonnegative integer.")
    # Learning pair uncertainty requires at least two ID configurations.
    if(sm.adapt<2) adaptive.anchors <- FALSE
    p.uncertain <- extractControlElement(control,"p.uncertain",0.8)
    anchor.sd <- extractControlElement(control,"anchor.sd",grid[3])
    n.pairs <- 1
    if(adaptive.anchors){
      if(ni<2 ||
         !is.finite(p.uncertain) || p.uncertain<0 || p.uncertain>=1 ||
         !is.finite(anchor.sd) || anchor.sd<=0) stop("Invalid adaptive anchor controls.")
      n.pairs <- ni*(ni-1)/2
    }
    # One extra entry keeps two-call examples vector-valued in NIMBLE.
    spatial.cdf <- numeric(n.pairs+1)
    if(adaptive.anchors){
      for(jj in 2:ni){
        earlier <- seq_len(jj-1)
        d2 <- (xy[earlier,1]-xy[jj,1])^2+(xy[earlier,2]-xy[jj,2])^2
        spatial.cdf[(jj-1)*(jj-2)/2+earlier] <- exp(-d2/(2*anchor.sd^2))+1e-12
      }
      spatial.cdf <- cumsum(spatial.cdf)
      spatial.cdf <- spatial.cdf/spatial.cdf[n.pairs]
    }
    # Store counts during adaptation and reuse their space for the frozen CDF.
    pair.weights <- numeric(n.pairs+1)
    adapt.start <- floor(sm.adapt/4)
    adapt.calls <- 0
    learned <- FALSE
    # Rows are original, spatial and uncertain. Columns are splits, merges, attempts.
    by.anchor <- matrix(0,3,3)
    splits <- 0
    merges <- 0
    attempts <- 0
  },
  run = function(){
    ID.curr <- model$ID
    s <- model$s
    z <- model$z
    N <- model$N.ind[1]
    k <- model$calls.detected
    changed <- FALSE
    # Scale the spatial proposals by the current acoustic detection radius.
    radius <- max(grid[3],(model$beta0[1]-mindB)/max(1.0e-8,abs(model$beta1[1])))
    sigma.prop <- prop.multiplier*radius
    sigma.delta <- 0.5*sigma.prop
    pair.mode <- adaptive.anchors & adapt.calls>=sm.adapt
    for(up in 1:cluster.ups){
      attempts <<- attempts+1
      method <- 1
      if(pair.mode){
        method <- 2
        if(learned & runif(1,0,1)<p.uncertain) method <- 3
        u <- runif(1,0,1)
        lo <- 1
        hi <- n.pairs
        while(lo<hi){
          mid <- floor((lo+hi)/2)
          if(method==3) cutoff <- pair.weights[mid]
          else cutoff <- spatial.cdf[mid]
          if(u<cutoff) hi <- mid
          else lo <- mid+1
        }
        b <- 2+floor((sqrt(1+8*(lo-1))-1)/2)
        a <- lo-(b-1)*(b-2)/2
        if(rbinom(1,1,0.5)==1){
          tmp <- a
          a <- b
          b <- tmp
        }
        g <- ID.curr[a]
        h <- ID.curr[b]
        move.type <- 0
        if(g==h) move.type <- 1
        eligible <- move.type==0 | N<M
      }else{
        move.type <- rbinom(1,1,p.split)
        a.raw <- 1+floor(runif(1,0,ni))
        g <- ID.curr[a.raw]
        # The original proposal retains the first call in the union.
        G <- which(ID.curr==g)
        a <- G[1]
        if(move.type==1){
          eligible <- k[g]>=2 & N<M
        }else{
          prop.merge <- mergeWeights(g,a,ID.curr,s[g,1:2],s,sigma.prop)
          total <- sum(prop.merge)
          eligible <- total>0
        }
      }
      by.anchor[method,3] <<- by.anchor[method,3]+1
      if(eligible){
        if(move.type==1){
          if(pair.mode) G <- which(ID.curr==g)
          else b <- G[2+floor(runif(1,0,k[g]-1))]
          inactive <- which(z==0)
          h <- inactive[1+floor(runif(1,0,M-N))]
          G0 <- G
          s0 <- s[g,1:2]
        }else{
          if(!pair.mode){
            h <- rcat(1,prob=prop.merge/total)
            log.q.h <- log(prop.merge[h]/total)
            H <- which(ID.curr==h)
            b <- H[1+floor(runif(1,0,k[h]))]
          }
          G0 <- which(ID.curr==g | ID.curr==h)
          sg <- s[g,1:2]
          sh <- s[h,1:2]
        }
        n0 <- length(G0)

        # Inactive centers are (0,0). Propose a separation around the anchor
        # displacement. Use the same random pivot in either direction. The
        # map (s0,delta) -> (sg,sh) has absolute Jacobian one for each pivot.
        pivot <- 0.5*rbinom(1,2,0.5)
        shift <- xy[b,1:2]-xy[a,1:2]
        if(move.type==1){
          delta <- c(rnorm(1,shift[1],sigma.delta),rnorm(1,shift[2],sigma.delta))
          sg <- s0-pivot*delta
          sh <- s0+(1-pivot)*delta
        }else{
          delta <- sh-sg
          s0 <- sg+pivot*delta
        }
        lp.s0 <- dAC(s0,model$pi.cell,model$cdf.cell,grid,1,TRUE)
        lp.sg <- dAC(sg,model$pi.cell,model$cdf.cell,grid,1,TRUE)
        lp.sh <- dAC(sh,model$pi.cell,model$cdf.cell,grid,1,TRUE)
        if(lp.s0+lp.sg+lp.sh > -Inf){
          log.q.delta <- sum(dnorm(delta,shift,sigma.delta,log=TRUE))

          # Evaluate the same split and merged states in both directions.
          # The last score at each center stores log P(missed).
          ll0 <- callScores(s0,G0)
          ll.g <- callScores(sg,G0)
          ll.h <- callScores(sh,G0)
          # Both directions use the same ordered calls, anchors and centers.
          if(count.split & n0>2) odds <- splitOdds(G0,a,b,ll.g,ll.h)
          extra.h <- 0
          propID <- ID.curr
          log.q.part <- 0.0
          ll.diff <- 0.0
          nh <- 0
          for(ii in 1:n0){
            l <- G0[ii]
            to.h <- l==b
            if(l!=a & l!=b){
              diff.ll <- ll.h[ii]-ll.g[ii]
              if(count.split) diff.ll <- odds[ii,extra.h+1]
              norm <- log1p(exp(-abs(diff.ll)))
              if(move.type==1){
                to.h <- log(runif(1,0,1)) < min(diff.ll,0)-norm
              }else{
                to.h <- ID.curr[l]==h
              }
              if(to.h){
                extra.h <- extra.h+1
                log.q.part <- log.q.part+min(diff.ll,0)-norm
              }else{
                log.q.part <- log.q.part+min(-diff.ll,0)-norm
              }
            }
            if(to.h){
              nh <- nh+1
              propID[l] <- h
              ll.diff <- ll.diff+ll.h[ii]-ll0[ii]
            }else{
              ll.diff <- ll.diff+ll.g[ii]-ll0[ii]
            }
          }
          ng <- n0-nh
          if(move.type==1 & !pair.mode){
            prop.merge <- mergeWeights(g,a,propID,sg,s,sigma.prop)
            # h was inactive in s. Use its proposed center for the reverse move.
            prop.merge[h] <- exp(-sum(delta^2)/(2*sigma.prop^2))+1.0e-12
            log.q.h <- log(prop.merge[h]/sum(prop.merge))
          }
          # Split minus merged log posterior. The Poisson N ratio times the
          # [z|N] ordering ratio is lambda.ind/(M-N.merged). The denominator
          # cancels the uniform inactive-label selection in q.split.
          lp.diff <- log(model$lambda.ind[1])+lp.sg+lp.sh-lp.s0+ll.diff+
                     weight$logFactor(ng,ll.g[n0+1])+weight$logFactor(nh,ll.h[n0+1])-
                     weight$logFactor(n0,ll0[n0+1])
          if(pair.mode){
            # The fixed ordered pair determines split vs merge. Its selection
            # probability is identical for the reverse move and cancels.
            log.MH <- lp.diff-log.q.delta-log.q.part
          }else{
            # Original focal call, partner label and second-anchor probabilities.
            log.q.split <- log(p.split)+log(n0)-log(n0-1)+log.q.delta+log.q.part
            log.q.merge <- log(1-p.split)+log(ng)-log(nh)+log.q.h
            log.MH <- lp.diff+log.q.merge-log.q.split
          }
          if(move.type==0) log.MH <- -log.MH
          if(decide(log.MH)){
            changed <- TRUE
            if(move.type==1){
              splits <<- splits+1
              by.anchor[method,1] <<- by.anchor[method,1]+1
              ID.curr <- propID
              s[g,1:2] <- sg
              s[h,1:2] <- sh
              z[h] <- 1
              N <- N+1
              k[g] <- ng
              k[h] <- nh
            }else{
              merges <<- merges+1
              by.anchor[method,2] <<- by.anchor[method,2]+1
              for(ii in 1:n0) ID.curr[G0[ii]] <- g
              s[g,1:2] <- s0
              s[h,1:2] <- c(0,0)
              z[h] <- 0
              N <- N-1
              k[g] <- n0
              k[h] <- 0
            }
          }
        }
      }
    }
    # Count only pairs sharing an ID at the end of the sweep. The direct
    # draw and center updates that follow leave the monitored IDs unchanged.
    if(adaptive.anchors & adapt.calls<sm.adapt){
      adapt.calls <<- adapt.calls+1
      if(adapt.calls>adapt.start){
        head.id <- numeric(M)
        prev <- numeric(ni)
        for(l in 1:ni){
          i <- ID.curr[l]
          prev[l] <- head.id[i]
          earlier.id <- head.id[i]
          while(earlier.id>0){
            pos <- (l-1)*(l-2)/2+earlier.id
            pair.weights[pos] <<- pair.weights[pos]+1
            earlier.id <- prev[earlier.id]
          }
          head.id[i] <- l
        }
      }
      if(adapt.calls==sm.adapt){
        mass <- 0.0
        for(idx in 1:n.pairs){
          prob <- pair.weights[idx]/(sm.adapt-adapt.start)
          mass <- mass+prob*(1-prob)
          pair.weights[idx] <<- mass
        }
        if(mass>0){
          for(idx in 1:n.pairs) pair.weights[idx] <<- pair.weights[idx]/mass
          learned <<- TRUE
        }
      }
    }
    if(changed){
      model$ID <<- ID.curr
      model$s <<- s
      model$z <<- z
      model$N.ind[1] <<- N
      model$calculate(calcNodes)
      nimCopy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
    }
  },
  methods = list(
    # Exact allocation probabilities conditional on the two centers and
    # anchors. Row ii uses column r+1 if r non-anchor calls already went
    # to h. Sum over the unassigned calls backwards, then replay forwards.
    splitOdds = function(idx=integer(1),a=double(0),b=double(0),
                         lg=double(1),lh=double(1)){
      returnType(double(2))
      n <- length(idx)
      m <- n-2
      odds <- matrix(0,n,m+1)
      if(m>0){
        # Each parent already has its anchor. Build the log count weights
        # for (1+m-r,1+r) relative to r=0 using successive indexed ratios.
        suffix <- numeric(m+1)
        for(r in 1:m){
          suffix[r+1] <- suffix[r]+weight$run(r,lh[n+1])-weight$run(m+1-r,lg[n+1])
        }
        j <- m
        for(back in 1:n){
          ii <- n+1-back
          if(idx[ii]!=a & idx[ii]!=b){
            # Ascending r leaves both entries of the next row intact.
            # Subtract the common g score before taking the log sum.
            d <- lh[ii]-lg[ii]
            for(r in 1:j){
              left <- suffix[r]
              right <- d+suffix[r+1]
              odds[ii,r] <- right-left
              suffix[r] <- max(left,right)+log1p(exp(-abs(right-left)))
            }
            j <- j-1
          }
        }
      }
      return(odds)
    },
    mergeWeights = function(g=double(0),a=double(0),ids=double(1),sg=double(1),
                            centers=double(2),sd.prop=double(0)){
      returnType(double(1))
      w <- numeric(M)
      for(l in 1:ni){
        i <- ids[l]
        if(i!=g & w[i]==0){
          if(l<a) w[i] <- -1
          else w[i] <- exp(-sum((sg-centers[i,1:2])^2)/(2*sd.prop^2))+1.0e-12
        }
      }
      for(i in 1:M) if(w[i]<0) w[i] <- 0
      return(w)
    },
    callScores = function(center=double(1),idx=integer(1)){
      returnType(double(1))
      if(sparse){
        logF <- localMissARU(center,model$X,aruIndex,model$beta0[1],model$beta1[1],model$sigma.d[1],mindB)
      }else{
        dist <- GetD(center,model$X[1:J,1:2],1)
        logF <- logMissARU(dist,model$beta0[1],model$beta1[1],model$sigma.d[1],mindB,1)
      }
      logQ <- sum(logF)
      out <- rep(logQ,length(idx)+1)
      for(ii in 1:length(idx)){
        l <- idx[ii]
        for(r in first[l]:(first[l+1]-1)){
          j <- aru[r]
          if(sparse){
            dx <- center[1]-model$X[j,1]
            dy <- center[2]-model$X[j,2]
            distance <- sqrt(dx*dx+dy*dy)
          }else distance <- dist[j]
          out[ii] <- out[ii]-logF[j]+dnorm(mindB+excess[r],model$beta0[1]+model$beta1[1]*distance,model$sigma.d[1],log=TRUE)
        }
      }
      return(out)
    },
    getMoves = function(){
      returnType(double(1))
      return(c(splits,merges,attempts))
    },
    getAnchorMoves = function(){
      returnType(double(2))
      return(by.anchor)
    },
    getAnchorCDF = function(){
      returnType(double(1))
      if(learned) return(pair.weights[1:n.pairs])
      return(spatial.cdf[1:n.pairs])
    },
    reset = function(){
      adapt.calls <<- 0
      learned <<- FALSE
      for(idx in 1:n.pairs) pair.weights[idx] <<- 0
      for(i in 1:3) for(j in 1:3) by.anchor[i,j] <<- 0
      splits <<- 0
      merges <<- 0
      attempts <<- 0
    }
  )
)
