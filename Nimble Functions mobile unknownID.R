source("Nimble Functions mobile knownID.R")

# Summaries depend only on the observed prefix of the active calls.
mobileDetected <- nimbleFunction(
  run=function(callID=double(1),n.calls=double(0),M.s=double(0)){
    returnType(double(1))
    count <- numeric(M.s)
    for(l in 1:n.calls) count[callID[l]] <- count[callID[l]]+1
    return(count)
  }
)

# Given u, the acoustic data no longer depend on the parent. For indexed
# Poisson calls the allocation multiplicity cancels the count factorial.
# All active parents have the same rate, including those with no detections.
IDSampler <- nimbleFunction(
  contains=sampler_BASE,
  setup=function(model,mvSaved,target,control){
    M.s <- control$M.s
    n.calls <- control$n.calls
    summaryNodes <- model$expandNodeNames(c("calls.detected","n.ind.obs"))
    countNodes <- model$expandNodeNames("calls")
    moveNodes <- model$expandNodeNames(paste0("u[1:",n.calls,", 1:2]"))
  },
  run=function(){
    ids <- model$callID
    counts <- model$calls
    active <- which(model$z.s==1)
    prec <- 0.5/(model$sigma.u[1]*model$sigma.u[1])
    lp <- rep(-Inf,M.s)
    for(l in 1:n.calls){
      for(j in 1:length(active)){
        i <- active[j]
        dx <- model$u[l,1]-model$s[i,1]
        dy <- model$u[l,2]-model$s[i,2]
        lp[i] <- -prec*(dx*dx+dy*dy)
      }
      w <- exp(lp-max(lp))
      pick <- rcat(1,prob=w/sum(w))
      old <- ids[l]
      if(pick!=old){
        counts[old] <- counts[old]-1
        counts[pick] <- counts[pick]+1
        ids[l] <- pick
      }
    }
    model$callID <<- ids
    model$calls <<- counts
    model$calculate(summaryNodes)
    model$calculate(countNodes)
    model$calculate(moveNodes)
    nimCopy(from=model,to=mvSaved,row=1,nodes=summaryNodes)
    nimCopy(from=model,to=mvSaved,row=1,nodes=countNodes,logProb=TRUE)
    nimCopy(from=model,to=mvSaved,row=1,nodes=moveNodes,logProbOnly=TRUE)
  },
  methods=list(reset=function(){})
)

# The integral of a normalized bivariate Gaussian against the continuous
# activity-center density. Each cell has constant density pi.cell / area.
logCenterOverlap <- nimbleFunction(
  run=function(center=double(1),sd=double(0),prob=double(1),grid=double(1),
                 fast.grid=logical(0,default=FALSE)){
    returnType(double(0))
    nx <- grid[4]
    ny <- grid[5]
    res <- grid[3]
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
    mass <- 0.0
    for(j in ylo:yhi){
      if(py[j]>0){
        rowMass <- 0.0
        for(i in xlo:xhi) rowMass <- rowMass+prob[i+(j-1)*nx]*px[i]
        mass <- mass+rowMass*py[j]
      }
    }
    if(mass>1e-100) return(log(mass)-2*log(res))
    # A group's mean can lie outside the habitat, even for valid calls.
    lx <- logCenterMass(center[1],sd,grid[1],res,nx)
    ly <- logCenterMass(center[2],sd,grid[2],res,ny)
    lw <- log(prob)
    for(j in 1:ny){
      for(i in 1:nx){
        k <- i+(j-1)*nx
        lw[k] <- lw[k]+lx[i]+ly[j]
      }
    }
    top <- max(lw)
    return(top+log(sum(exp(lw-top)))-2*log(res))
  }
)

# Log ratio of the integrated call factors for N+1 versus N parents.
# With K active calls, integrate rate^K * exp(-N*rate) from zero to upper.
mobileLogCallRatio <- nimbleFunction(
  run=function(N=double(0),K=double(0),upper=double(0)){
    returnType(double(0))
    shape <- K+1
    return(-shape*log1p(1/N)+pgamma(upper,shape=shape,rate=N+1,log.p=TRUE)-
           pgamma(upper,shape=shape,rate=N,log.p=TRUE))
  }
)

# The uniform choice of an unused label cancels the N-prior ordering factor.
# The last call-rate term is -lambda.C or the integrated log ratio.
mobileSplitRatio <- nimbleFunction(
  run=function(ng=double(0),nh=double(0),gbar=double(1),hbar=double(1),
               sd=double(0),lambda.ind=double(0),log.calls=double(0),
               log.g=double(0),log.h=double(0),log.gh=double(0)){
    returnType(double(0))
    n <- ng+nh
    gain <- ng*nh/n*sum((gbar-hbar)^2)/(2*sd*sd)
    return(log(lambda.ind)+log.calls+log(2*pi*sd*sd*n/(ng*nh))+gain+
           log.g+log.h-log.gh)
  }
)

# Condition on the active call locations. Choose nearby detected anchors
# using only u and sigma.u, which stay fixed in either direction. Propose a
# partition sequentially and redraw the affected centers after the sweep.
IDSamplerMergeSplit <- nimbleFunction(
  contains=sampler_BASE,
  setup=function(model,mvSaved,target,control){
    M.s <- control$M.s
    M.u <- control$M.u
    n.calls <- control$n.calls
    grid <- control$grid
    cluster.ups <- control$cluster.ups
    fast.grid <- extractControlElement(control,"fast.grid",FALSE)
    collapse.rate <- extractControlElement(control,"collapse.rate",FALSE)
    upper <- 0
    if(collapse.rate) upper <- uniformUpper(model,"lambda.C")
    if(n.calls<2 || cluster.ups<1 || cluster.ups!=floor(cluster.ups))
      stop("Supply two or more detections and a positive integer cluster.ups.")
    summaryNodes <- model$expandNodeNames(c("calls.detected","n.ind.obs"))
    saveNodes <- model$expandNodeNames(c("N.ind","calls","s"))
    rateNodes <- model$expandNodeNames("calls")
    if(collapse.rate){
      saveNodes <- c("lambda.C",saveNodes)
      rateNodes <- c("lambda.C",rateNodes)
    }
    moveNodes <- model$expandNodeNames("u")
    attempts <- 0
    splits <- 0
    merges <- 0
  },
  run=function(){
    ids <- model$callID
    z <- model$z.s
    N <- model$N.ind[1]
    sd <- model$sigma.u[1]
    touched <- numeric(M.s)
    w <- numeric(n.calls)
    # All caches are local to this sweep. Locations, density weights,
    # movement SD and the total number of calls stay fixed throughout.
    prob <- model$pi.cell
    counts <- model$calls
    overlap <- numeric(M.s)
    valid <- numeric(M.s)
    rateRatio <- numeric(M.s)
    rateValid <- numeric(M.s)
    # Link active rows by parent in ascending slot order. M.u+1 ends a list.
    first <- rep(M.u+1,M.s)
    link <- numeric(M.u)
    for(k in 1:M.u){
      l <- M.u+1-k
      if(model$z.u[l]==1){
        i <- ids[l]
        link[l] <- first[i]
        first[i] <- l
      }
    }
    rows <- numeric(M.u)
    other <- numeric(M.u)
    prop <- numeric(M.u)
    changed <- FALSE
    for(up in 1:cluster.ups){
      attempts <<- attempts+1
      a <- 1+floor(runif(1,0,n.calls))
      for(l in 1:n.calls){
        dx <- model$u[l,1]-model$u[a,1]
        dy <- model$u[l,2]-model$u[a,2]
        w[l] <- exp(-(dx*dx+dy*dy)/(4*sd*sd))+1e-12
      }
      w[a] <- 0
      b <- rcat(1,prob=w/sum(w))
      g <- ids[a]
      h <- ids[b]
      split <- g==h
      if(!split | N<M.s){
        if(split){
          free <- which(z==0)
          h <- free[1+floor(runif(1,0,M.s-N))]
        }
        prop[a] <- g
        prop[b] <- h
        # Merge the two sorted lists before shuffling so the same random
        # order is used as in a full scan, including all missed calls.
        row.g <- first[g]
        row.h <- first[h]
        size <- 0
        left <- 0
        while(row.g<=M.u | row.h<=M.u){
          if(row.g<row.h){
            l <- row.g
            row.g <- link[l]
          }else{
            l <- row.h
            row.h <- link[l]
          }
          size <- size+1
          rows[size] <- l
          if(l!=a & l!=b){
            left <- left+1
            other[left] <- l
          }
        }
        gbar <- model$u[a,1:2]
        hbar <- model$u[b,1:2]
        ng <- 1
        nh <- 1
        log.q.part <- 0.0
        while(left>0){
          pos <- 1+floor(runif(1,0,left))
          l <- other[pos]
          other[pos] <- other[left]
          left <- left-1
          point <- model$u[l,1:2]
          # Flat-prior predictive scores guide the proposal only. The
          # target uses the actual habitat mask and density covariate.
          vg <- sd*sd*(1+1/ng)
          vh <- sd*sd*(1+1/nh)
          diff <- log(vg/vh)+sum((point-gbar)^2)/(2*vg)-sum((point-hbar)^2)/(2*vh)
          norm <- log1p(exp(-abs(diff)))
          # On merge replay the reverse split in the same random order.
          to.h <- ids[l]==h
          if(split) to.h <- log(runif(1,0,1)) < min(diff,0)-norm
          if(to.h){
            prop[l] <- h
            log.q.part <- log.q.part+min(diff,0)-norm
            nh <- nh+1
            hbar <- hbar+(point-hbar)/nh
          }else{
            prop[l] <- g
            log.q.part <- log.q.part+min(-diff,0)-norm
            ng <- ng+1
            gbar <- gbar+(point-gbar)/ng
          }
        }
        # Evaluate both directions from the smaller population. Total
        # calls stay fixed, including missed calls and all other parents.
        log.calls <- -model$lambda.C[1]
        if(collapse.rate){
          lower.N <- N
          if(!split) lower.N <- N-1
          if(rateValid[lower.N]==0){
            rateRatio[lower.N] <- mobileLogCallRatio(lower.N,model$N.call[1],upper)
            rateValid[lower.N] <- 1
          }
          log.calls <- rateRatio[lower.N]
        }
        # For a split the union is current. For a merge both parts are
        # current. Only proposed groups need fresh integrals on a cache hit.
        center <- (ng*gbar+nh*hbar)/(ng+nh)
        if(split){
          if(valid[g]==0){
            overlap[g] <- logCenterOverlap(center,sd/sqrt(ng+nh),prob,grid,fast.grid)
            valid[g] <- 1
          }
          log.gh <- overlap[g]
          log.g <- logCenterOverlap(gbar,sd/sqrt(ng),prob,grid,fast.grid)
          log.h <- logCenterOverlap(hbar,sd/sqrt(nh),prob,grid,fast.grid)
        }else{
          if(valid[g]==0){
            overlap[g] <- logCenterOverlap(gbar,sd/sqrt(ng),prob,grid,fast.grid)
            valid[g] <- 1
          }
          if(valid[h]==0){
            overlap[h] <- logCenterOverlap(hbar,sd/sqrt(nh),prob,grid,fast.grid)
            valid[h] <- 1
          }
          log.g <- overlap[g]
          log.h <- overlap[h]
          log.gh <- logCenterOverlap(center,sd/sqrt(ng+nh),prob,grid,fast.grid)
        }
        log.MH <- mobileSplitRatio(ng,nh,gbar,hbar,sd,model$lambda.ind[1],
                                   log.calls,log.g,log.h,log.gh)-log.q.part
        if(!split) log.MH <- -log.MH
        if(decide(log.MH)){
          touched[g] <- 1
          touched[h] <- 1
          changed <- TRUE
          # Rebuild only the two affected lists. Every entry in rows has
          # an assignment from this attempt. A rejected move changes none.
          first[g] <- M.u+1
          first[h] <- M.u+1
          for(k in 1:size){
            l <- rows[size+1-k]
            i <- g
            if(split) i <- prop[l]
            ids[l] <- i
            link[l] <- first[i]
            first[i] <- l
          }
          if(split){
            counts[g] <- ng
            counts[h] <- nh
            overlap[g] <- log.g
            overlap[h] <- log.h
            valid[h] <- 1
            N <- N+1
            z[h] <- 1
            splits <<- splits+1
          }else{
            counts[g] <- ng+nh
            counts[h] <- 0
            overlap[g] <- log.gh
            valid[h] <- 0
            N <- N-1
            z[h] <- 0
            merges <<- merges+1
          }
        }
      }
    }
    # Restore the rate even when all proposals were rejected.
    if(collapse.rate) model$lambda.C[1] <<- rPoissonRate(model$N.call[1],N,upper)
    if(changed){
      for(i in 1:M.s){
        if(touched[i]==1){
          if(z[i]==1){
            # Sum in slot order only for groups needing a new center.
            total <- numeric(2)
            l <- first[i]
            while(l<=M.u){
              total <- total+model$u[l,1:2]
              l <- link[l]
            }
            model$s[i,1:2] <<- rCenterDcovRows(total/counts[i],sd/sqrt(counts[i]),prob,grid,fast.grid)
          }else{
            model$s[i,1:2] <<- c(0,0)
          }
        }
      }
      model$N.ind[1] <<- N
      model$z.s <<- z
      model$callID <<- ids
      model$calls <<- counts
      model$calculate(summaryNodes)
      model$calculate(saveNodes)
      model$calculate(moveNodes)
      nimCopy(from=model,to=mvSaved,row=1,nodes=summaryNodes)
      nimCopy(from=model,to=mvSaved,row=1,nodes=saveNodes,logProb=TRUE)
      nimCopy(from=model,to=mvSaved,row=1,nodes=moveNodes,logProbOnly=TRUE)
    }else if(collapse.rate){
      model$calculate(rateNodes)
      nimCopy(from=model,to=mvSaved,row=1,nodes=rateNodes,logProb=TRUE)
    }
  },
  methods=list(
    getMoves=function(){
      returnType(double(1))
      return(c(splits,merges,attempts))
    },
    reset=function(){attempts <<- 0; splits <<- 0; merges <<- 0}
  )
)
