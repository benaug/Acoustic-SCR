# Fixed recorder lists in original ARU order. The search radius is independent
# of the bin width. Wider detection ranges fall back to a full scan.
aruSpatialIndex <- function(X,fine=TRUE,adaptive=FALSE){
  X <- as.matrix(X)
  if(adaptive) return(aruRowIndex(X))
  J <- nrow(X)
  stopifnot(J>0,ncol(X)==2,all(is.finite(X)))
  origin <- apply(X,2,min)
  span <- apply(X,2,max)-origin
  radius <- max(span)*2/max(1,sqrt(J)-1)
  if(radius==0) radius <- 1
  # Keep the original three-by-three neighborhood in coarse mode. In fine
  # mode extend the grid beyond the array to screen exterior queries too.
  scale <- if(fine) 4 else 1
  width <- radius/scale
  pad <- if(fine) scale else 0
  origin <- origin-pad*width
  pos <- sweep(X,2,origin,"-")/width
  cell <- floor(pos)
  nx <- max(cell[,1])+1+pad
  ny <- max(cell[,2])+1+pad
  reach <- if(fine) scale+1 else 1
  adj <- expand.grid(dx=(-reach):reach,dy=(-reach):reach)
  groups <- lapply(seq_len(nrow(adj)),function(k){
    x <- cell[,1]+adj$dx[k]
    y <- cell[,2]+adj$dy[k]
    ok <- x>=0 & x<nx & y>=0 & y<ny
    if(fine){
      # Minimum squared distance from each ARU to the closed query bin,
      # measured in bin widths. Round outwards at the radius boundary.
      dx <- pmax(0,x-pos[,1],pos[,1]-x-1)
      dy <- pmax(0,y-pos[,2],pos[,2]-y-1)
      ok <- ok & dx*dx+dy*dy <= (scale+1e-9)^2
    }
    cbind(bin=1+x[ok]+nx*y[ok],aru=which(ok))
  })
  pairs <- do.call(rbind,groups)
  ids <- pairs[order(pairs[,1],pairs[,2]),2]
  # Six header entries, one offset per bin, then a final end offset.
  offsets <- 8+nx*ny+c(0,cumsum(tabulate(pairs[,1],nbins=nx*ny)))
  as.numeric(c(origin,width,nx,ny,radius,offsets,ids))
}

# SCR-Dcov AdaptiveTrim. The first entry is the number of y rows, followed
# by the number of ARUs and a zero bin width to distinguish this index.
# Store the ARU permutation then cumulative row ends, starting at zero.
aruRowIndex <- function(X){
  ordered <- order(X[,2],X[,1])
  ends <- c(0,cumsum(rle(X[ordered,2])$lengths))
  as.numeric(c(length(ends)-1,nrow(X),0,ordered,ends))
}

# Return the count followed by candidate ARU IDs. Search y rows, then x
# within each row. Round the disk outwards and leave the final signal
# cutoff to the caller. A nonnegative slope has no finite upper radius.
adaptiveARUs <- nimbleFunction(
  run=function(s=double(1),X=double(2),index=double(1),beta0=double(0),
               beta1=double(0),cutoff=double(0)){
    returnType(double(1))
    J <- index[2]
    ids <- numeric(J+1)
    radius <- Inf
    if(beta1<0) radius <- max(0,(beta0-cutoff+1e-10)/(-beta1))
    limit <- radius*radius
    base <- J+3
    lo <- 1
    hi <- index[1]+1
    while(lo<hi){
      mid <- floor((lo+hi)/2)
      j <- index[4+index[base+mid]]
      if(s[2]-X[j,2]>radius) lo <- mid+1 else hi <- mid
    }
    row <- lo
    n <- 0
    while(row<=index[1]){
      lo <- 4+index[base+row]
      hi <- 3+index[base+row+1]
      dy <- X[index[lo],2]-s[2]
      if(dy>radius){
        row <- index[1]+1
      }else if(s[1]-X[index[hi],1]<=radius & X[index[lo],1]-s[1]<=radius){
        end <- hi
        while(lo<hi){
          mid <- floor((lo+hi)/2)
          if(s[1]-X[index[mid],1]>radius) lo <- mid+1 else hi <- mid
        }
        while(lo<=end){
          j <- index[lo]
          dx <- X[j,1]-s[1]
          if(dx>radius){
            lo <- end+1
          }else if(dx*dx+dy*dy<=limit){
            n <- n+1
            ids[n+1] <- j
          }
          lo <- lo+1
        }
      }
      row <- row+1
    }
    ids[1] <- n
    return(ids)
  }
)

# Fixed bins and tiles store offsets into the precomputed recorder lists.
# A zero first offset requests a full scan for a wide detection range.
aruRange <- nimbleFunction(
  run=function(s=double(1),index=double(1),beta0=double(0),beta1=double(0),cutoff=double(0)){
    returnType(double(1))
    width <- index[3]
    if(width<0){
      if(beta1>=0) return(c(0.0,0.0))
      limit <- (max(0,(beta0-cutoff+1e-10)/(-beta1)))^2
      if(limit>index[6]) return(c(0.0,0.0))
      ix <- floor((s[1]-index[1])/(-width))
      iy <- floor((s[2]-index[2])/(-width))
      if(ix<0 | iy<0 | ix>=index[4] | iy>=index[5]) return(c(0.0,0.0))
      bin <- 7+ix+index[4]*iy
      first <- index[bin]
      lo <- first
      hi <- index[bin+1]-1
      count <- index[7+index[4]*index[5]]-index[7]
      # The caller checks the signal at the continuous center.
      while(lo<=hi){
        mid <- floor((lo+hi)/2)
        if(index[count+mid]<=limit){
          lo <- mid+1
        }else{
          hi <- mid-1
        }
      }
      return(c(first,hi))
    }
    if(beta1>=0 | beta0+beta1*index[6]>=cutoff-1e-10) return(c(0.0,0.0))
    ix <- min(index[4]-1,max(0,floor((s[1]-index[1])/width)))
    iy <- min(index[5]-1,max(0,floor((s[2]-index[2])/width)))
    bin <- 7+ix+index[4]*iy
    return(c(index[bin],index[bin+1]-1))
  }
)

#Continuous activity-center density, constant within a cell.
#grid contains xmin, ymin, cell width, number of columns and number of rows.
dAC <- nimbleFunction(
  run=function(x=double(1),prob=double(1),cdf=double(1),grid=double(1),z=double(0),log=integer(0)){
    returnType(double(0))
    ix <- floor((x[1]-grid[1])/grid[3])
    iy <- floor((x[2]-grid[2])/grid[3])
    lp <- -Inf
    if(z==0){
      if(x[1]==0&x[2]==0){
        lp <- 0
      }
    }else if(ix>=0&iy>=0&ix<grid[4]&iy<grid[5]){
      cell <- 1+ix+grid[4]*iy
      lp <- log(prob[cell])-2*log(grid[3])
    }
    if(log){
      return(lp)
    }else{
      return(exp(lp))
    }
  }
)

#Rebuild when cell probabilities are calculated. Repeated CDF values skip nonhabitat cells.
SCR.cdf <- nimbleFunction(
  run=function(prob=double(1)){
    returnType(double(1))
    n <- length(prob)
    out <- numeric(n)
    total <- 0
    for(i in 1:n){
      total <- total+prob[i]
      out[i] <- total
    }
    return(out/total)
  }
)

rAC <- nimbleFunction(
  run=function(n=integer(0),prob=double(1),cdf=double(1),grid=double(1),z=double(0)){
    returnType(double(1))
    if(z==0){
      return(c(0,0))
    }
    u <- runif(1,0,1)
    lo <- 1
    hi <- length(cdf)
    while(lo<hi){
      mid <- floor((lo+hi)/2)
      if(cdf[mid]<=u){
        lo <- mid+1
      }else{
        hi <- mid
      }
    }
    iy <- floor((lo-1)/grid[4])
    ix <- lo-1-grid[4]*iy
    s <- numeric(2)
    s[1] <- grid[1]+(ix+runif(1,0,1))*grid[3]
    s[2] <- grid[2]+(iy+runif(1,0,1))*grid[3]
    return(s)
  }
)

# Inactive members have a point mass at zero. No auxiliary count is drawn.
dActivePois <- nimbleFunction(
  run = function(x=double(0),lambda.C=double(0),z=double(0),log=integer(0)){
    returnType(double(0))
    lp <- -Inf
    if(z==1){
      lp <- dpois(x,lambda.C,log=TRUE)
    }else if(x==0){
      lp <- 0
    }
    if(log) return(lp)
    return(exp(lp))
  }
)

rActivePois <- nimbleFunction(
  run = function(n=integer(0),lambda.C=double(0),z=double(0)){
    returnType(double(0))
    if(z==0) return(0)
    return(rpois(1,lambda.C))
  }
)

# These full conditionals assume fixed uniform priors starting at zero.
uniformUpper <- function(model,target){
  if(model$getDistribution(target)!="dunif" || model$getBound(target,"lower")!=0)
    stop("The rate samplers require a Uniform(0, upper) prior.")
  model$getBound(target,"upper")
}

# Poisson count with mean exposure * rate, uniform prior on (0, upper).
# Invert the truncated gamma CDF on the log scale for small upper tails.
rPoissonRate <- nimbleFunction(
  run = function(count=double(0),exposure=double(0),upper=double(0)){
    returnType(double(0))
    if(exposure==0) return(runif(1,0,upper))
    shape <- count+1
    logMass <- pgamma(upper,shape=shape,rate=exposure,log.p=TRUE)
    return(qgamma(log(runif(1,0,1))+logMass,shape=shape,rate=exposure,log.p=TRUE))
  }
)

# D0 | N.ind and lambda.C | active Poisson counts have the same form.
poissonRateSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    density <- target=="D0"
    if(!density && target!="lambda.C") stop("Unknown Poisson rate target.")
    upper <- uniformUpper(model,target)
    cellArea <- if(density) control$cellArea else 1
    countNode <- if(density) "N.ind" else "N.call"
    calcNodes <- model$getDependencies(target)
  },
  run = function(){
    exposure <- model$N.ind[1]
    if(density) exposure <- cellArea*model$pi.denom[1]
    model[[target]] <<- rPoissonRate(model[[countNode]],exposure,upper)
    model$calculate(calcNodes)
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods = list(reset=function(){})
)

# Uniform deletion among undetected members only. With k detected members,
# choose(new,k) / choose(old,k) replaces the old random-deletion rejection.
# Both the individual and call updates move by one and use this correction.
logCountCorrection <- nimbleFunction(
  run = function(old=double(0), proposed=double(0), k=double(0)){
    returnType(double(0))
    if(proposed>old) return(log(proposed/(proposed-k)))
    return(log((old-k)/old))
  }
)
