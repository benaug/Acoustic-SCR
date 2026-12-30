source("trap-index.R")
trapTile <- makeTrapTile()
lastTrap <- makeLastTrap()

# A zero first offset requests a full scan. An empty list has first > last.
acousticRange <- nimbleFunction(
  run=function(s=double(1),beta0=double(0),beta1=double(0),cutoff=double(0),tile.info=double(1)){
    returnType(double(1))
    if(beta1>=0) return(c(0.0,0.0))
    limit <- (max(0,(beta0-cutoff+1e-10)/(-beta1)))^2
    tile <- trapTile(s,limit,tile.info)
    if(tile==0) return(c(0.0,0.0))
    return(c(tile.info[7+tile]+1,lastTrap(tile,limit,tile.info)))
  }
)

# Every positive recorder contributes its signal density, at any distance.
# The local pass supplies both the all-miss probability q and the missed
# signals among k detected calls, including misses at positive recorders.
localAcoustic <- nimbleFunction(
  run=function(s=double(1),X=double(2),trap.order=double(1),tile.info=double(1),
               detected=double(1),x=double(1),k=double(0),sum.excess=double(1),
               ss.excess=double(1),beta0=double(0),beta1=double(0),sigma.d=double(0),
               mindB=double(0),z=double(0)){
    returnType(double(1))
    if(z==0){
      if(k>0) return(c(0.0,-Inf))
      return(c(0.0,0.0))
    }
    lp <- 0.0
    if(detected[1]>0){
      norm <- log(sigma.d)+0.5*log(2*pi)
      for(p in 2:(1+detected[1])){
        j <- detected[p]
        dx <- s[1]-X[j,1]
        dy <- s[2]-X[j,2]
        mu <- beta0+beta1*sqrt(dx*dx+dy*dy)
        avg <- sum.excess[j]/x[j]
        ss <- max(0,ss.excess[j]-avg*sum.excess[j])
        rss <- ss+x[j]*(avg-(mu-mindB))^2
        lp <- lp-x[j]*norm-rss/(2*sigma.d^2)
      }
    }
    cutoff <- mindB-8.3*sigma.d
    span <- acousticRange(s,beta0,beta1,cutoff,tile.info)
    first <- 1
    last <- nimDim(X)[1]
    if(span[1]>0){
      first <- span[1]
      last <- span[2]
    }
    logQ <- 0.0
    if(first<=last){
      for(p in first:last){
        j <- p
        if(span[1]>0) j <- trap.order[p]
        dx <- s[1]-X[j,1]
        dy <- s[2]-X[j,2]
        mu <- beta0+beta1*sqrt(dx*dx+dy*dy)
        if(mu>=cutoff){
          lf <- pnorm(mindB,mu,sigma.d,log=TRUE)
          logQ <- logQ+lf
          if(k>x[j]) lp <- lp+(k-x[j])*lf
        }
      }
    }
    return(c(logQ,lp))
  }
)
