e2dist<-function (x, y){
  i <- sort(rep(1:nrow(y), nrow(x)))
  dvec <- sqrt((x[, 1] - y[i, 1])^2 + (x[, 2] - y[i, 2])^2)
  matrix(dvec, nrow = nrow(x), ncol = nrow(y), byrow = F)
}

#Order the habitat grid with x varying fastest.
make.acoustic.grid <- function(xlim,ylim,res){
  if(length(res)!=1 || !is.finite(res) || res<=0 || diff(xlim)<=0 || diff(ylim)<=0){
    stop("Supply increasing grid limits and positive res.")
  }
  if(abs(diff(xlim)/res-round(diff(xlim)/res))>1e-7) stop("The x range must be divisible by res.")
  if(abs(diff(ylim)/res-round(diff(ylim)/res))>1e-7) stop("The y range must be divisible by res.")
  x.vals <- seq(xlim[1]+res/2,xlim[2]-res/2,res)
  y.vals <- seq(ylim[1]+res/2,ylim[2]-res/2,res)
  dSS <- as.matrix(expand.grid(x.vals,y.vals))
  n.cells <- nrow(dSS)
  n.cells.x <- length(x.vals)
  n.cells.y <- length(y.vals)
  cells <- matrix(seq_len(n.cells),nrow=n.cells.x,ncol=n.cells.y)
  list(dSS=dSS,res=res,cells=cells,x.vals=x.vals,y.vals=y.vals,n.cells=n.cells,
       n.cells.x=n.cells.x,n.cells.y=n.cells.y,grid=c(xlim[1],ylim[1],res,n.cells.x,n.cells.y),
       cellArea=res^2)
}

# Simulate the population, calls and received levels together. Supply theta.C
# for zero-truncated negative binomial calls. The default is Poisson.
sim.Acoustic.ss <-
  function(N=NA,beta0=NA,beta1=NA,sigma.d=NA,sigma.u=NA,mindB=NA,X=NA,buff=NA,lambda.C=NA,s=NULL,
           D.beta0=NULL,D.beta1=NULL,res=NULL,InSS=NULL,D.cov=NULL,theta.C=NULL,known.ID=TRUE){
    xlim <- c(min(X[,1])-buff,max(X[,1])+buff)
    ylim <- c(min(X[,2])-buff,max(X[,2])+buff)
    constants <- list(X=X,J=nrow(X),xlim=xlim,ylim=ylim,buff=buff,mindB=mindB)
    lambda <- lambda.cell <- pi.cell <- s.cell <- NULL
    density <- list(D.beta0,D.beta1,res,InSS,D.cov)
    if(any(lengths(density)>0)){
      if(any(lengths(density)==0)) stop("Supply D.beta0, D.beta1, res, InSS and D.cov together.")
      if(!is.na(N) || !is.null(s)) stop("Omit N and s when simulating from the density model.")
      if(length(D.beta0)!=1 || length(D.beta1)!=1 || !is.finite(D.beta0) || !is.finite(D.beta1))
        stop("Supply finite scalar density coefficients.")

      habitat <- make.acoustic.grid(xlim,ylim,res)
      dSS <- habitat$dSS
      n.cells <- habitat$n.cells
      cellArea <- habitat$cellArea
      if(length(InSS)!=n.cells || length(D.cov)!=n.cells || !all(InSS %in% 0:1) ||
         !any(InSS==1) || any(!is.finite(D.cov))) stop("Check InSS and D.cov against dSS.")
      constants <- c(constants,habitat,list(InSS=InSS,D.cov=D.cov,area=sum(InSS)*cellArea))
      D.intercept <- exp(D.beta0)*cellArea
      lambda.cell <- InSS*exp(D.beta1*D.cov)
      pi.denom <- sum(lambda.cell)
      pi.cell <- lambda.cell/pi.denom
      lambda <- D.intercept*pi.denom
      N <- rpois(1,lambda)

      # Activity centers
      s.cell <- sample(1:n.cells,N,replace=TRUE,prob=pi.cell)
      s <- matrix(NA,N,2)
      for(i in seq_len(N)){
        s.xlim <- dSS[s.cell[i],1] + c(-res,res)/2
        s.ylim <- dSS[s.cell[i],2] + c(-res,res)/2
        s[i,1] <- runif(1,s.xlim[1],s.xlim[2])
        s[i,2] <- runif(1,s.ylim[1],s.ylim[2])
      }
    }else if(is.null(s)){
      # Original fixed-N uniform simulation.
      s <- cbind(runif(N,xlim[1],xlim[2]),runif(N,ylim[1],ylim[2]))
    }else{
      if(!is.matrix(s) || ncol(s)!=2 || (!is.na(N) && N!=nrow(s)))
        stop("Supply one pair of center coordinates per individual.")
      N <- nrow(s)
    }

    # Simulate number of calls.
    if(is.null(theta.C)){
      n.calls <- rpois(N,lambda.C)
    }else{
      n.calls <- rnbinom(N,mu=lambda.C,size=theta.C)
      for(i in seq_len(N)){#ensure no counts of 0
        if(n.calls[i]==0){
          idx <- 1
          while(n.calls[i]==0){
            n.calls[i] <- rnbinom(1,mu=lambda.C,size=theta.C)
            idx <- idx+1
            if(idx==1000)stop("stuck in infinite loop trying to simulate ztNB counts that are not 0. Are these reasonable parameters?")
          }
        }
      }
    }
    #simulate call locations
    u <- matrix(NA,nrow=sum(n.calls),ncol=2)
    clusterID <- matrix(NA,nrow=sum(n.calls),ncol=2)
    idx <- 1
    for(i in seq_len(N)){
      if(n.calls[i]>0){
        for(j in 1:n.calls[i]){
          u[idx,] <- cbind(rnorm(1,s[i,1],sigma.u),rnorm(1,s[i,2],sigma.u))
          clusterID[idx,1] <- i
          clusterID[idx,2] <- j
          idx <- idx+1
        }
      }
    }
    #distances from all u to all ARUs
    D <- e2dist(u,X)
    #received decibel level
    dB <- beta0 + beta1*D + rnorm(prod(dim(D)), 0, sigma.d)
    dB.obs <- dB
    dB.obs[dB.obs<mindB] <- NA
    # How many detections for each call?
    n.loc.obs<- apply(!is.na(dB.obs),1,sum)
    # Matrix of observations
    dB.obs <- dB.obs[n.loc.obs>0,,drop=FALSE]
    u.obs <- u[n.loc.obs>0,,drop=FALSE]
    clusterID.obs <- clusterID[n.loc.obs>0,,drop=FALSE]
    n.obs <- sum(n.loc.obs>0)#how many detected calls/children
    
    #renumber clusterID.obs starting at 1
    clusterID.obs <- clusterID.obs[,1]
    these.guys <- unique(clusterID.obs)
    clusterID.obs2 <- rep(NA,n.obs)
    for(l in seq_len(n.obs)){
      clusterID.obs2[l] <- which(these.guys==clusterID.obs[l])
    }
    s.obs <- s[these.guys,,drop=FALSE]
    n.calls.obs <- n.calls[these.guys]
    n.ind.obs <- length(these.guys) #how many detected parents/individuals
    
    # The locations and total call counts for detected animals are latent.
    # n.loc.obs covers all simulated calls, including missed calls.
    truth <- list(D.beta0=D.beta0,D.beta1=D.beta1,lambda=lambda,lambda.cell=lambda.cell,
                  pi.cell=pi.cell,N=N,s=s,s.cell=s.cell,u=u,clusterID=clusterID[,1],
                  lambda.C=lambda.C,theta.C=theta.C,n.calls=n.calls,n.call=sum(n.calls),
                  beta0=beta0,beta1=beta1,sigma.d=sigma.d,sigma.u=sigma.u,dB=dB,
                  s.obs=s.obs,u.obs=u.obs,n.calls.obs=n.calls.obs,n.loc.obs=n.loc.obs)
    # One row per detected call, with individual IDs renumbered from 1.
    capture <- list(dB.obs=dB.obs,clusterID.obs=clusterID.obs2,n.obs=n.obs,n.ind.obs=n.ind.obs)
    if(!known.ID){
      # Simulated rows are in parent order. Shuffle every detected-call field together.
      idx <- sample.int(n.obs)
      truth$clusterID.obs <- clusterID.obs2[idx]
      truth$n.ind.obs <- n.ind.obs
      truth$u.obs <- u.obs[idx,,drop=FALSE]
      capture <- list(dB.obs=dB.obs[idx,,drop=FALSE],n.obs=n.obs)
    }
    return(list(constants=constants,truth=truth,capture=capture))
  }
