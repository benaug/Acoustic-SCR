source("trap-index.R")

# The initial range sizes the index. The likelihood recomputes the range.
signal.radius <- function(beta0,beta1,sigma.d,mindB){
  ifelse(beta1<0,pmax(0,(beta0-mindB+8.3*sigma.d)/abs(beta1)),Inf)
}

trim.settings <- function(trim="adaptive",tile.width=NULL,radius.cap=NULL,
                          radius.ref=NULL,inits=NULL,mindB=NULL){
  if(!is.character(trim) || length(trim)!=1 || !trim %in% c("adaptive","all")){
    stop("Choose trim='adaptive' or 'all'.")
  }
  if(is.null(radius.ref) && trim=="adaptive" && !is.null(inits)){
    vars <- c("beta0","beta1","sigma.d")
    if(!is.list(inits) || !all(vars %in% names(inits))){
      stop("Supply beta0, beta1 and sigma.d in inits to calculate the initial radius.")
    }
    for(value in c(inits[vars],list(mindB))){
      if(!is.numeric(value) || length(value)!=1 || !is.finite(value)){
        stop("Use finite starting signal parameters and mindB.")
      }
    }
    if(inits$beta1>=0 || inits$sigma.d<=0) stop("Use negative beta1 and positive sigma.d.")
    radius.ref <- signal.radius(inits$beta0,inits$beta1,inits$sigma.d,mindB)
    if(radius.ref==0){
      warning("Initial search radius is zero. Using the previous defaults for unset tile settings.")
      radius.ref <- NULL
    }
  }
  if(!is.null(radius.ref)){
    if(!is.numeric(radius.ref) || length(radius.ref)!=1 || !is.finite(radius.ref) || radius.ref<=0){
      stop("Use a positive finite radius.ref.")
    }
    # Match regular SCR with a five-sigma search and sigma.cap = 3*sigma.ref.
    if(is.null(tile.width)) tile.width <- radius.ref/5
    if(is.null(radius.cap)) radius.cap <- 3*radius.ref
  }else{
    # Preserve direct calls that supply no signal starts.
    radius.ref <- NA_real_
    if(is.null(tile.width)) tile.width <- 0.5
    if(is.null(radius.cap)) radius.cap <- 3
  }
  for(value in list(tile.width,radius.cap)){
    if(!is.numeric(value) || length(value)!=1 || !is.finite(value) || value<=0){
      stop("Use positive finite values for tile.width and radius.cap.")
    }
  }
  data.frame(trim=trim,trim.mode=as.integer(trim=="adaptive"),
             radius.ref=radius.ref,tile.width=tile.width,radius.cap=radius.cap)
}

# Report the required signal radius on monitored draws, not proposals.
check.radius.cap <- function(mvSamples,trimming,burnin=0){
  if(trimming$trim.mode==0) return(invisible(NULL))
  vars <- c("beta0","beta1","sigma.d")
  if(!all(vars %in% colnames(mvSamples)) || !nrow(mvSamples)){
    stop("Monitor beta0, beta1 and sigma.d to check the radius cap.")
  }
  if(length(burnin)!=1 || !is.finite(burnin) || burnin<0 ||
     burnin!=floor(burnin) || burnin>=nrow(mvSamples)) stop("Keep at least one post-burn-in draw.")
  mvSamples <- mvSamples[seq.int(burnin+1,nrow(mvSamples)),,drop=FALSE]
  radius <- signal.radius(mvSamples[,"beta0"],mvSamples[,"beta1"],mvSamples[,"sigma.d"],
                          trimming$mindB)
  data.frame(radius.ref=trimming$radius.ref,radius.median=median(radius),
             radius.cap=trimming$radius.cap,share.above=mean(radius>trimming$radius.cap),
             indexed=trimming$indexed)
}

# All models use the same tile geometry. Mobile calls and changing assignments
# use a single vector for the existing likelihood and sampler interfaces.
recorder.search <- function(d,trim="adaptive",tile.width=NULL,radius.cap=NULL,
                            radius.ref=NULL,inits=NULL,packed=TRUE){
  settings <- trim.settings(trim,tile.width,radius.cap,radius.ref,inits,d$mindB)
  settings$mindB <- d$mindB
  settings$indexed <- FALSE
  constants <- list(sparse.obs=settings$trim.mode==1)
  if(constants$sparse.obs){
    # Some callers supply only the density grid, without explicit limits.
    xlim <- d$xlim
    ylim <- d$ylim
    if(is.null(xlim)) xlim <- d$grid[1]+c(0,d$grid[3]*d$grid[4])
    if(is.null(ylim)) ylim <- d$grid[2]+c(0,d$grid[3]*d$grid[5])
    X <- as.matrix(d$X)
    index <- make.tile.index(X,xlim,ylim,rep(1,nrow(X)),settings$tile.width,
                             settings$tile.width,settings$radius.cap)
    settings$indexed <- index$tile.info[6]>=0
    if(!settings$indexed) warning("Tile grid too large. Scanning all recorders.")
    if(packed){
      constants$aruIndex <- pack.tile.index(index)
      constants$indexSize <- length(constants$aruIndex)
    }else{
      constants <- c(constants,index[c("trap.order","tile.info","n.links","n.bounds")])
    }
  }
  list(trimming=settings,constants=constants)
}

# A trap centroid can fall in a hole in the habitat mask.
# Move only invalid active starts to the nearest habitat cell center.
init.Dcov <- function(s,z,dSS,InSS,grid){
  for(i in which(z==1)){
    ix <- floor((s[i,1]-grid[1])/grid[3])
    iy <- floor((s[i,2]-grid[2])/grid[3])
    if(ix<0 || ix>=grid[4] || iy<0 || iy>=grid[5] || InSS[1+ix+grid[4]*iy]==0){
      dists <- (dSS[,1]-s[i,1])^2+(dSS[,2]-s[i,2])^2
      dists[InSS==0] <- Inf
      s[i,] <- dSS[which.min(dists),]
    }
  }
  s[z==0,] <- 0
  s
}

#The threshold crossing centers the signal model. Only the search uses the 8.3 SD margin.
acoustic.starts <- function(d,inits,N.ind,lambda.C){
  vars <- c("beta0","beta1","sigma.d")
  if(!is.list(inits) || !all(vars %in% names(inits))) stop("Supply beta0, beta1 and sigma.d in inits.")
  if(any(!names(inits) %in% c(vars,"D0","D.beta1","lambda.C","theta.C","sigma.u"))){
    stop("Unknown parameter in inits.")
  }
  for(value in inits){
    if(!is.numeric(value) || length(value)!=1 || !is.finite(value)) stop("Supply finite scalar starts.")
  }
  if(inits$beta1>=0 || inits$sigma.d<=0) stop("Use negative beta1 and positive sigma.d.")
  pivot <- (2/3)*max(0,(inits$beta0-d$mindB)/abs(inits$beta1))
  alpha <- inits$beta0-d$mindB+pivot*inits$beta1
  area <- d$area
  if(is.null(area)){
    area <- sum(d$InSS)*d$grid[3]^2
  }
  defaults <- list(N.ind=N.ind,D0=N.ind/area,D.beta1=0,lambda.C=lambda.C,alpha=alpha)
  inits$beta0 <- NULL
  list(pivot=pivot,Niminits=modifyList(defaults,inits))
}

acoustic.constants <- function(d){
  list(J=nrow(d$X),mindB=d$mindB,X=as.matrix(d$X),n.cells=d$n.cells,
       InSS=d$InSS,D.cov=d$D.cov,cellArea=d$cellArea,grid=d$grid)
}
