source("init.data.stationary.knownID.R") # aggregateStationary and init.Dcov

# Use only the observed call histories and the state space. A new individual
# starts with uniform weights on habitat cells (D.beta1 starts at zero).
init.data.stationary.unknownID <- function(data,M,beta0=NULL,beta1=NULL,sigma.d=NULL,trim="adaptive",
                                           tile.width=NULL,radius.cap=NULL,radius.ref=NULL,inits=NULL){
  #Keep the individual signal arguments for older calls.
  if(is.null(inits)){
    inits <- list(beta0=beta0,beta1=beta1,sigma.d=sigma.d)
  }else{
    beta0 <- inits$beta0
    beta1 <- inits$beta1
    sigma.d <- inits$sigma.d
  }
  if(is.null(beta0) || is.null(beta1) || is.null(sigma.d)) stop("Supply beta0, beta1 and sigma.d.")
  y <- data$capture$dB.obs
  X <- as.matrix(data$constants$X)
  mindB <- data$constants$mindB
  if(!is.matrix(y) || !nrow(y) || ncol(y)!=nrow(X))
    stop("Supply one row per detected call and one column per ARU.")
  n.calls <- nrow(y)
  hit <- !is.na(y)
  n.hit <- rowSums(hit)
  if(any(n.hit==0) || any(!is.finite(y[hit])) || any(y[hit]<mindB))
    stop("Each call needs at least one valid detection at or above mindB.")
  if(!is.finite(M) || M<2 || M!=floor(M)) stop("Supply an integer M of at least two.")
  if(!is.finite(beta0) || !is.finite(beta1) || beta1>=0 || !is.finite(sigma.d) || sigma.d<=0)
    stop("Check starting values for beta0, beta1 and sigma.d.")

  # Pack detections by call, in recorder order within a call.
  hits <- which(t(hit),arr.ind=TRUE)
  aru <- hits[,1]
  excess <- y[cbind(hits[,2],aru)]-mindB
  first <- c(1,1+cumsum(n.hit))
  cells <- data$constants$dSS[data$constants$InSS==1,,drop=FALSE]
  if(!nrow(cells)) stop("No habitat cells.")
  mu <- vapply(seq_len(nrow(X)),function(j){
    beta0+beta1*sqrt((cells[,1]-X[j,1])^2+(cells[,2]-X[j,2])^2)
  },numeric(nrow(cells)))
  dim(mu) <- c(nrow(cells),nrow(X))
  logF <- pnorm(mindB,mu,sigma.d,log.p=TRUE)
  log.q <- rowSums(logF)

  # The last column is the new-individual option. Update the chosen
  # group's spatial weights after every assignment. Work on the log
  # scale so a long sequence of weak calls cannot erase a habitat cell.
  logw <- matrix(-log(nrow(cells)),nrow(cells),1)
  ID <- integer(n.calls)
  for(l in order(-n.hit,runif(n.calls))){
    ll <- log.q
    for(h in first[l]:(first[l+1]-1)){
      j <- aru[h]
      ll <- ll+dnorm(y[l,j],mu[,j],sigma.d,log=TRUE)-logF[,j]
    }
    joint <- logw+ll
    score <- apply(joint,2,function(v){
      a <- max(v)
      a+log(sum(exp(v-a)))
    })
    i <- which.max(score)
    if(i==ncol(logw)){
      if(i>=M) stop("Raise M above the number of initialized individuals.")
      logw <- cbind(logw,-log(nrow(cells)))
    }
    ID[l] <- i
    logw[,i] <- joint[,i]-score[i]
  }

  grouped <- aggregateStationary(y,ID,M,mindB)
  z <- as.numeric(grouped$calls.detected>0)
  s <- matrix(0,M,2)
  for(i in which(z==1)){
    cell <- sample.int(nrow(cells),1,prob=exp(logw[,i]))
    s[i,] <- cells[cell,]
  }
  s <- init.Dcov(s,z,data$constants$dSS,data$constants$InSS,data$constants$grid)
  d <- data$constants
  search <- recorder.search(d,trim,tile.width,radius.cap,radius.ref,inits)
  starts <- acoustic.starts(d,inits,sum(z),mean(grouped$calls.detected[z==1])+1)
  constants <- c(list(pivot=starts$pivot,M=M,n.calls=n.calls,n.hits=length(aru),
                      n.stats=1+3*ncol(y),first=first,aru=aru,excess=excess),
                 acoustic.constants(d),search$constants)
  #The histories are deterministic functions of the current assignments.
  Nimdata <- list(history=rep(1,M),call.factor=rep(1,M),z=z)
  Niminits <- c(starts$Niminits,list(ID=ID,s=s))
  c(list(N.ind=sum(z),s=s,z=z,ID=ID,first=first,aru=aru,excess=excess,
         trimming=search$trimming,constants=constants,Nimdata=Nimdata,Niminits=Niminits),grouped)
}
