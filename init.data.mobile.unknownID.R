source("init.data.mobile.knownID.R")

# The detected rows are already matched across ARUs. Initialize their
# parent labels from the recordings alone, without using simulated IDs.
init.data.mobile.unknownID <- function(data,M.s,M.u,sigma.u=NULL,trim="adaptive",tile.width=NULL,
                                       radius.cap=NULL,radius.ref=NULL,inits=NULL,fast.obs=TRUE){
  if(is.null(sigma.u)){
    sigma.u <- inits$sigma.u
  }
  if(length(sigma.u)!=1) stop("Supply a starting value for sigma.u.")
  y <- data$capture$dB.obs
  X <- as.matrix(data$constants$X)
  if(!is.matrix(y) || nrow(y)<1 || ncol(y)!=nrow(X) ||
     any(rowSums(!is.na(y))==0) || any(!is.finite(y[!is.na(y)])) ||
     any(y[!is.na(y)]<data$constants$mindB))
    stop("Supply one nonempty row per detected call, with valid levels at or above mindB.")
  if(!is.finite(M.s) || M.s<2 || M.s!=floor(M.s) ||
     !is.finite(M.u) || M.u<=nrow(y) || M.u!=floor(M.u))
    stop("Check M.s and leave room for missed calls in M.u.")
  if(!is.finite(sigma.u) || sigma.u<=0) stop("Supply a positive initial sigma.u.")

  # Start with the best localized rows. Combine nearby ARU centroids
  # using a movement radius with a floor for coarse spatial resolution.
  hit <- !is.na(y)
  w <- y-data$constants$mindB+1
  w[!hit] <- 0
  xy <- (w/rowSums(w)) %*% X[,1:2,drop=FALSE]
  radius <- max(2*data$constants$res,2.5*sigma.u)
  centers <- matrix(0,M.s,2)
  count <- integer(M.s)
  ID <- integer(nrow(y))
  n <- 0L
  for(l in order(-rowSums(hit),runif(nrow(y)))){
    d2 <- (centers[seq_len(n),1]-xy[l,1])^2+(centers[seq_len(n),2]-xy[l,2])^2
    if(n==0 || min(d2)>radius^2){
      n <- n+1L
      if(n>=M.s) stop("Raise M.s above the number of initial groups.")
      i <- n
    }else{
      i <- which.min(d2)
    }
    ID[l] <- i
    count[i] <- count[i]+1L
    centers[i,] <- centers[i,]+(xy[l,]-centers[i,])/count[i]
  }
  # Reuse the mobile location starts, habitat check and padded observation
  # arrays. Only the local copy gets these provisional parent labels.
  data$capture$clusterID.obs <- ID
  if(!is.null(inits)){
    inits$sigma.u <- sigma.u
  }
  b <- init.data.mobile.knownID(data,M.s,M.u,trim,tile.width,radius.cap,radius.ref,inits,fast.obs)
  #With unknown IDs the provisional labels are starting values.
  b$Nimdata$callID <- NULL
  if(!is.null(inits)){
    b$constants$n.calls <- nrow(y)
    b$Niminits$callID <- b$callID
    if(is.null(inits$lambda.C)){
      b$Niminits$lambda.C <- b$Niminits$lambda.C+1
    }
  }
  b
}
