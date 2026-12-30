# Time only the compiled stationary known-ID history and log miss calculation.
# Run from the repository root. Optional argument gives the output CSV path.
library(nimble)
source("Nimble Functions stationary knownID.R")
args <- commandArgs(TRUE)
compare.scalar <- "--2x2" %in% args
args <- setdiff(args,"--2x2")
output <- if(compare.scalar) "stationary-2x2-observation.csv" else "stationary-observation.csv"
if(length(args)) output <- args[1]

scoreBatch <- nimbleFunction(
  run=function(s=double(2),X=double(2),index=double(1),x=double(2),k=double(1),
               excess=double(2),ss=double(2),slope=double(0),repeats=integer(0),
               nHits=double(1),scalar=integer(0)){
    returnType(double(1))
    values <- numeric(2*length(k))
    for(r in 1:repeats){
      for(i in 1:length(k)){
        if(scalar==1){
          ans <- stationaryScalar(s[i,1:2],X,index,x[i,],k[i],excess[i,],ss[i,],
                                  70,slope,2,60,1,nHits[i])
        }else{
          ans <- stationaryLocal(s[i,1:2],X,index,x[i,],k[i],excess[i,],ss[i,],
                                 70,slope,2,60,1)
        }
        values[2*i-1] <- values[2*i-1]+ans[1]
        values[2*i] <- values[2*i]+ans[2]
      }
    }
    return(values)
  }
)
score <- compileNimble(scoreBatch)
set.seed(7841)
measure <- function(side,slope){
  X <- as.matrix(expand.grid(seq_len(side),seq_len(side)))
  storage.mode(X) <- "double"
  lim <- c(-2,side+3)
  indices <- list(fine=aruSpatialIndex(X),rows=aruSpatialIndex(X,adaptive=TRUE),
                  tile=stationaryTileIndex(X,lim,lim))
  # Ten calls at each of 256 centers. Some centers have only missed calls.
  n <- 256L
  s <- matrix(runif(2*n,lim[1],lim[2]),n,2)
  x <- excess <- ss <- matrix(0,n,nrow(X))
  k <- numeric(n)
  for(i in seq_len(n)){
    d <- sqrt(rowSums(sweep(X,2,s[i,])^2))
    signal <- matrix(rnorm(10*nrow(X),mean=70+slope*d,sd=2),10,byrow=TRUE)
    hits <- signal>=60
    delta <- pmax(signal-60,0)
    k[i] <- sum(rowSums(hits)>0)
    x[i,] <- colSums(hits)
    excess[i,] <- colSums(delta)
    ss[i,] <- colSums(delta^2)
  }
  nHits <- rowSums(x)
  if(compare.scalar){
    indices <- list(fine=indices$fine,tile=indices$tile,
                    fine.scalar=indices$fine,tile.scalar=indices$tile)
  }
  run <- function(mode,repeats){
    score(s,X,indices[[mode]],x,k,excess,ss,slope,repeats,nHits,as.integer(endsWith(mode,".scalar")))
  }
  reference <- run("fine",1L)
  for(mode in names(indices)){
    stopifnot(max(abs(reference-run(mode,1L)))<1e-9)
  }
  repeats <- if(compare.scalar) 500L else 1000L
  times <- list()
  orders <- rbind(c(1,2,4,3),c(2,3,1,4),c(3,4,2,1),c(4,1,3,2))
  blocks <- if(compare.scalar) 4L else 6L
  for(block in seq_len(blocks)){
    visits <- if(compare.scalar) names(indices)[orders[block,]] else sample(names(indices))
    for(mode in visits){
      gc()
      start <- Sys.time()
      value <- run(mode,repeats)
      elapsed <- as.numeric(difftime(Sys.time(),start,units="secs"))
      stopifnot(max(abs(value/repeats-reference))<1e-8)
      times[[length(times)+1]] <- data.frame(J=nrow(X),slope=slope,detected=sum(k>0),
          mode=mode,block=block,evaluations=n*repeats,seconds=elapsed)
    }
  }
  do.call(rbind,times)
}
results <- list()
for(side in c(11,21)){
  for(slope in c(-15,-10)){
    results[[length(results)+1]] <- measure(side,slope)
    tab <- do.call(rbind,results)
    write.csv(tab,output,row.names=FALSE)
    print(aggregate(seconds~J+slope+mode,tab,median))
  }
}
