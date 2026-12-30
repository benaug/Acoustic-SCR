#Independent sums over total calls, conditional draws and a finite birth/death chain.
library(nimble)
source("Nimble Functions stationary knownID.R")
source("Nimble Functions stationary knownID ztNB.R")
set.seed(78124)

#For k observed calls and miss probability q, the unnormalized weights are
#Pr(m)*choose(m,k)*q^(m-k). Keep positive counts only for ztNB.
weights <- function(zt,k,q,rate,size){
  m <- 0:6000
  if(zt){
    w <- dnbinom(m,size=size,mu=rate)
    w[1] <- 0
    w <- w/pnbinom(0,size=size,mu=rate,lower.tail=FALSE)
  }else{
    w <- dpois(m,rate)
  }
  w[m<k] <- 0
  use <- m>=k
  w[use] <- w[use]*choose(m[use],k)*q^(m[use]-k)
  stopifnot(sum(tail(w,100))<1e-14*sum(w)+1e-290)
  w
}
marginal <- function(zt,k,q,rate,size,z=1){
  if(zt) return(dZtMarginal(1,k,log(q),rate,size,z,TRUE))
  dPoisMarginal(1,k,log(q),rate,z,TRUE)
}
tests <- 0
for(zt in c(FALSE,TRUE)){
  for(rate in c(.05,3,8)){
    for(size in c(.2,1.2,20)){
      for(k in c(0,1,3,12)){
        for(q in c(0,1e-16,.0001,.25,.99999,1)){
          target <- log(sum(weights(zt,k,q,rate,size)))
          actual <- marginal(zt,k,q,rate,size)
          stopifnot(isTRUE(all.equal(target,actual,tolerance=1e-9,scale=1)),
                    marginal(zt,k,q,rate,size,0)==if(k==0) 0 else -Inf)
          tests <- tests+1
        }
      }
    }
  }
}
message(tests," marginal call likelihoods matched enumeration.")

#Compare empirical CDFs with the enumerated posterior, including k=0 and
#unused slots. Dvoretzky-Kiefer-Wolfowitz bound with total error budget 1e-6.
n <- 30000L
q <- c(.15,.85,.35,.92,1)
k <- c(0,0,1,5,0)
bound <- sqrt(log(2*8/1e-6)/(2*n))
for(zt in c(FALSE,TRUE)){
  primary <- cbind(lambda.C=rep(3,n))
  if(zt){
    primary <- cbind(primary,theta.C=1.2)
  }
  secondary <- matrix(rep(c(1,1,1,1,0,log(q)),each=n),n)
  colnames(secondary) <- c(paste0("z[",1:5,"]"),paste0("log.q[",1:5,"]"))
  post <- reconstructCalls(primary,secondary,k)
  draws <- post$secondary[,paste0("calls[",1:5,"]")]
  stopifnot(all(draws[,5]==0),all(rowSums(draws)==post$primary[,"N.call"]))
  for(j in 1:4){
    w <- weights(zt,k[j],q[j],3,1.2)
    stopifnot(all(draws[,j]>=max(k[j],as.integer(zt))),max(draws[,j])<length(w))
    err <- max(abs(cumsum(tabulate(draws[,j]+1,nbins=length(w)))/n-cumsum(w)/sum(w)))
    stopifnot(err<bound)
    cat("ztNB",zt,"k",k[j],"q",q[j],"CDF error",err,"limit",bound,"\n")
  }
}

#Hold the number detected and each unseen animal's miss probability fixed.
#The number unseen then has a Poisson law truncated at the available slots.
#Aggregate over labels. Check both directions at each edge and the boundary holds.
for(zt in c(FALSE,TRUE)){
  for(detected in c(0,1,4)){
    for(q in c(.05,.65,.999)){
      lambda <- 8
      prob <- sum(weights(zt,0,q,3,1.2))
      zero <- marginal(zt,0,q,3,1.2)
      u <- 0:10
      target <- dpois(u,lambda*prob)
      target <- target/sum(target)
      P <- matrix(0,length(u),length(u))
      for(i in 1:10){
        old <- detected+u[i]
        ratio <- dpois(old+1,lambda,log=TRUE)-dpois(old,lambda,log=TRUE)
        P[i,i+1] <- .5*min(1,exp(ratio+logCountCorrection(old,old+1,detected)+zero))
        P[i+1,i] <- .5*min(1,exp(-ratio+logCountCorrection(old+1,old,detected)-zero))
      }
      diag(P) <- 1-rowSums(P)
      flow <- target*P
      stopifnot(min(P)>=0,max(abs(flow-t(flow)))<1e-10,
                max(abs(as.vector(target%*%P)-target))<1e-10)
    }
  }
}
message("Conditional count draws and 18 birth/death transition matrices passed.")

#Replay rate draws against the normalized conditional CDF.
for(case in list(c(0,0,100),c(0,1,100),c(9,.001,2),c(80,4,100))){
  count <- case[1]
  exposure <- case[2]
  upper <- case[3]
  set.seed(983)
  uniform <- runif(100)
  set.seed(983)
  samples <- replicate(100,rPoissonRate(count,exposure,upper))
  if(exposure==0){
    p <- samples/upper
  }else{
    p <- pgamma(samples,count+1,rate=exposure)/pgamma(upper,count+1,rate=exposure)
  }
  stopifnot(max(abs(p-uniform))<1e-9)
}
message("Poisson rate draws matched the bounded conditional CDF.")
