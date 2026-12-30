#Stationary unknown ID. Integrate over centers and missed calls independently
#of the sampler, then compare all five partitions of three observed calls.
library(nimble)
zt <- "ztNB" %in% commandArgs(TRUE)
suffix <- if(zt) " ztNB.R" else ".R"
source(paste0("Nimble Functions stationary unknownID",suffix))
source(paste0("NimbleModel Acoustic SCR Stationary unknownID",suffix))
source("init.data.stationary.unknownID.R")
nimbleOptions(determinePredictiveNodesInModel=FALSE,
              buildInterfacesForCompiledNestedNimbleFunctions=TRUE)
set.seed(1978)
M <- 24
X <- rbind(c(0,0),c(1,0),c(0,1))
y <- rbind(c(64,NA,NA),c(62,61,NA),c(NA,63,NA))
grid <- c(-1,-1,.5,6,6)
cells <- as.matrix(expand.grid(seq(-.75,1.75,.5),seq(-.75,1.75,.5)))
habitat <- as.numeric(cells[,1]<1.5)
example <- list(constants=list(X=X,mindB=60,dSS=cells,InSS=habitat,grid=grid),
                capture=list(dB.obs=y,n.obs=nrow(y)))
b <- init.data.stationary.unknownID(example,M,68,-11,3)
constants <- list(pivot=.4,M=M,J=3,mindB=60,X=X,n.cells=nrow(cells),grid=grid,
                  cellArea=.25,InSS=habitat,D.cov=cells[,2],n.calls=3,n.hits=length(b$aru),
                  n.stats=10,first=b$first,aru=b$aru,excess=b$excess,sparse.obs=TRUE,
                  aruIndex=b$constants$aruIndex,indexSize=length(b$constants$aruIndex))
starts <- list(N.ind=2,D0=.6,D.beta1=.25,alpha=8-.4*11,beta1=-11,sigma.d=3,lambda.C=3,
               s=rbind(c(.25,.2),c(.75,.2),matrix(0,M-2,2)),ID=c(1,1,2))
if(zt) starts$theta.C <- 1.2
#For a given group of k calls, sum Pr(m)*(m)_k*q^(m-k) over all totals m.
#Multiply by the raw observed likelihoods and integrate against intensity.
#The bit mask for each nonempty subset is 1 through 7. Zero denotes no hits.
reference <- function(n){
  r <- (seq_len(n)-.5)/n*.5-.25
  offsets <- as.matrix(expand.grid(r,r))
  intensity <- .6*habitat*exp(.25*cells[,2])
  prior <- if(zt) dnbinom(0:200,mu=3,size=1.2) else dpois(0:200,3)
  if(zt) prior[1] <- 0
  prior <- prior/sum(prior)
  v <- numeric(8)
  for(i in which(habitat==1)){
    s <- sweep(offsets,2,cells[i,],"+")
    q <- rep(1,nrow(s))
    likelihood <- matrix(1,nrow(s),3)
    for(j in 1:3){
      mu <- 68-11*sqrt(rowSums(sweep(s,2,X[j,])^2))
      miss <- pnorm(60,mu,3)
      q <- q*miss
      for(l in 1:3){
        obs <- if(is.na(y[l,j])) miss else dnorm(y[l,j],mu,3)
        likelihood[,l] <- likelihood[,l]*obs
      }
    }
    for(k in 0:3){
      p <- 0
      for(m in 200:k) p <- p*q+prior[m+1]*choose(m,k)*factorial(k)
      for(mask in 0:7){
        use <- bitwAnd(mask,c(1L,2L,4L))>0
        if(sum(use)!=k) next
        w <- p
        for(l in which(use)) w <- w*likelihood[,l]
        v[mask+1] <- v[mask+1]+intensity[i]*.25*mean(w)
      }
    }
  }
  #The unseen individuals form an independent Poisson population. Account
  #for the available slots given one, two or three detected individuals.
  weights <- c(v[8],v[4]*v[5],v[6]*v[3],v[2]*v[7],v[2]*v[3]*v[5])
  weights <- weights*ppois(M-c(1,2,2,2,3),v[1])
  weights/sum(weights)
}
target <- reference(60)
print(target)
stopifnot(max(abs(target-reference(30)))<1e-4,all(target>0))
model <- nimbleModel(NimModel,constants=constants,inits=starts,check=FALSE,
                     data=list(history=rep(1,M),call.factor=rep(1,M),z=c(1,1,rep(0,M-2))))
stopifnot(is.finite(model$calculate()),abs(model$beta0-68)<1e-10)
warmup <- 2000L
mcmcs <- lapply(c(FALSE,TRUE),function(sm){
  conf <- configureMCMC(model,nodes=character(),monitors="ID",useConjugacy=FALSE)
  conf$addSampler(target="history",type="IDSamplerFast",control=constants,allowData=TRUE,silent=TRUE)
  if(sm){
    control <- c(constants,list(cluster.ups=10,p.split=.5,prop.multiplier=1,count.split=zt,
                                adaptive.anchors=TRUE,sm.adapt=warmup,p.uncertain=.8,anchor.sd=.5))
    conf$addSampler(target="history",type="IDSamplerMergeSplit",control=control,allowData=TRUE,silent=TRUE)
  }
  conf$addSampler(target=c("N.ind","s"),type="directIndividualSampler",control=constants,silent=TRUE)
  for(i in seq_len(M)){
    conf$addSampler(target=paste0("s[",i,", 1:2]"),type="sSampler",silent=TRUE,
                    control=list(i=i,xlim=c(-1,2),ylim=c(-1,2),grid=grid,direct=TRUE,adaptUntil=warmup))
  }
  buildMCMC(conf)
})
Cmodel <- compileNimble(model)
compiled <- compileNimble(mcmcs,project=model)
for(i in 1:2){
  set.seed(12839+i)
  fit <- compiled[[i]]
  fit$run(warmup+100000L,reset=TRUE,progressBar=FALSE)
  ids <- as.matrix(fit$mvSamples)[warmup+seq_len(100000L),paste0("ID[",1:3,"]")]
  #Label-invariant partition index in the same order as the integrated weights.
  index <- ifelse(ids[,1]==ids[,2],ifelse(ids[,1]==ids[,3],1,2),
                  ifelse(ids[,1]==ids[,3],3,ifelse(ids[,2]==ids[,3],4,5)))
  estimate <- tabulate(index,nbins=5)/length(index)
  se <- vapply(1:5,function(j) sd(colMeans(matrix(index==j,500)))/sqrt(200),numeric(1))
  print(data.frame(split.merge=i==2,partition=c(111,112,121,122,123),target,estimate,se))
  stopifnot(all(abs(estimate-target)<5*se+.0002),
            abs(Cmodel$getLogProb()-Cmodel$calculate())<1e-8)
  if(i==2) stopifnot(all(fit$samplerFunctions[[2]]$getMoves()[1:2]>0))
}
message("Stationary partitions matched quadrature with and without split-merge.")
