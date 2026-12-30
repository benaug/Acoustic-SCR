#Rscript --vanilla Testing/membership.R [ztNB]
#One known parent, all continuous parameters fixed. Compare the two production
#membership kernels with a Poisson thinning calculation independent of NIMBLE.
library(nimble)
zt <- "ztNB" %in% commandArgs(TRUE)
suffix <- if(zt) " ztNB.R" else ".R"
source("sim.Acoustic.ss.R")
source(paste0("NimbleModel Acoustic SCR Stationary knownID",suffix))
source(paste0("Nimble Functions stationary knownID",suffix))
source("init.data.stationary.knownID.R")
nimbleOptions(determinePredictiveNodesInModel=FALSE)
set.seed(885)
X <- rbind(c(0,0),c(.8,1),c(1.3,.1))
lim <- c(-1.5,2.5)
d <- make.acoustic.grid(lim,lim,1)
d$X <- X
d$J <- nrow(X)
d$xlim <- d$ylim <- lim
d$mindB <- 60
d$InSS <- as.numeric(seq_len(d$n.cells)!=16)
d$D.cov <- seq(-1,1,length.out=d$n.cells)
d$area <- sum(d$InSS)
w <- d$InSS*exp(.7*d$D.cov)
starts <- list(beta0=70,beta1=-15,sigma.d=2,D.beta1=.7,D0=4/sum(w),lambda.C=2)
if(zt){
  starts$theta.C <- 1.2
}
capture <- list(dB.obs=rbind(c(64,NA,NA),c(62,NA,NA)),clusterID.obs=c(1,1))
M <- 25
b <- init.data.stationary.knownID(list(constants=d,capture=capture),M,inits=starts)
#Integrate the all-miss probability over each habitat cell using midpoint
#quadrature. Condition on positive totals for the zero-truncated model.
unseen.mean <- function(n){
  r <- (seq_len(n)-.5)/n-.5
  offsets <- as.matrix(expand.grid(r,r))
  prior <- dpois(0:200,2)
  if(zt){
    prior <- dnbinom(0:200,mu=2,size=1.2)
    prior[1] <- 0
    prior <- prior/sum(prior)
  }
  no.hit <- numeric(d$n.cells)
  for(i in which(w>0)){
    points <- sweep(offsets,2,d$dSS[i,],"+")
    q <- rep(1,nrow(points))
    for(j in seq_len(d$J)){
      distance <- sqrt(rowSums(sweep(points,2,X[j,])^2))
      q <- q*pnorm(60,70-15*distance,2)
    }
    #Evaluate the PGF by Horner's rule.
    p <- 0
    for(m in rev(seq_along(prior))){
      p <- prior[m]+q*p
    }
    no.hit[i] <- mean(p)
  }
  starts$D0*sum(w*no.hit)
}
mu <- unseen.mean(100)
stopifnot(abs(unseen.mean(50)-mu)<2e-4)
target <- dpois(0:(M-1),mu)
target <- target/sum(target)
target <- c(target[1:8],sum(target[-(1:8)]))

model <- nimbleModel(NimModel,constants=b$constants,data=b$Nimdata,inits=b$Niminits,check=FALSE)
stopifnot(is.finite(model$calculate()),abs(model$lambda.ind-4)<1e-10)
control <- list(M=M,J=d$J,mindB=d$mindB,grid=d$grid)
mcmcs <- lapply(c("direct","birth.death"),function(method){
  conf <- configureMCMC(model,nodes=character(),monitors="N.ind",useConjugacy=FALSE)
  if(method=="direct"){
    conf$addSampler(target=c("N.ind",paste0("s[",2:M,", 1:2]")),type="directIndividualSampler",
                    control=c(control,list(slots=2:M)),silent=TRUE)
  }else{
    conf$addSampler(target="N.ind",type="zSampler",control=c(control,list(z.ups=10)),silent=TRUE)
  }
  buildMCMC(conf)
})
Cmodel <- compileNimble(model)
compiled <- compileNimble(mcmcs,project=model)
for(i in 1:2){
  set.seed(2140+i)
  fit <- compiled[[i]]
  fit$run(51000,reset=TRUE,progressBar=FALSE)
  u <- as.matrix(fit$mvSamples)[1001:51000,"N.ind"]-1
  stopifnot(all(u>=0&u<M),Cmodel$z[1]==1,sum(Cmodel$z)==Cmodel$N.ind,
            abs(Cmodel$getLogProb()-Cmodel$calculate())<1e-8)
  bins <- pmin(u,8)
  estimate <- tabulate(bins+1,nbins=9)/length(u)
  se <- vapply(0:8,function(j) sd(colMeans(matrix(bins==j,250)))/sqrt(200),numeric(1))
  print(data.frame(sampler=c("direct","birth.death")[i],bin=0:8,target,estimate,se))
  stopifnot(all(abs(estimate-target)<5*se+.0002))
}
message("Both membership samplers matched the conditional distribution of unseen abundance.")
