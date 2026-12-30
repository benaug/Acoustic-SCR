#A single prior-predictive replicate. Run through Testing/run.R calibration.
source("Testing/design.R")
args <- commandArgs(TRUE)
out <- args[1]
model.id <- args[2]
replicate.id <- as.integer(args[3])
iterations <- as.integer(args[4])
warmup <- as.integer(args[5])
job <- paste(model.id,replicate.id,sep="-")
seed <- 710000L+100000L*match(model.id,names(examples))+replicate.id
mobile <- model.id %in% c("mk","mu")
unknown <- model.id %in% c("up","uz","mu")
zt <- model.id %in% c("sz","uz")
script <- parse(paste0("testscript ",examples[model.id],".R"))
options(device=function(...) pdf(NULL,width=12,height=10))
#Load the same libraries, simulator, model definition and samplers.
for(expr in script){
  if(identical(expr[[1]],as.name("<-"))) break
  eval(expr,.GlobalEnv)
}

#The original priors are broad. Keep the survey area and covariate scale
#small enough for the implied population and call counts to fit in memory.
X <- as.matrix(expand.grid(seq(0,.15,.075),seq(0,.15,.075)))
buff <- .025
res <- .02
mindB <- 60
xlim <- ylim <- c(-buff,.15+buff)
habitat <- make.acoustic.grid(xlim,ylim,res)
x.vals <- habitat$x.vals
y.vals <- habitat$y.vals
n.cells.x <- habitat$n.cells.x
n.cells.y <- habitat$n.cells.y
InSS <- rep(1,habitat$n.cells)
D.cov <- seq(-.025,.025,length.out=habitat$n.cells)
#Condition only on the observed call count, never on truth or fit quality.
#Redraw the entire parameter vector and dataset together for each attempt.
set.seed(seed)
for(attempt in 1:1000){
  D0 <- runif(1,0,100)
  D.beta1 <- rnorm(1,0,10)
  lambda.C <- runif(1,0,100)
  beta0 <- runif(1,50,100)
  beta1 <- runif(1,-100,0)
  sigma.d <- runif(1,0,10)
  theta.C <- NULL
  sigma.u <- 0
  if(zt){
    theta.C <- runif(1,0,100)
  }
  if(mobile){
    sigma.u <- runif(1,0,10)
  }
  data <- sim.Acoustic.ss(D.beta0=log(D0),D.beta1=D.beta1,res=res,InSS=InSS,D.cov=D.cov,
                          beta0=beta0,beta1=beta1,sigma.d=sigma.d,sigma.u=sigma.u,
                          mindB=mindB,X=X,buff=buff,lambda.C=lambda.C,theta.C=theta.C,
                          known.ID=!unknown)
  if(data$capture$n.obs>=2&&data$capture$n.obs<=160) break
}
stopifnot(data$capture$n.obs>=2,data$capture$n.obs<=160)
truth <- c(N.ind=data$truth$N,lambda.ind=data$truth$lambda,N.call=data$truth$n.call,
           D0=D0,D.beta1=D.beta1,lambda.C=lambda.C,beta0=beta0,beta1=beta1,sigma.d=sigma.d)
if(zt){
  truth <- c(truth,theta.C=theta.C)
}
if(mobile){
  truth <- c(truth,sigma.u=sigma.u)
}
if(unknown){
  truth <- c(truth,n.ind.obs=data$truth$n.ind.obs)
}
saveRDS(list(seed=seed,attempt=attempt,truth=truth,capture=data$capture),
        file.path(out,paste0(job,"-inputs.rds")))
#From here the fit sees observed data only. Set fixed interior starts.
data$truth <- NULL
M <- M.s <- 40
M.u <- 1600
inits <- list(beta0=80,beta1=-50,sigma.d=5,D0=50,lambda.C=40)
if(zt){
  inits$theta.C <- 20
}
set.seed(seed+1000000L)
begin <- which(vapply(script,identical,logical(1),quote(trim <- "adaptive")))
stopifnot(length(begin)==1)
for(i in begin:length(script)){
  expr <- script[[i]]
  if(identical(expr,quote(start.time2 <- Sys.time()))) break
  if(is.call(expr)&&identical(expr[[1]],as.name("<-"))){
    if(identical(expr[[2]],as.name("adapt.until"))) expr[[3]] <- warmup
    if(identical(expr[[2]],as.name("nimbuild"))&&mobile) expr[[3]]$sigma.u <- 1
  }
  eval(expr,.GlobalEnv)
}
stopifnot(is.finite(Cmodel$calculate()))
set.seed(seed+2000000L)
Cmcmc$run(iterations,reset=TRUE,progressBar=FALSE)
#Reuse count reconstruction and monitor alignment from the example.
begin <- which(vapply(script,identical,logical(1),quote(mvSamples <- as.matrix(Cmcmc$mvSamples))))
stopifnot(length(begin)==1)
for(i in begin:length(script)){
  expr <- script[[i]]
  eval(expr,.GlobalEnv)
  if(is.call(expr)&&identical(expr[[1]],as.name("<-"))&&identical(expr[[2]],as.name("keep"))) break
}
source("check-DA.R")
draws <- mvSamples[keep,names(truth),drop=FALSE]
stopifnot(all(is.finite(draws)),nrow(draws)==iterations-warmup)
saveRDS(draws,file.path(out,paste0(job,".rds")))
#Randomize ties for discrete quantities. Use the same rank sample size in all fits.
#Spaced MCMC draws can remain dependent. Save the effective sizes to diagnose this.
set.seed(seed+3000000L)
take <- floor(seq(nrow(draws)/20,nrow(draws),length.out=20))
tab <- do.call(rbind,lapply(names(truth),function(p){
  x <- draws[,p]
  t <- truth[[p]]
  limits <- quantile(x,c(.05,.95),names=FALSE)
  rank <- sum(x[take]<t)+sample.int(1+sum(x[take]==t),1)-1
  data.frame(model=model.id,replicate=replicate.id,seed=seed,attempt=attempt,calls=data$capture$n.obs,
             parameter=p,truth=t,mean=mean(x),lower=limits[1],upper=limits[2],
             covered=t>=limits[1]&&t<=limits[2],rank=rank,rank.draws=length(take),
             ess=unname(coda::effectiveSize(x)))
}))
write.csv(tab,file.path(out,paste0(job,"-ranks.csv")),row.names=FALSE)
cat("PASS",job,"\n")
