#Stationary callers with unknown individual IDs and zero-truncated negative binomial call counts.
#Match calls across recorders before estimating individual IDs.
#With few detected individuals, theta.C can be hard to estimate.

library(nimble)
library(coda)
source("sim.Acoustic.ss.ztNB.R")
source("build.cluster.R")
source("NimbleModel Acoustic SCR Stationary unknownID ztNB.R")
source("Nimble Functions stationary unknownID ztNB.R")
source("init.data.stationary.unknownID.R")

#The membership sampler connects N.ind to the observations.
nimbleOptions(determinePredictiveNodesInModel=FALSE,
              buildInterfacesForCompiledNestedNimbleFunctions=TRUE)

library(RColorBrewer)
cols1 <- brewer.pal(9,"Greens")

####Simulate some data####
lambda.C <- 8 #mean before zero truncation
theta.C <- 1 #negative binomial size
sigma.u <- 0 #stationary callers
beta0 <- 70 #expected dB at the source
beta1 <- -15 #change in expected dB per unit distance
sigma.d <- 2 #signal SD in dB
mindB <- 60 #recording threshold in dB
buff <- 3 #buffer around the ARU array
X <- as.matrix(expand.grid(0:10,0:10))
#X <- build.cluster(ntraps=64,clusterdim=4,spacingin=1,spacingout=4,plotit=TRUE)

####Habitat and density covariate####
xlim <- range(X[,1])+c(-buff,buff)
ylim <- range(X[,2])+c(-buff,buff)
res <- 0.25
habitat <- make.acoustic.grid(xlim,ylim,res)
x.vals <- habitat$x.vals
y.vals <- habitat$y.vals
dSS <- habitat$dSS
n.cells <- habitat$n.cells
n.cells.x <- habitat$n.cells.x
n.cells.y <- habitat$n.cells.y
cellArea <- habitat$cellArea
InSS <- rep(1,n.cells) #set nonhabitat cells to 0

#Simulate a density covariate and standardize over habitat.
set.seed(1)
grid <- list(x=x.vals,y=y.vals)
obj <- fields::Exp.image.cov(grid=grid,aRange=diff(xlim)/5,setup=TRUE)
D.cov <- as.numeric(fields::sim.rf(obj))
D.cov[InSS==1] <- as.numeric(scale(D.cov[InSS==1]))
D.cov[InSS==0] <- 0

par(mfrow=c(1,1),ask=FALSE)
image(x.vals,y.vals,matrix(D.cov,n.cells.x,n.cells.y),main="D.cov",col=cols1,asp=1)
points(X,pch=4,cex=0.75,col="darkred",lwd=2)

#Choose the intercept for an expected population of 50.
D.beta1 <- 1
D.beta0 <- log(50/(cellArea*sum(InSS*exp(D.beta1*D.cov))))
lambda.cell <- InSS*exp(D.beta0+D.beta1*D.cov)*cellArea
sum(lambda.cell) #expected abundance in the state space
image(x.vals,y.vals,matrix(lambda.cell,n.cells.x,n.cells.y),main="Expected abundance per cell",asp=1)
points(X,pch=4,cex=0.75)

#Change this seed to simulate another population on the same landscape.
set.seed(32348)
data <- sim.Acoustic.ss.ztNB(D.beta0=D.beta0,D.beta1=D.beta1,res=res,InSS=InSS,D.cov=D.cov,
                             beta0=beta0,beta1=beta1,sigma.d=sigma.d,sigma.u=sigma.u,mindB=mindB,
                             X=X,buff=buff,lambda.C=lambda.C,theta.C=theta.C,known.ID=FALSE)
N <- data$truth$N
if(N==0) stop("No individuals simulated. Check the density inputs.")
if(!nrow(data$capture$dB.obs)) stop("No calls detected. Check the simulation settings.")
points(data$truth$s,pch=16,col="#332288")

#One row per detected call with NA for each ARU that missed it.
data$capture$dB.obs[1,]
data$capture$n.obs
mean(rowSums(!is.na(data$capture$dB.obs))) #recorders per detected call
#The simulator shuffles the calls and keeps individual labels in data$truth.

#Check the distribution of the simulated positive counts.
hist(data$truth$n.calls)
mean(data$truth$n.calls)
var(data$truth$n.calls)

####Fit model in NIMBLE####
#Augment the observations and initialize activity centers.
M <- 150 #increase if the posterior for N.ind approaches M
#For field data replace the simulation settings with plausible starts.
inits <- list(beta0=max(data$capture$dB.obs,na.rm=TRUE),beta1=rnorm(1,beta1,1),
              sigma.d=rnorm(1,sigma.d,0.1),theta.C=1)
trim <- "adaptive" #or "all"
#Start with a rough radius. Use the posterior median for future fits if it is far off.
radius.ref <- NULL #use the starting signal parameters or give one distance for all chains
tile.width <- NULL #defaults to radius.ref/5
radius.cap <- NULL #defaults to 3*radius.ref. Above the cap check all ARUs.
nimbuild <- init.data.stationary.unknownID(data=data,M=M,inits=inits,
                                           trim=trim,radius.ref=radius.ref,tile.width=tile.width,
                                           radius.cap=radius.cap)
Niminits <- nimbuild$Niminits
constants <- nimbuild$constants
Nimdata <- nimbuild$Nimdata

#Plot only active centers. Unused rows have a placeholder at (0,0).
image(x.vals,y.vals,matrix(InSS,n.cells.x,n.cells.y),main="Initial activity centers",asp=1)
points(X,pch=4)
points(nimbuild$s[nimbuild$z==1,,drop=FALSE],pch=16)

#Set parameters to monitor.
parameters <- c("beta0","beta1","alpha","sigma.d","lambda.C","theta.C","N.ind",
                "D0","D.beta1","lambda.ind")
parameters2 <- c("ID","calls.detected","s","log.q","z") #save log.q to reconstruct missed calls
nt <- 1 #thinning rate for parameters
nt2 <- nt #keep the same draws for counts, IDs and locations

#Choose the density and abundance updates before configuring the MCMC.
D.sampler <- "AF_slice" #or "separate" for Gibbs D0 and RW D.beta1
N.sampler <- "gibbs" #or "birth.death"
stopifnot(length(D.sampler)==1,D.sampler %in% c("AF_slice","separate"))
stopifnot(length(N.sampler)==1,N.sampler %in% c("gibbs","birth.death"))
block.D <- D.sampler=="AF_slice"

#Choose the activity center and ID updates.
adapt.until <- 500 #burn-in iterations. Freeze custom sampler tuning after this sweep.
rotate.s <- TRUE #one detecting ARU across the current group of calls
reflect.s <- TRUE #two detecting ARUs. Set both switches to FALSE for the original updates.
fast.ID <- TRUE #FALSE restores the original single-call Gibbs sampler
use.split.merge <- TRUE #FALSE keeps only the single-call Gibbs updates for ID
adaptive.anchors <- TRUE #FALSE uses the original Group SCR proposal throughout
count.split <- TRUE #FALSE proposes assignments using acoustic histories alone
use.joint.slope <- TRUE #FALSE restores the scalar beta1 random walk
slope.adaptive <- TRUE #FALSE keeps the joint proposal SD fixed at 2

#Build the model and configure the MCMC.
start.time <- Sys.time()
Rmodel <- nimbleModel(code=NimModel,constants=constants,data=Nimdata,check=FALSE,inits=Niminits)
config.nodes <- c("theta.C","sigma.d","alpha")
if(!use.joint.slope){
  config.nodes <- c(config.nodes,"beta1")
}
if(!block.D){
  config.nodes <- c("D.beta1",config.nodes)
}
conf <- configureMCMC(Rmodel,nodes=config.nodes,monitors=parameters,thin=nt,
                      monitors2=parameters2,thin2=nt2,useConjugacy=FALSE)

#Update the density parameters together or separately.
if(block.D){
  conf$addSampler(target=c("D0","D.beta1"),type="AF_slice",control=list(adaptive=TRUE),silent=TRUE)
}else{
  conf$addSampler(target="D0",type="poissonRateSampler",control=list(cellArea=constants$cellArea),silent=TRUE)
}

#Update the call rate with undetected calls integrated out.
conf$addSampler(target="lambda.C",type="slice",silent=TRUE)
#Update assignments first, then refresh all individuals without a detected call.
#ID enters through groupCalls. Register its sampler on the observed history nodes.
id.type <- "IDSamplerFast"
if(!fast.ID){
  id.type <- "IDSampler"
}
conf$addSampler(target="history",type=id.type,allowData=TRUE,
                control=list(M=M,n.calls=constants$n.calls,mindB=constants$mindB,
                             first=constants$first,aru=constants$aru,excess=constants$excess),silent=TRUE)
if(use.split.merge&&constants$n.calls>1){
  #Group SCR split-merge moves between detected individuals.
  cluster.ups <- 10
  p.split <- 0.5 #original proposal only
  sm.adapt <- adapt.until #learn anchor weights through burn-in
  p.uncertain <- 0.8 #remaining proposals select spatially close calls
  anchor.sd <- max(constants$grid[3],constants$pivot) #fixed scale for ARU centroid distances
  prop.multiplier <- 1 #spatial scale in detection radii
  conf$addSampler(target="history",type="IDSamplerMergeSplit",allowData=TRUE,
                  control=list(M=M,n.calls=constants$n.calls,J=constants$J,X=constants$X,
                               grid=constants$grid,mindB=constants$mindB,first=constants$first,
                               aru=constants$aru,excess=constants$excess,cluster.ups=cluster.ups,
                               adaptive.anchors=adaptive.anchors,sm.adapt=sm.adapt,
                               p.uncertain=p.uncertain,anchor.sd=anchor.sd,
                               p.split=p.split,count.split=count.split,prop.multiplier=prop.multiplier),silent=TRUE)
  cluster.index <- length(conf$getSamplers())
}
if(N.sampler=="gibbs"){
  conf$addSampler(target=c("N.ind","s"),type="directIndividualSampler",
                  control=list(M=M,grid=constants$grid,J=constants$J,
                               mindB=constants$mindB),silent=TRUE)
}else{
  conf$addSampler(target="N.ind",type="zSampler",
                  control=list(M=M,z.ups=max(1,round(M*0.5)),
                               grid=constants$grid,J=constants$J,mindB=constants$mindB),silent=TRUE)
}

geometry.index <- integer(M)
for(i in seq_len(M)){
  target <- paste0("s[",i,", 1:2]")
  conf$addSampler(target=target,type="sSampler",
                  control=list(i=i,xlim=data$constants$xlim,ylim=data$constants$ylim,
                               grid=constants$grid,adaptUntil=adapt.until,direct=N.sampler=="gibbs"),silent=TRUE)
  if(rotate.s||reflect.s){
    conf$addSampler(target=target,type="centerGeometrySampler",
                    control=list(i=i,rotate=rotate.s,reflect=reflect.s,burnin=adapt.until),silent=TRUE)
    geometry.index[i] <- length(conf$getSamplers())
  }
}

#Recompute the strongest ARU for each currently detected individual.
if(use.joint.slope){
  conf$addSampler(target="beta1",type="slopeCenterSampler",
                  control=list(pivot=constants$pivot,M=M,scale=2,adaptive=slope.adaptive,
                               adaptInterval=50,adaptUntil=adapt.until,targetRate=0.44),silent=TRUE)
  slope.index <- length(conf$getSamplers())
}

#Build and compile.
Rmcmc <- buildMCMC(conf)
#runMCMC(Rmcmc,niter=1) #debug in R before compiling
Cmodel <- compileNimble(Rmodel)
Cmcmc <- compileNimble(Rmcmc,project=Rmodel)
Cmcmc$run(0) #clear the initial empty row

####Run the model####
start.time2 <- Sys.time()
Cmcmc$run(1000,reset=FALSE) #rerun this line to append more draws
end.time <- Sys.time()
end.time-start.time #total time including setup and compilation
end.time-start.time2 #sampling time

####Check the fit####
mvSamples <- as.matrix(Cmcmc$mvSamples)
mvSamples2 <- as.matrix(Cmcmc$mvSamples2)

#Reconstruct missed calls from the aligned draws.
k <- mvSamples2[,paste0("calls.detected[",seq_len(M),"]"),drop=FALSE]
samples <- reconstructCalls(mvSamples,mvSamples2,k)
mvSamples <- cbind(samples$primary,n.ind.obs=rowSums(k>0))
mvSamples2 <- samples$secondary

burnin <- adapt.until #iterations to discard before summarizing draws
burnin.draws <- floor(burnin/nt)
if(nrow(mvSamples)<=burnin.draws) stop("Run more iterations before checking the fit.")
keep <- (burnin.draws+1):nrow(mvSamples)
if(constants$sparse.obs){
  print(check.radius.cap(mvSamples,nimbuild$trimming,burnin.draws))
}
plot(mcmc(mvSamples[keep,,drop=FALSE]))

#Compare posterior means with the simulated values.
truth <- c(N.ind=data$truth$N,lambda.ind=data$truth$lambda,N.call=data$truth$n.call,
           D0=exp(D.beta0),D.beta1=D.beta1,lambda.C=lambda.C,theta.C=theta.C,
           beta0=beta0,beta1=beta1,sigma.d=sigma.d,n.ind.obs=data$truth$n.ind.obs)
print(cbind(truth,estimate=colMeans(mvSamples[keep,names(truth),drop=FALSE])))

#Sampler diagnostics
if(rotate.s||reflect.s){
  counts <- rowSums(vapply(geometry.index,function(i){
    Cmcmc$samplerFunctions[[i]]$getMoves()
  },numeric(4)))
  moves.s <- matrix(counts,nrow=2,byrow=TRUE,
                    dimnames=list(c("rotation","reflection"),c("accepted","attempts")))
  print(cbind(moves.s,acceptance=ifelse(moves.s[,2]>0,moves.s[,1]/moves.s[,2],NA)))
}
if(use.joint.slope){
  slope.sampler <- Cmcmc$samplerFunctions[[slope.index]]
  print(c(scale=slope.sampler$getScale(),acceptance=slope.sampler$getAcceptance()))
}
if(use.split.merge&&constants$n.calls>1){
  moves <- Cmcmc$samplerFunctions[[cluster.index]]$getMoves()
  print(setNames(moves,c("accepted.splits","accepted.merges","attempts")))
  if(adaptive.anchors){
    by.anchor <- Cmcmc$samplerFunctions[[cluster.index]]$getAnchorMoves()
    dimnames(by.anchor) <- list(c("original","spatial","uncertain"),c("splits","merges","attempts"))
    print(by.anchor)
  }
}
#Labels can change. Summarize detection counts and pairwise identity instead.
if(max(mvSamples[,"N.ind"])==M){
  warning("N.ind reached M. Increase M and refit.")
}
if(constants$n.calls>1){
  print(mean(mvSamples2[keep,"ID[1]"]==mvSamples2[keep,"ID[2]"]))
}

#Expected abundance per cell. Average after transforming each retained draw.
D0.post <- mvSamples[keep,"D0"]
D.beta1.post <- mvSamples[keep,"D.beta1"]
lambda.cell.ests <- rep(NA_real_,n.cells)
for(j in which(InSS==1)){
  lambda.cell.ests[j] <- cellArea*mean(D0.post*exp(D.beta1.post*D.cov[j]))
}
lambda.cell[InSS==0] <- NA
par(mfrow=c(1,1),ask=FALSE)
zlim <- range(c(lambda.cell,lambda.cell.ests),na.rm=TRUE)
image(x.vals,y.vals,matrix(lambda.cell,n.cells.x,n.cells.y),
      main="Expected abundance per cell",zlim=zlim,asp=1)
image(x.vals,y.vals,matrix(lambda.cell.ests,n.cells.x,n.cells.y),
      main="Expected abundance per cell, posterior means",zlim=zlim,asp=1)
