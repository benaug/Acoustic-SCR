#Mobile callers with unknown individual IDs and Poisson call counts.
#Match calls across recorders before estimating individual IDs.

library(nimble)
library(coda)
source("sim.Acoustic.ss.R")
source("build.cluster.R")
source("NimbleModel Acoustic SCR Mobile unknownID.R")
source("Nimble Functions mobile unknownID.R")
source("init.data.mobile.unknownID.R")

#The membership sampler connects N.ind to the observations.
nimbleOptions(determinePredictiveNodesInModel=FALSE,
              buildInterfacesForCompiledNestedNimbleFunctions=TRUE)

library(RColorBrewer)
cols1 <- brewer.pal(9,"Greens")

####Simulate some data####
lambda.C <- 10 #mean calls per individual
sigma.u <- 0.25 #SD of each call coordinate around its activity center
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
data <- sim.Acoustic.ss(D.beta0=D.beta0,D.beta1=D.beta1,res=res,InSS=InSS,D.cov=D.cov,
                        beta0=beta0,beta1=beta1,sigma.d=sigma.d,sigma.u=sigma.u,mindB=mindB,
                        X=X,buff=buff,lambda.C=lambda.C,known.ID=FALSE)
N <- data$truth$N
if(N==0) stop("No individuals simulated. Check the density inputs.")
if(!nrow(data$capture$dB.obs)) stop("No calls detected. Check the simulation settings.")
points(data$truth$s,pch=16,col="#332288")

#One row per detected call with NA for each ARU that missed it.
data$capture$dB.obs[1,]
data$capture$n.obs
mean(rowSums(!is.na(data$capture$dB.obs))) #recorders per detected call
#The simulator shuffles the calls and keeps individual labels in data$truth.

#Show all calls, detected calls and individual activity centers.
plot(data$truth$s,xlim=xlim,ylim=ylim,pch=16,xlab="X",ylab="Y")
points(data$truth$u,col="#332288",pch=16)
points(data$truth$u.obs,col="#6699CC",pch=16)
for(i in seq_len(data$truth$n.call)){
  center <- data$truth$s[data$truth$clusterID[i],]
  lines(rbind(data$truth$u[i,],center))
}
points(X,pch=4)
points(data$truth$s,col="#F0E442",pch=16)

####Fit model in NIMBLE####
#Augment the observations and initialize activity centers.
M.s <- 200 #individual slots
M.u <- 1250 #call slots, including missed calls
#For field data replace the simulation settings with plausible starts.
inits <- list(beta0=max(data$capture$dB.obs,na.rm=TRUE),beta1=rnorm(1,beta1,1),
              sigma.d=rnorm(1,sigma.d,0.1))
trim <- "adaptive" #or "all"
#Start with a rough radius. Use the posterior median for future fits if it is far off.
radius.ref <- NULL #use the starting signal parameters or give one distance for all chains
tile.width <- NULL #defaults to radius.ref/5
radius.cap <- NULL #defaults to 3*radius.ref. Above the cap check all ARUs.
fast.obs <- TRUE #FALSE stores both distances and means and uses all ARUs
nimbuild <- init.data.mobile.unknownID(data=data,M.s=M.s,M.u=M.u,inits=inits,
                                       sigma.u=abs(rnorm(1,sigma.u,0.10)),
                                       trim=trim,radius.ref=radius.ref,tile.width=tile.width,
                                       radius.cap=radius.cap,fast.obs=fast.obs)
Niminits <- nimbuild$Niminits
constants <- nimbuild$constants
Nimdata <- nimbuild$Nimdata
n.calls <- data$capture$n.obs

#Plot only active centers. Unused rows have a placeholder at (0,0).
image(x.vals,y.vals,matrix(InSS,n.cells.x,n.cells.y),main="Initial activity centers",asp=1)
points(X,pch=4)
points(nimbuild$s[nimbuild$z.s==1,,drop=FALSE],pch=16)

#Set parameters to monitor.
parameters <- c("beta0","beta1","alpha","sigma.d","lambda.C","N.ind","N.call",
                "D0","D.beta1","lambda.ind","sigma.u","n.ind.obs")
parameters2 <- c("callID","calls.detected","s","u","calls","z.s","z.u")
nt <- 1 #thinning rate for parameters
nt2 <- nt #keep the same draws for counts, IDs and locations

#Choose the density and abundance updates before configuring the MCMC.
D.sampler <- "AF_slice" #or "separate" for Gibbs D0 and RW D.beta1
N.sampler <- "gibbs" #or "birth.death"
stopifnot(length(D.sampler)==1,D.sampler %in% c("AF_slice","separate"))
stopifnot(length(N.sampler)==1,N.sampler %in% c("gibbs","birth.death"))
block.D <- D.sampler=="AF_slice"

#Choose the call location and ID updates.
adapt.until <- 500 #burn-in iterations. Freeze custom sampler tuning after this sweep.
use.joint.ID <- TRUE #FALSE restores the separate ID and location updates
fast.ID <- TRUE #FALSE restores the original joint parent weights
use.split.merge <- TRUE #FALSE skips the additional split-merge moves
cluster.ups <- 30 #split-merge attempts per iteration
collapse.rate <- TRUE #integrate lambda.C over the split-merge sweep
rotate.calls <- TRUE #add an angular move to joint updates for single-ARU calls
fast.miss <- TRUE #screen missed calls before filling cache rows
fast.grid <- TRUE #FALSE integrates over the full grid
u.adaptive <- TRUE
reflect.calls <- TRUE #FALSE skips the extra move for two-ARU calls
u.passes <- 1

#Build the model and configure the MCMC.
start.time <- Sys.time()
Rmodel <- nimbleModel(code=NimModel,constants=constants,data=Nimdata,check=FALSE,inits=Niminits)
config.nodes <- c("sigma.d","alpha","beta1")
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

#The collapsed sweep includes its own exact draw of lambda.C.
joint.rate <- use.split.merge&&n.calls>1&&collapse.rate
if(!joint.rate){
  conf$addSampler(target="lambda.C",type="poissonRateSampler",silent=TRUE)
}

#Update the assignments before classifying parents as detected or undetected.
#In joint mode, each location proposal is followed by a conditional ID draw.
u.control <- list(n.calls=n.calls,J=constants$J,mindB=constants$mindB,
                  scale=0.2,adaptive=u.adaptive,passes=u.passes,reflect=reflect.calls,joint.ID=use.joint.ID,
                  fast.ID=fast.ID,
                  rotate=use.joint.ID&&rotate.calls,
                  adaptInterval=50,adaptUntil=adapt.until,targetRate=0.35)
if(use.joint.ID){
  conf$addSampler(target="u",type="uSampler",control=u.control,silent=TRUE)
  u.index <- length(conf$getSamplers())
}else{
  conf$addSampler(target="calls",type="IDSampler",
                  control=list(M.s=M.s,n.calls=n.calls),silent=TRUE)
}
if(use.split.merge&&n.calls>1){
  split.targets <- "calls"
  if(joint.rate){
    split.targets <- c("calls","lambda.C")
  }
  conf$addSampler(target=split.targets,type="IDSamplerMergeSplit",
                  control=list(n.calls=n.calls,M.s=M.s,M.u=M.u,grid=constants$grid,
                               cluster.ups=cluster.ups,collapse.rate=joint.rate,fast.grid=fast.grid),silent=TRUE)
  cluster.index <- length(conf$getSamplers())
}

#callSampler counts the current detected IDs before redrawing missed calls.
call.targets <- "calls"
if(N.sampler=="gibbs"){
  call.targets <- c("calls","N.ind")
}
conf$addSampler(target=call.targets,type="callSampler",
                control=list(n.calls=n.calls,fast.miss=fast.miss,direct=N.sampler=="gibbs",grid=constants$grid,
                             J=constants$J,M.s=M.s,M.u=M.u,mindB=constants$mindB),silent=TRUE)
if(N.sampler=="birth.death"){
  conf$addSampler(target="N.ind",type="zSampler",
                  control=list(M=M.s,M.u=M.u,n.calls=n.calls,fast.miss=fast.miss,
                               z.ups=max(1,round(M.s*0.5)),
                               grid=constants$grid,J=constants$J,mindB=constants$mindB),silent=TRUE)
}

#Preserve the original sweep order when conditioning on the sampled IDs.
if(!use.joint.ID){
  conf$addSampler(target="u",type="uSampler",control=u.control,silent=TRUE)
  u.index <- length(conf$getSamplers())
}
conf$addSampler(target=c("s","sigma.u"),type="sSampler",
                control=list(M.s=M.s,M.u=M.u,grid=constants$grid,fast.grid=fast.grid,
                             updateCenter=rep(1,M.s),sigma.u.max=constants$sigma.u.max),silent=TRUE)

#Build and compile.
Rmcmc <- buildMCMC(conf)
#runMCMC(Rmcmc,niter=1) #debug in R before compiling
Cmodel <- compileNimble(Rmodel)
Cmcmc <- compileNimble(Rmcmc,project=Rmodel)
Cmcmc$run(0) #clear the initial empty row

####Run the model####
start.time2 <- Sys.time()
Cmcmc$run(2500,reset=FALSE) #rerun this line to append more draws
end.time <- Sys.time()
end.time-start.time #total time including setup and compilation
end.time-start.time2 #sampling time

####Check the fit####
mvSamples <- as.matrix(Cmcmc$mvSamples)
mvSamples2 <- as.matrix(Cmcmc$mvSamples2)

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
           D0=exp(D.beta0),D.beta1=D.beta1,lambda.C=lambda.C,
           beta0=beta0,beta1=beta1,sigma.d=sigma.d,sigma.u=sigma.u,n.ind.obs=data$truth$n.ind.obs)
print(cbind(truth,estimate=colMeans(mvSamples[keep,names(truth),drop=FALSE])))

#Sampler diagnostics
u.sampler <- Cmcmc$samplerFunctions[[u.index]]
summary(u.sampler$getScales())
summary(u.sampler$getAcceptance())
if(reflect.calls){
  reflections <- u.sampler$getReflections()
  if(reflections[2]>0){
    print(c(reflection.acceptance=reflections[1]/reflections[2]))
  }
}
if(use.joint.ID&&rotate.calls){
  rotations <- u.sampler$getRotations()
  if(rotations[2]>0){
    print(c(rotation.acceptance=rotations[1]/rotations[2]))
  }
}

#Labels are exchangeable. Compare call pairs and the number of detected parents.
ID.samples <- mvSamples2[,paste0("callID[",seq_len(n.calls),"]"),drop=FALSE]
summary(mvSamples[keep,"n.ind.obs"])
if(n.calls>1){
  print(mean(ID.samples[keep,1]==ID.samples[keep,2]))
}
if(use.split.merge&&n.calls>1){
  moves <- Cmcmc$samplerFunctions[[cluster.index]]$getMoves()
  print(setNames(moves,c("splits","merges","attempts")))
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
