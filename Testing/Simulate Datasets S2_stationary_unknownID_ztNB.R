#Stationary callers with unknown individual IDs and zero-truncated negative binomial call counts.
scenario <- "S2_stationary_unknownID_ztNB"
source(if(dir.exists("Testing")) "Testing/Acoustic.helpers.R" else "Acoustic.helpers.R",local=TRUE)
n.datasets <- 100
if(exists("study.n",inherits=FALSE)){
  n.datasets <- study.n
}

source(file.path(repo,"sim.Acoustic.ss.R"))
#Keep the landscape fixed across replicates and ID models.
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

####Habitat and density covariate####
xlim <- range(X[,1])+c(-buff,buff)
ylim <- range(X[,2])+c(-buff,buff)
res <- 0.25
habitat <- make.acoustic.grid(xlim,ylim,res)
x.vals <- habitat$x.vals
y.vals <- habitat$y.vals
n.cells <- habitat$n.cells
cellArea <- habitat$cellArea
InSS <- rep(1,n.cells) #set nonhabitat cells to 0

#Simulate a density covariate and standardize over habitat.
set.seed(1)
grid <- list(x=x.vals,y=y.vals)
obj <- fields::Exp.image.cov(grid=grid,aRange=diff(xlim)/5,setup=TRUE)
D.cov <- as.numeric(fields::sim.rf(obj))
D.cov[InSS==1] <- as.numeric(scale(D.cov[InSS==1]))
D.cov[InSS==0] <- 0

#Choose the intercept for an expected population of 50.
D.beta1 <- 1
D.beta0 <- log(50/(cellArea*sum(InSS*exp(D.beta1*D.cov))))

#Replicate 1 reproduces the example. The ID models use the same survey seed.
simulate.one <- function(seed){
  set.seed(seed)
  data <- sim.Acoustic.ss.ztNB(D.beta0=D.beta0,D.beta1=D.beta1,res=res,InSS=InSS,D.cov=D.cov,
                               beta0=beta0,beta1=beta1,sigma.d=sigma.d,sigma.u=sigma.u,mindB=mindB,
                               X=X,buff=buff,lambda.C=lambda.C,theta.C=theta.C,known.ID=FALSE)
  N <- data$truth$N
  if(N==0) stop("No individuals simulated. Check the density inputs.")
  if(!nrow(data$capture$dB.obs)) stop("No calls detected. Check the simulation settings.")
  data
}
simulate.datasets(scenario,n.datasets,"sim.Acoustic.ss.ztNB.R",simulate.one)
