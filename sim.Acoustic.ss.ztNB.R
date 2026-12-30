# Keep the ztNB entry point and use the same population and observation model.
source("sim.Acoustic.ss.R")

sim.Acoustic.ss.ztNB <-
  function(N=NA,beta0=NA,beta1=NA,sigma.d=NA,sigma.u=NA,mindB=NA,X=NA,buff=NA,lambda.C=NA,theta.C=NA,s=NULL,
           D.beta0=NULL,D.beta1=NULL,res=NULL,InSS=NULL,D.cov=NULL,known.ID=TRUE){
    sim.Acoustic.ss(N=N,beta0=beta0,beta1=beta1,sigma.d=sigma.d,sigma.u=sigma.u,mindB=mindB,
                    X=X,buff=buff,lambda.C=lambda.C,theta.C=theta.C,s=s,
                    D.beta0=D.beta0,D.beta1=D.beta1,res=res,InSS=InSS,D.cov=D.cov,known.ID=known.ID)
  }
