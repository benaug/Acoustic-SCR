NimModel <- nimbleCode({
  ###priors###
  lambda.C ~ dunif(0,100) #mean calls/individual
  sigma.u ~ dunif(0,sigma.u.max) #call dispersion around individual
  #attenuation function parameters
  beta1 ~ dunif(-100,0) #assuming must be negative (dB decays with distance)
  # alpha = expected dB above threshold at the fixed reference distance.
  # Translating both bounds preserves beta0 ~ Uniform(50,100) independently of beta1.
  alpha ~ dunif(50-mindB+pivot*beta1,100-mindB+pivot*beta1)
  beta0 <- alpha+mindB-pivot*beta1
  sigma.d ~ dunif(0,10)
  # D0 is the density where D.cov is zero.
  D0 ~ dunif(0,100)
  D.beta1 ~ dnorm(0,sd=10)
  D.intercept <- D0*cellArea
  # Factor out D.intercept so the activity centers do not depend on D0.
  lambda.cell[1:n.cells] <- InSS[1:n.cells]*exp(D.beta1*D.cov[1:n.cells])
  pi.cell[1:n.cells] <- lambda.cell[1:n.cells]/pi.denom
  pi.denom <- sum(lambda.cell[1:n.cells])
  cdf.cell[1:n.cells] <- SCR.cdf(pi.cell[1:n.cells])
  lambda.ind <- D.intercept*pi.denom
  N.ind ~ dpois(lambda.ind)

  #Model for individuals (parents)
  for(i in 1:M.s){
    # Membership is updated jointly with N.ind. Inactive centers are (0,0).
    s[i,1:2] ~ dAC(prob=pi.cell[1:n.cells],cdf=cdf.cell[1:n.cells],grid=grid[1:5],z=z.s[i])
    #call model
    calls[i] ~ dActivePois(lambda.C=lambda.C,z=z.s[i]) #number of total calls per individual
  }
  # callID is a mutable parent index, also used by the movement density.
  # Only the first n.calls rows are detections.
  calls.detected[1:M.s] <- mobileDetected(callID[1:M.u],n.calls,M.s)
  n.ind.obs <- sum(calls.detected[1:M.s]>0)

  #Model for calls (children)
  for(l in 1:M.u){
    #only update sigma.u from z.u=1 calls, requires custom u distribution and update
    u[l,1:2] ~ dnorm_censor(s[callID[l],1:2],sd=sigma.u,z.u=z.u[l])
    if(sparse.obs){
      dB[l,1:J] ~ ddBmobileLocal(u=u[l,1:2],X=X[1:J,1:2],index=aruIndex[1:indexSize],
                                 hits=nHits[l],beta0=beta0,beta1=beta1,zeros=zeros[l,1:J],
                                 sigma.d=sigma.d,mindB=mindB,z.u=z.u[l])
    }else{
      D[l,1:J] <- GetD(u=u[l,1:2],X=X[1:J,1:2],z.u=z.u[l])
      if(fast.obs){
        dB[l,1:J] ~ ddBmobileD(D=D[l,1:J],beta0=beta0,beta1=beta1,zeros=zeros[l,1:J],
                               sigma.d=sigma.d,mindB=mindB,z.u=z.u[l])
      }else{
        mu[l,1:J] <- GetMu(beta0=beta0,beta1=beta1,D=D[l,1:J],z.u=z.u[l])
        dB[l,1:J] ~ ddBmobile(mu=mu[l,1:J],zeros=zeros[l,1:J],sigma.d=sigma.d,mindB=mindB,z.u=z.u[l])
      }
    }
  }
  N.call <- sum(z.u[1:M.u]) #call abundance
})
