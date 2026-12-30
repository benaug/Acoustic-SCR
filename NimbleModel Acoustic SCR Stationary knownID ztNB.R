NimModel <- nimbleCode({
  ###priors###
  lambda.C ~ dunif(0,100) #mean before zero truncation
  theta.C ~ dunif(0,100) #NB overdispersion parameter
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

  ###likelihoods###
  for(i in 1:M){
    # Membership is updated jointly with N.ind. Inactive centers are (0,0).
    s[i,1:2] ~ dAC(prob=pi.cell[1:n.cells],cdf=cdf.cell[1:n.cells],grid=grid[1:5],z=z[i])
    #detection model
    if(sparse.obs){
      if(trim.mode==1){
        local.obs[i,1:2] <- localAcoustic(s[i,1:2],X[1:J,1:2],trap.order[1:n.links],
                                          tile.info[1:n.bounds],detected[i,1:n.detected.cols],
                                          n.detect[i,1:J],calls.detected[i],
                                          sum.excess[i,1:J],ss.excess[i,1:J],
                                          beta0,beta1,sigma.d,mindB,z[i])
      }else{
        # Historical searches used only by the comparison scripts.
        if(scalar.obs){
          local.obs[i,1:2] <- stationaryScalar(s[i,1:2],X[1:J,1:2],aruIndex[1:indexSize],
                                              n.detect[i,1:J],calls.detected[i],
                                              sum.excess[i,1:J],ss.excess[i,1:J],
                                              beta0,beta1,sigma.d,mindB,z[i],nHits[i])
        }else{
          local.obs[i,1:2] <- stationaryLocal(s[i,1:2],X[1:J,1:2],aruIndex[1:indexSize],
                                             n.detect[i,1:J],calls.detected[i],
                                             sum.excess[i,1:J],ss.excess[i,1:J],
                                             beta0,beta1,sigma.d,mindB,z[i])
        }
      }
      log.q[i] <- local.obs[i,1]
      history[i] ~ dLocalHistory(lp=local.obs[i,2],indexedCalls=0)
    }else{
      D[i,1:J] <- GetD(s=s[i,1:2], X=X[1:J,1:2], z=z[i])
      # One log CDF per ARU. The count factor integrates all missed calls.
      logF[i,1:J] <- logMissARU(D[i,1:J],beta0,beta1,sigma.d,mindB,z[i])
      log.q[i] <- sum(logF[i,1:J])
      n.detect[i,1:J] ~ dStationary(k=calls.detected[i],sum.excess=sum.excess[i,1:J],
                                    ss.excess=ss.excess[i,1:J],D=D[i,1:J],
                                    beta0=beta0,beta1=beta1,sigma.d=sigma.d,
                                    mindB=mindB,logF=logF[i,1:J],z=z[i])
    }
    call.factor[i] ~ dZtMarginal(k=calls.detected[i],log.q=log.q[i],lambda.C=lambda.C,
                                 theta.C=theta.C,z=z[i])
  }
})
