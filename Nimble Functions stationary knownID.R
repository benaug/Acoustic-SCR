source("Nimble Functions stationary.R")

# Sum choose(m,k) * Pr(m) * q^(m-k) over all total counts m >= k.
# The detected-history densities are unconditional, so there is no
# additional factor (1-q)^k here.
dPoisMarginal <- nimbleFunction(
  run = function(x=double(0),k=double(0),log.q=double(0),lambda.C=double(0),
                 z=double(0),log=integer(0)){
    returnType(double(0))
    lp <- 0.0
    if(z==1){
      lp <- -lambda.C*oneMinusExp(log.q)
      if(k>0) lp <- lp+k*log(lambda.C)-lgamma(k+1)
    }else if(k>0) lp <- -Inf
    if(log) return(lp)
    return(exp(lp))
  }
)

# Likelihood-only node. Simulate calls with sim.Acoustic.ss.
rPoisMarginal <- nimbleFunction(
  run = function(n=integer(0),k=double(0),log.q=double(0),lambda.C=double(0),z=double(0)){
    returnType(double(0))
    return(1)
  }
)

# Same zero-detection probability for a proposed birth and an active parent.
logNoCalls <- nimbleFunction(
  setup = function(model){},
  run = function(log.q=double(0)){
    returnType(double(0))
    return(dPoisMarginal(1,0,log.q,model$lambda.C[1],1,TRUE))
  }
)

# Poisson thinning gives an effective exposure sum_i z_i * (1-q_i).
marginalRateSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    M <- control$M
    upper <- uniformUpper(model,target)
    calcNodes <- model$getDependencies(target)
  },
  run = function(){
    exposure <- 0.0
    total <- 0.0
    for(i in 1:M){
      if(model$z[i]==1){
        exposure <- exposure+oneMinusExp(model$log.q[i])
        total <- total+model$calls.detected[i]
      }
    }
    if(exposure==0){
      model$lambda.C[1] <<- upper*runif(1,0,1)^(1/(total+1))
    }else{
      model$lambda.C[1] <<- rPoissonRate(total,exposure,upper)
    }
    model$calculate(calcNodes)
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods = list(reset=function(){})
)
