source("Nimble Functions stationary.R")

# NB mean lambda.C, size theta.C, conditioned on a positive total.
# Integrate the missed calls with the detected histories left unconditional.
dZtMarginal <- nimbleFunction(
  run = function(x=double(0),k=double(0),log.q=double(0),lambda.C=double(0),
                 theta.C=double(0),z=double(0),log=integer(0)){
    returnType(double(0))
    lp <- 0.0
    if(z==0){
      if(k>0) lp <- -Inf
    }else if(theta.C<=0 | lambda.C<0){
      lp <- -Inf
    }else if(lambda.C==0){
      # Limit of the positive count distribution is a single call.
      if(k==0) lp <- log.q
      if(k>1) lp <- -Inf
    }else if(k>0 | log.q<0){
      a <- lambda.C/theta.C
      v <- log1p(a*oneMinusExp(log.q))
      norm <- log(oneMinusExp(-theta.C*log1p(a)))
      if(k>0){
        lp <- lgamma(theta.C+k)-lgamma(theta.C)-lgamma(k+1)+
              k*log(a)-(theta.C+k)*v-norm
      }else{
        # Subtract the mass of zero total calls from the NB generating
        # function. Keep log.q on the log scale even if exp(log.q) is zero.
        logRatio <- log(a)+log.q-v
        if(logRatio < -40){
          logPositive <- log(theta.C)+logRatio
        }else{
          logPositive <- log(oneMinusExp(-theta.C*log1p(exp(logRatio))))
        }
        lp <- -theta.C*v+logPositive-norm
      }
    }
    if(log) return(lp)
    return(exp(lp))
  }
)

# Likelihood-only node. Simulate calls with sim.Acoustic.ss.ztNB.
rZtMarginal <- nimbleFunction(
  run = function(n=integer(0),k=double(0),log.q=double(0),lambda.C=double(0),
                 theta.C=double(0),z=double(0)){
    returnType(double(0))
    return(1)
  }
)

logNoCalls <- nimbleFunction(
  setup = function(model){},
  run = function(log.q=double(0)){
    returnType(double(0))
    return(dZtMarginal(1,0,log.q,model$lambda.C[1],model$theta.C[1],1,TRUE))
  }
)
