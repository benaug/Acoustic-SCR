source("Nimble Functions stationary knownID ztNB.R")

# Log ratio of successive marginal factors for indexed calls, after
# removing the focal call. At k=0 the zero truncation does not cancel.
logCountWeight <- nimbleFunction(
  setup = function(model){},
  run = function(k=double(0),log.q=double(0)){
    returnType(double(0))
    theta <- model$theta.C[1]
    lambda <- model$lambda.C[1]
    if(k==0){
      return(dZtMarginal(1,1,log.q,lambda,theta,1,TRUE)-
             dZtMarginal(1,0,log.q,lambda,theta,1,TRUE))
    }
    return(log(theta+k)+log(lambda)-log(theta+lambda*oneMinusExp(log.q)))
  },
  # Marginal count likelihood including the k! from dIDhistory.
  methods = list(
    logFactor = function(k=double(0),log.q=double(0)){
      returnType(double(0))
      return(dZtMarginal(1,k,log.q,model$lambda.C[1],model$theta.C[1],1,TRUE)+lgamma(k+1))
    }
  )
)

source("Nimble Functions stationary unknownID common.R")
