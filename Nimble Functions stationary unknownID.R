source("Nimble Functions stationary knownID.R")

# The Poisson ratio is lambda.C for every active individual and cancels.
logCountWeight <- nimbleFunction(
  setup = function(model){},
  run = function(k=double(0),log.q=double(0)){
    returnType(double(0))
    return(0.0)
  },
  # Marginal count likelihood including the k! from dIDhistory.
  methods = list(
    logFactor = function(k=double(0),log.q=double(0)){
      returnType(double(0))
      return(dPoisMarginal(1,k,log.q,model$lambda.C[1],1,TRUE)+lgamma(k+1))
    }
  )
)

source("Nimble Functions stationary unknownID common.R")
