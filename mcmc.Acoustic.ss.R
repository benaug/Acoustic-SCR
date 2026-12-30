e2dist=function (x, y){
  i = sort(rep(1:nrow(y), nrow(x)))
  dvec = sqrt((x[, 1] - y[i, 1])^2 + (x[, 2] - y[i, 2])^2)
  matrix(dvec, nrow = nrow(x), ncol = nrow(y), byrow = F)
}


mcmc.Acoustic.ss=
  function(data,niter=NA,nburn=NA, nthin=NA,nthin2=NA, M1 = NA,M2=NA, inits=NA,
           proppars=NA,storeLatent=FALSE,plotLatent=FALSE,initTrue=FALSE,IDknown=FALSE,
           savestate=TRUE,states=NA){
    par(mfrow=c(1,1),ask=FALSE)
    
    # This older sampler also accepts flat data saved before the simulator update.
    if(is.null(data$capture)) data=list(constants=data,truth=data,capture=data)
    dB.obs=data$capture$dB.obs
    X=as.matrix(data$constants$X)
    J=nrow(X)
    xlim=data$constants$xlim
    ylim=data$constants$ylim
    mindB=data$constants$mindB
    beta0=inits$beta0
    beta1=inits$beta1
    sigma.d=inits$sigma.d
    sigma.u=inits$sigma.u
    psi=inits$psi
    lambda.C=inits$lambda.C
    n.obs= nrow(dB.obs)
    dB.obs= rbind(dB.obs, matrix(NA,nrow=M1-nrow(dB.obs), ncol=nrow(X)) )
    zero.guys= c(rep(0, n.obs) , rep(1, M1-n.obs))
    z1= c(rep(1,n.obs),rep(0, M1-n.obs))
    z2=rbinom(M2,1,psi)
    restart=FALSE #restarting from "states"?
    
    if(any(is.na(states))){#start from scratch (not continuing a chain)
      if(initTrue){ #initialize from true latent states (simulated data sets only)
        dB.obs=data$truth$dB
        dB.obs[dB.obs < mindB]=NA
        n.obs= nrow(dB.obs)
        dB.obs= rbind(dB.obs, matrix(NA,nrow=M1-nrow(dB.obs), ncol=nrow(X)) )
        N=nrow(data$truth$s)
        n.obs=nrow(data$truth$u)
        if(n.obs>M1)stop("Must increase individual data augmentation to initialize.")
        s=matrix(NA,nrow=M2,ncol=2)
        s[1:N,]=data$truth$s
        u=matrix(NA,nrow=M1,ncol=2)
        u[1:n.obs,]=data$truth$u
        u[(n.obs+1):M1,]=c(runif(M1-n.obs,xlim[1],xlim[2]),runif(M1-n.obs,ylim[1],ylim[2])) #fill so acceptance rate isn't NA
        clusterID=rep(NA,M1)
        clusterID[1:n.obs]=data$truth$clusterID
        clusterID[(n.obs+1):M1]=sample(1:M2,M1-n.obs,replace=TRUE)
        z1=c(rep(1,n.obs),rep(0,M1-n.obs))
        z2=c(rep(1,N),rep(0,M2-N))
        s[(N+1):M2,]=cbind(runif(M2-N,xlim[1],xlim[2]),runif(M2-N,ylim[1],ylim[2]))
        zero.guys= 1*(rowSums(is.na(dB.obs))==J)
        n.obs= sum(zero.guys==0)
        counts=data$truth$n.calls
      }else{
        #initialize u and s
        u=cbind(runif(M1,xlim[1],xlim[2]),runif(M1,ylim[1],ylim[2]))
        #Optimize starting locations given where they are heard
        idx=which(rowSums(!is.na(dB.obs))>0) #switch for those actually caught
        for(i in 1:n.obs){
          detections=!is.na(dB.obs[i,])
          trps= matrix(X[detections,1:2],ncol=2,byrow=FALSE)
          weights=dB.obs[i,detections]/sum(dB.obs[i,detections]) #weight by received dB
          if(nrow(trps)>1){
            u[i,]= c(sum(trps[,1]*weights),sum(trps[,2]*weights))
          }else{
            u[i,]= trps+rnorm(2,0,0.1) #put some noise in here so they are not directly on top of a trap
          }
        }
        s=cbind(runif(M2,xlim[1],xlim[2]),runif(M2,ylim[1],ylim[2]))
        clusterID=rep(NA,M1)
        if(IDknown){#if IDs of detected calls known, initialize them to truth here
          clusterID[1:n.obs]=data$capture$clusterID.obs
          #then need to adjust s given known ID u inits
          capID=unique(clusterID[1:n.obs])
          for(i in capID){
            u.tmp=u[which(clusterID==i),]
            if(is.matrix(u.tmp)){
              s[i,]=colMeans(u.tmp)
            }else{
              s[i,]=u.tmp
            }
          }
        }else{
          for(i in 1:n.obs){
            dists=sqrt((s[,1]-u[i,1])^2+(s[,2]-u[i,2])^2)
            dists[z2==0]=Inf
            clusterID[i]=which(dists==min(dists))
          }
        }
        clusterID[(n.obs+1):M1]=sample(1:M2,M1-n.obs,replace=TRUE)
        z1=c(rep(1,n.obs),rep(0,M1-n.obs))
        z2=rep(0,M2)
        z2[unique(clusterID[1:n.obs])]=1
        Ntarget=psi*M2
        add=Ntarget-sum(z2)
        if(add>0){
          idx=which(z2==0)
          if(length(idx)==1){
            z2[idx]=1
          }else{
            idx=sample(idx,add)
            z2[idx]=1
          }
        }
      }
      counts=rep(0,M2)
      for(i in 1:M2){
        if(z2[i]==1){
          counts[i]=sum(clusterID==i&z1==1)
        }
      }
      counts[z2==0]=rpois(sum(z2==0),lambda.C)
      ll.C=dpois(counts,lambda.C,log=TRUE)
    }else{
      #restart chain from "states" (for restarting a chain)
      dB.obs=states$dB.obs
      zero.guys=1*(rowSums(is.na(dB.obs))==J)
      s=states$s
      u=states$u
      z1=states$z1
      z2=states$z2
      counts=states$counts
      clusterID=states$clusterID
      beta0=states$parms[1]
      beta1=states$parms[2]
      sigma.d=states$parms[3]
      sigma.u=states$parms[4]
      lambda.C=states$parms[5]
      psi=states$parms[6]
      restart=TRUE
      print("Restarting from 'states', skipping adapt phase.")
    }
    
    #store output
    nstore=(niter-nburn)/nthin
    if(nburn%%nthin!=0){
      nstore=nstore+1
    }
    out= matrix(NA,nrow=nstore,ncol=9)
    colnames(out)=c("beta0","beta1","sigma.d","sigma.u","lambda.C","psi","N.child","n","N.parent")
    if(storeLatent){
      nstore2=(niter-nburn)/nthin2
      if(nburn%%nthin2!=0){
        nstore2=nstore2+1
      }
      IDout= matrix(NA, nrow=nstore2, ncol=M1)
      uout= array(NA, dim=c(nstore2,M1,2))
      sout= array(NA, dim=c(nstore2,M2,2))
      z1out= matrix(NA,nrow=nstore2,ncol=M1)
      z2out= matrix(NA,nrow=nstore2,ncol=M2)
    }
    
    #obs mod likelihood
    zeros=is.na(dB.obs)
    notzeros=!zeros
    D= e2dist(u, X) 
    mu=beta0+ beta1*D
    mu.cand=mu
    zeros.vec=which(z1==1&zeros)
    notzeros.vec=which(z1==1&notzeros)
    ll.y=matrix(0,nrow=nrow(dB.obs),ncol=nrow(X))
    ll.y[zeros.vec]= pnorm( mindB, mu[zeros.vec], sigma.d,log=TRUE)
    ll.y[notzeros.vec]= dnorm(dB.obs[notzeros.vec],  mu[notzeros.vec] , sigma.d,log=TRUE)
    ll.y.cand=ll.y
    
    #check initial sigma.u likelihood
    z1idx=which(z1==1) #only z1=1 calls
    ll.u=rep(0,M1)
    for(l in z1idx){
      ll.u[l]=log(dnorm(u[l,1],s[clusterID[l],1],sigma.u)/
                    (pnorm(xlim[2],s[clusterID[l],1],sigma.u)-pnorm(xlim[1],s[clusterID[l],1],sigma.u)))
      ll.u[l]=ll.u[l]+log(dnorm(u[l,2],s[clusterID[l],2],sigma.u)/
                            (pnorm(ylim[2],s[clusterID[l],2],sigma.u)-pnorm(ylim[1],s[clusterID[l],2],sigma.u)))
    }
    if(!is.finite(sum(ll.u)))stop("ll.u not finite after initialization. Try raising sigma.u and/or psi init. Try raising psi init first.")
    
    #adaptive tuning
    if(restart==TRUE){ #assuming already tuned
      S.beta=states$tune$S.beta
      S.sigma.d=states$tune$S.sigma.d
      S.lambda.C=states$tune$S.lambda.C
    }else{
      S.beta=diag(1,2)
      S.sigma.d=1
      S.lambda.C=1
    }
    
    iteridx=iteridx2=1 #iteration counters for thinned output
    s.up.warn=0
    cap.idx=which(zero.guys==0)#for marginal u updates of detected calls
    for(iter in 1:niter){
      #update zero vectors used to speed up obs mod LL
      zeros.vec=which(z1==1&zeros)
      notzeros.vec=which(z1==1&notzeros)

      #joint beta0, beta1 update
      ll.y.sum=sum(ll.y)
      v = rnorm(2)
      Beta_prop = c(beta0,beta1) + S.beta %*% v
      beta0.cand=Beta_prop[1]
      beta1.cand=Beta_prop[2]
      mu.cand= beta0.cand+beta1.cand*D
      ll.y.cand=ll.y
      ll.y.cand[zeros.vec]= pnorm( mindB, mu.cand[zeros.vec], sigma.d,log=TRUE)
      ll.y.cand[notzeros.vec]= dnorm(dB.obs[notzeros.vec],  mu.cand[notzeros.vec] , sigma.d,log=TRUE)
      ll.y.cand.sum=sum(ll.y.cand)
      acceptance.prob = min(1, exp(ll.y.cand.sum - ll.y.sum))
      if (runif(1) < acceptance.prob) {
        beta0=beta0.cand
        beta1=beta1.cand
        ll.y=ll.y.cand
        ll.y.sum=ll.y.cand.sum
        mu= mu.cand
      }
      if(iter <= proppars$n.adapt&restart==FALSE) {
        S.beta = ramcmc::adapt_S(S.beta, v, acceptance.prob, iter - 1)
      }
      
      #update sigma.d
      v = rnorm(1)
      sigma.d.cand = as.numeric(sigma.d + S.sigma.d*v)
      if(sigma.d.cand>0){
        ll.y.cand=ll.y
        ll.y.cand[zeros.vec]= pnorm( mindB, mu[zeros.vec], sigma.d.cand,log=TRUE)
        ll.y.cand[notzeros.vec]= dnorm(dB.obs[notzeros.vec],  mu[notzeros.vec] , sigma.d.cand,log=TRUE)
        ll.y.cand.sum=sum(ll.y.cand)
        acceptance.prob = min(1, exp(ll.y.cand.sum - ll.y.sum))
        if (runif(1) < acceptance.prob) {
          sigma.d=sigma.d.cand
          ll.y=ll.y.cand
        }
      }else{
        acceptance.prob=0
      }
      if(iter <= proppars$n.adapt&restart==FALSE) {
        S.sigma.d = ramcmc::adapt_S(S.sigma.d, v, acceptance.prob, iter - 1)
      }
      
      if(IDknown==FALSE){
        #Do we update u[,l] from full conditional? If so, do it first
        if(proppars$marg.u.up==TRUE&iter%%proppars$marg.u.iter==0){
          #computationally efficient to restrict the distance around the focal u
          #can restrict based on ll.u or ll.y
          #currently taking minimum distance
          d.max.y=min(D[z1==1,][exp(ll.y[z1==1,])==1]) #distance beyond which y likelihood is not 1, can usually go smaller than this, too.
          d.max.u=4*sigma.u #ll.u beyond 4*sigma.u is negligible
          d.max=min(d.max.y,d.max.u) #choose smallest
          for(l in cap.idx){
            res=sigma.u/2
            xgrid=seq(u[l,1]-d.max,u[l,1]+d.max,res)
            ygrid=seq(u[l,2]-d.max,u[l,2]+d.max,res)
            grid.u=expand.grid(xgrid,ygrid)
            grid.D=e2dist(grid.u,X)
            grid.mu=beta0+beta1*grid.D
            grid.ll.y=grid.D*0
            for(j in 1:J){
              if(zeros[l,j]){
                grid.ll.y[,j]=pnorm( mindB, grid.mu[,j], sigma.d,log=TRUE)
              }else{
                grid.ll.y[,j]=dnorm(dB.obs[l,j], grid.mu[,j], sigma.d,log=TRUE)
              }
            }
            grid.ll.y=rowSums(grid.ll.y)
            
            #distance between this u and all s's
            dists=sqrt((u[l,1]-s[,1])^2+(u[l,2]-s[,2])^2)
            multiplier=4 #exclude s's farther than multiplier*sigma.u. 4 is a good value to use
            #but rarely a u may be > 4*sigma.u from it's currently assigned s. So need to adjust in those cases.
            s.near.u=c()
            while(length(s.near.u)==0){
              s.near.u=which(dists<(multiplier*sigma.u)&z2==1)
              multiplier=multiplier+0.5
            }
            grid.ll.u=matrix(0,nrow=nrow(grid.u),ncol=length(s.near.u))
            for(i in 1:length(s.near.u)){
                grid.ll.u[,i]=log(dnorm(grid.u[,1],s[s.near.u[i],1],sigma.u)/
                                    (pnorm(xlim[2],s[s.near.u[i],1],sigma.u)-pnorm(xlim[1],s[s.near.u[i],1],sigma.u)))
                grid.ll.u[,i]=grid.ll.u[,i]+log(dnorm(grid.u[,2],s[s.near.u[i],2],sigma.u)/
                                                  (pnorm(ylim[2],s[s.near.u[i],2],sigma.u)-pnorm(ylim[1],s[s.near.u[i],2],sigma.u)))+grid.ll.y
                
            }
            # grid.u.joint=log(rowSums(exp(grid.ll.u)))
            grid.u.joint=LogSumExpRcpp(grid.ll.u) #Rcpp with overflow avoidance
            probs=exp(grid.u.joint)/sum(exp(grid.u.joint))
            picku=sample(1:length(probs),1,prob=probs)
            u[l,]=as.numeric(grid.u[picku,])
            
            # Really should visualize some of these plots to make sure trimming settings make sense for a given data set
            # this image works with dynamic grid calculation
            # image(xgrid,ygrid,matrix(probs,nrow=length(xgrid)),xlim=range(xgrid)+c(-2,2),ylim=range(ygrid)+c(-2,2),main=l)
            # points(X[,1],X[,2],pch=4)
            # trapcaps=which(!is.na(dB.obs[l,]))
            # points(X[trapcaps,1],X[trapcaps,2],pch=4,col="darkred",lwd=2)
            # points(u[l,1],u[l,2],pch=16)
            # points(s[z2==1,1],s[z2==1,2],pch=16,col="green")
          }

          #update obs model distances, mus, and ll.y after updating u
          D= e2dist(u, X) 
          mu=beta0+ beta1*D
          ll.y=matrix(0,nrow=nrow(dB.obs),ncol=nrow(X))
          ll.y[zeros.vec]= pnorm( mindB, mu[zeros.vec], sigma.d,log=TRUE)
          ll.y[notzeros.vec]= dnorm(dB.obs[notzeros.vec],  mu[notzeros.vec] , sigma.d,log=TRUE)
        }
        
        #marginal likelihood
        ll.margID=matrix(log(0),nrow=M1,ncol=M2)
        bvnpart=matrix(log(0),nrow=M1,ncol=M2)
        ll.margID1D=rep(0,M1)
        Cprobs=z2*lambda.C/(sum(z2*lambda.C))
        z1idx=which(z1==1)
        for(i in 1:M2){ #for each individual it may belong to
          if(z2[i]==0)next
          bvnpart[z1idx,i]=log(dnorm(u[z1idx,1],s[i,1],sigma.u)/
                                 (pnorm(xlim[2],s[i,1],sigma.u)-pnorm(xlim[1],s[i,1],sigma.u)))
          bvnpart[z1idx,i]=bvnpart[z1idx,i]+log(dnorm(u[z1idx,2],s[i,2],sigma.u)/
                                                  (pnorm(ylim[2],s[i,2],sigma.u)-pnorm(ylim[1],s[i,2],sigma.u)))
          ll.margID[z1idx,i]=bvnpart[z1idx,i]+log(Cprobs[i])
        }
        # ll.margID1D[z1idx]=log(rowSums(exp(ll.margID[z1idx,])))
        ll.margID1D[z1idx]=LogSumExpRcpp(ll.margID[z1idx,]) #Rcpp with overflow avoidance
        
        #update s's marginal likelihood
        for(i in 1:M2){
          if(z2[i]==1){
            ll.margID.cand=ll.margID
            ll.margID1D.cand=ll.margID1D
            bvnpart.cand=bvnpart
            s.cand= cbind(rnorm(1,s[i,1],proppars$s), rnorm(1,s[i,2],proppars$s))
            inbox= s.cand[1]< xlim[2] & s.cand[1]> xlim[1] & s.cand[2] < ylim[2] & s.cand[2] > ylim[1]
            if(inbox){
              bvnpart.cand[z1idx,i]=log(dnorm(u[z1idx,1],s.cand[1],sigma.u)/
                                          (pnorm(xlim[2],s.cand[1],sigma.u)-pnorm(xlim[1],s.cand[1],sigma.u)))
              bvnpart.cand[z1idx,i]=bvnpart.cand[z1idx,i]+log(dnorm(u[z1idx,2],s.cand[2],sigma.u)/
                                                                (pnorm(ylim[2],s.cand[2],sigma.u)-pnorm(ylim[1],s.cand[2],sigma.u)))
              ll.margID.cand[z1idx,i]=bvnpart.cand[z1idx,i]+log(Cprobs[i])
              # ll.margID1D.cand=log(rowSums(exp(ll.margID.cand)))
              ll.margID1D.cand[z1idx]=LogSumExpRcpp(ll.margID.cand[z1idx,]) #Rcpp with overflow avoidance
              ll.sum=sum(ll.margID1D)
              ll.sum.cand=sum(ll.margID1D.cand)
              if(is.finite(ll.sum.cand)){
                if(runif(1)<exp(ll.sum.cand-ll.sum)){
                  s[i,]=s.cand
                  ll.margID[,i]=ll.margID.cand[,i]
                  bvnpart[,i]=bvnpart.cand[,i]
                  ll.margID1D=ll.margID1D.cand
                }
              }else{
                warning("proppars$s too large causing nonfinite likelihood for proposed s")
                s.up.warn=s.up.warn+1
              }
            }
          }else{
            s[i,]=c(runif(1,xlim[1],xlim[2]),runif(1,ylim[1],ylim[2]))
          }
        }
        
        #Marginal z2 update.
        for(i in 1:M2){
          z2.cand=z2
          z2.cand[i]=1-z2.cand[i]
          prior = dbinom(z2[i], 1, psi, log = TRUE)
          prior.cand = dbinom(z2.cand[i], 1, psi, log = TRUE)
          Cprobs.cand=z2.cand*lambda.C/(sum(z2.cand*lambda.C))
          bvnpart.cand=bvnpart
          if(z2.cand[i]==1){
            bvnpart.cand[z1idx,i]=log(dnorm(u[z1idx,1],s[i,1],sigma.u)/
                                        (pnorm(xlim[2],s[i,1],sigma.u)-pnorm(xlim[1],s[i,1],sigma.u)))
            bvnpart.cand[z1idx,i]=bvnpart.cand[z1idx,i]+log(dnorm(u[z1idx,2],s[i,2],sigma.u)/
                                                              (pnorm(ylim[2],s[i,2],sigma.u)-pnorm(ylim[1],s[i,2],sigma.u)))
          }else{
            bvnpart.cand[z1idx,i]=log(0)
          }
          ll.margID.cand=matrix(log(0),nrow=M1,ncol=M2)
          ll.margID.cand[z1idx,z2.cand==1]=bvnpart.cand[z1idx,z2.cand==1]+log(Cprobs.cand[z2.cand==1])
          # ll.margID1D.cand=log(rowSums(exp(ll.margID.cand[z1idx,])))
          ll.margID1D.cand=rep(0,M1)
          ll.margID1D.cand[z1idx]=LogSumExpRcpp(ll.margID.cand[z1idx,]) #Rcpp with overflow avoidance
          ll.sum=sum(ll.margID1D)
          ll.sum.cand=sum(ll.margID1D.cand)
          if(!is.finite(ll.sum.cand))next #Happens if sigma.u very small relative to proposed dispersion of children
          #Would always be rejected if likelihood was finite. So reject here.
          if(runif(1)<exp((ll.sum.cand+prior.cand)-(ll.sum+prior))){
            z2[i]=z2.cand[i]
            bvnpart[,i]=bvnpart.cand[,i]
            ll.margID=ll.margID.cand
            ll.margID1D=ll.margID1D.cand
            Cprobs=Cprobs.cand
          }
        }
        
        # Simulate new clusterIDs for z1==1 children
        # z1=0 children clusterIDs don't do anything
        for(l in z1idx){
          probs=exp(ll.margID[l,])
          probs=probs/sum(probs)
          clusterID[l]=sample(1:M2,1,prob=probs)
        }
        
        ####Now, with new clusterIDs we transition to using CDL for the remaining updates
        #Add up child counts per parent
        counts=rep(0,M2)
        for(i in 1:M2){
          if(z2[i]==1){
            counts[i]=sum(clusterID==i&z1==1)
          }
        }
      }#end unknown ID part
      
      #update counts for undetected parents
      counts[z2==0]=rpois(sum(z2==0),lambda.C)
      ll.C=dpois(counts,lambda.C,log=TRUE)
      
      # update lambda.C
      v = rnorm(1)
      lambda.C.cand = as.numeric(lambda.C + S.lambda.C*v)
      if(lambda.C.cand>0){
        ll.C.cand=dpois(counts,lambda.C.cand,log=TRUE)
        acceptance.prob = min(1, exp(sum(ll.C.cand)-sum(ll.C)))
        if (runif(1) < acceptance.prob) {
          lambda.C=lambda.C.cand
          ll.C=ll.C.cand
        }
      }else{
        acceptance.prob=0
      }
      if(iter <= proppars$n.adapt&restart==FALSE) {
        S.lambda.C = ramcmc::adapt_S(S.lambda.C, v, acceptance.prob, iter - 1)
      }
      
      #z2 update with children--CDL
      z1.cand=z1
      z2.cand=z2
      for(i in 1:M2){
        z2.cand[i]=1-z2[i]
        #z priors
        prior=dbinom(z2[i], 1, psi, log = TRUE)
        prior.cand=dbinom(z2.cand[i], 1, psi, log = TRUE)
        if(z2[i]==1){#propose to turn off if all children are augmented (not detected)
          onu=which(clusterID==i&z1==1)
          #if all on tweets are augmented, turn off z2 and all z1
          if(all(zero.guys[onu]==1)){
            z1.cand[onu]=0
            ll.y.cand[onu,]=0
            if(runif(1) < exp((sum(ll.y.cand[onu,])+prior.cand) -
                              (sum(ll.y[onu,])+prior))){
              z1[onu]=z1.cand[onu]
              z2[i] = z2.cand[i]
              ll.y[onu,]=ll.y.cand[onu,]
            }
          }#otherwise cannot turn off
        }else{#turn on
          offu=which(z1==0)
          if(length(offu)<counts[i])stop("Must augment calls more.")
          if(length(offu)==1){
            onu=offu
          }else{
            onu=sample(offu,counts[i])
          }
          #simulate new u's around parent i
          for(l in onu){
            u[l,]=c(rnorm(1,s[i,1],sigma.u), rnorm(1,s[i,2],sigma.u))
            inbox= u[l,1]< xlim[2] & u[l,1]> xlim[1] & u[l,2] < ylim[2] & u[l,2] > ylim[1]
            while(inbox==FALSE){
              u[l,]=c(rnorm(1,s[i,1],sigma.u), rnorm(1,s[i,2],sigma.u))
              inbox= u[l,1]< xlim[2] & u[l,1]> xlim[1] & u[l,2] < ylim[2] & u[l,2] > ylim[1]
            }
          }
          z1.cand=z1
          z1.cand[onu]=1
          #ll.y
          for(l in onu){#don't need u.cand,D.cand, and mu.cand. Never used until z1 turned on, will always update when doing so.
            D[l,]=sqrt((u[l,1]-X[,1])^2+(u[l,2]-X[,2])^2)
            mu[l,]=beta0+ beta1*D[l,]
            ll.y.cand[l,zeros[l,]]=pnorm( mindB,mu[l,zeros[l,]],sigma.d,log=TRUE)
            ll.y.cand[l,notzeros[l,]]=dnorm(dB.obs[l,notzeros[l,]],mu[l,notzeros[l,]],sigma.d,log=TRUE)
          }
          if(runif(1) < exp((sum(ll.y.cand[onu,])+prior.cand) - (sum(ll.y[onu,])+prior))) {
            z2[i]=z2.cand[i]
            z1[onu]=z1.cand[onu]
            ll.y[onu,]=ll.y.cand[onu,]
            clusterID[onu]=i
          }
        }
      }

      #psi update
      psi=rbeta(1,1+sum(z2),1+M2-sum(z2))

      #z1 update
      #cycle through z2=1 parents, propose to turn on and off their z1's.
      z2idx=which(z2==1)
      counts.cand=counts
      for(i in z2idx){
        for(up in proppars$z1up){
          updown=rbinom(1,1,0.5)#do we add or subtract? p=0.5 makes it symmetric. Don't change w/o proposal probs
          if(updown==0){ #turn a z1 on
            offu=which(z1==0)
            if(length(offu)==1){
              l=offu
            }else{
              l=sample(offu,1)
            }

            #simulate new u's around parent i
            #must be in state space
            u[l,]=c(rnorm(1,s[i,1],sigma.u), rnorm(1,s[i,2],sigma.u))
            inbox= u[l,1]< xlim[2] & u[l,1]> xlim[1] & u[l,2] < ylim[2] & u[l,2] > ylim[1]
            while(inbox==FALSE){
              u[l,]=c(rnorm(1,s[i,1],sigma.u), rnorm(1,s[i,2],sigma.u))
              inbox= u[l,1]< xlim[2] & u[l,1]> xlim[1] & u[l,2] < ylim[2] & u[l,2] > ylim[1]
            }

            #ll.y
            D[l,]=sqrt((u[l,1]-X[,1])^2+(u[l,2]-X[,2])^2)
            mu[l,]=beta0+ beta1*D[l,]
            ll.y.cand[l,zeros[l,]]=pnorm( mindB,mu[l,zeros[l,]],sigma.d,log=TRUE)
            ll.y.cand[l,notzeros[l,]]=dnorm(dB.obs[l,notzeros[l,]],mu[l,notzeros[l,]],sigma.d,log=TRUE)

            counts.cand[i]=counts[i]+1
            #cluster likelihood
            ll.C.cand[i]=dpois(counts.cand[i],lambda.C,log=TRUE)
            if(runif(1) < exp((ll.C.cand[i]+sum(ll.y.cand[l,])) - (ll.C[i]+sum(ll.y[l,])))){
              counts[i]=counts.cand[i]
              ll.C[i]=ll.C.cand[i]
              clusterID[l]=i
              z1[l]=1
              ll.y[l,]=ll.y.cand[l,]
            }
          }else{ #turn a z1 off
            thisu=which(clusterID==i&z1==1)
            if(length(thisu)==0)next#can't have <0 children
            if(length(thisu)==1){
              l=thisu
            }else{
              l=sample(thisu,1)
            }
            if(zero.guys[l]==0)next #can't turn z1 off if detected

            #cluster likelihood
            counts.cand[i]=counts[i]-1
            ll.C.cand[i]=dpois(counts.cand[i],lambda.C,log=TRUE)
            #ll.y
            ll.y.cand[l,]=0
            if(runif(1) < exp((ll.C.cand[i]+sum(ll.y.cand[l,])) - (ll.C[i]+sum(ll.y[l,])))){
              counts[i]=counts.cand[i]
              ll.C[i]=ll.C.cand[i]
              z1[l]=0
              ll.y[l,]=ll.y.cand[l,]
            }
          }
        }
      }

      #Need ll.u now
      z1idx=which(z1==1) #only z1=1 guys
      ll.u=rep(0,M1)
      for(l in z1idx){
        ll.u[l]=log(dnorm(u[l,1],s[clusterID[l],1],sigma.u)/
                      (pnorm(xlim[2],s[clusterID[l],1],sigma.u)-pnorm(xlim[1],s[clusterID[l],1],sigma.u)))
        ll.u[l]=ll.u[l]+log(dnorm(u[l,2],s[clusterID[l],2],sigma.u)/
                              (pnorm(ylim[2],s[clusterID[l],2],sigma.u)-pnorm(ylim[1],s[clusterID[l],2],sigma.u)))
      }
      ll.u.cand=ll.u
      if(!is.finite(sum(ll.u)))stop(paste("ll.u not finite coming out of marginal updates on iter",iter))
      
      if(IDknown==TRUE){ #use this s update if IDs known.
        #update s's - CDL version. Marginal version above slower, but better mixing.
        for(i in 1:M2){
          s.cand= cbind(rnorm(1,s[i,1],proppars$s), rnorm(1,s[i,2],proppars$s))
          inbox= s.cand[1]< xlim[2] & s.cand[1]> xlim[1] & s.cand[2] < ylim[2] & s.cand[2] > ylim[1]
          if(inbox){
            thisu=which(clusterID==i&z1==1)
            if(length(thisu)>0){
              ll.u.cand[thisu]=log(dnorm(u[thisu,1],s.cand[1],sigma.u)/
                                     (pnorm(xlim[2],s.cand[1],sigma.u)-pnorm(xlim[1],s.cand[1],sigma.u)))
              ll.u.cand[thisu]=ll.u.cand[thisu]+log(dnorm(u[thisu,2],s.cand[2],sigma.u)/
                                                      (pnorm(ylim[2],s.cand[2],sigma.u)-pnorm(ylim[1],s.cand[2],sigma.u)))
              if(!is.finite(sum(ll.u.cand)))stop(paste("ll.u.cand not finite in known ID s update on iter",iter))
              if(runif(1)<exp(sum(ll.u.cand[thisu])-sum(ll.u[thisu]))){
                s[i,]=s.cand
                ll.u[thisu]=ll.u.cand[thisu]
              }
            }else{#always accept. 0 children so can live anywhere
              s[i,]=s.cand
            }
          }
        }
      }

      #update u's. only z1==1
      z1idx=which(z1==1)
      for(l in z1idx){
        u.cand=c(rnorm(1,u[l,1],proppars$u),rnorm(1,u[l,2],proppars$u))
        inbox= u.cand[1]< xlim[2] & u.cand[1]> xlim[1] & u.cand[2] < ylim[2] & u.cand[2] > ylim[1]
        if(inbox){
          dtmp=sqrt((u.cand[1]-X[,1])^2+(u.cand[2]-X[,2])^2)
          mu.cand[l,]= beta0+beta1*dtmp
          ll.y.cand[l,zeros[l,]]=pnorm(mindB,mu.cand[l,zeros[l,]],sigma.d,log=TRUE)
          ll.y.cand[l,notzeros[l,]]=dnorm(dB.obs[l,notzeros[l,]],mu.cand[l,notzeros[l,]],
                                          sigma.d,log=TRUE)
          ll.u.cand[l]=log(dnorm(u.cand[1],s[clusterID[l],1],sigma.u)/
                             (pnorm(xlim[2],s[clusterID[l],1],sigma.u)-pnorm(xlim[1],s[clusterID[l],1],sigma.u)))
          ll.u.cand[l]=ll.u.cand[l]+log(dnorm(u.cand[2],s[clusterID[l],2],sigma.u)/
                                          (pnorm(ylim[2],s[clusterID[l],2],sigma.u)-pnorm(ylim[1],s[clusterID[l],2],sigma.u)))
          if(!is.finite(ll.u.cand[l]))stop(paste("ll.u.cand not finite in u update on iter",iter))
          if(runif(1)<exp((sum(ll.y.cand[l,])+ll.u.cand[l])-(sum(ll.y[l,])+ll.u[l]))){
            D[l,]=dtmp
            mu[l,]=mu.cand[l,]
            u[l,]=u.cand
            ll.y[l,]=ll.y.cand[l,]
            ll.u[l]=ll.u.cand[l]
          }
        }
      }
      
      # update sigma.u
      z1idx=which(z1==1) #only z1=1 guys
      sigma.u.cand=rnorm(1,sigma.u, proppars$sigma.u)
      if(sigma.u.cand>0){
        sprime=s[clusterID[z1idx],] #only z1==1 guys
        ll.u.cand=log(dnorm(u[z1idx,1],sprime[,1],sigma.u.cand)/
                        (pnorm(xlim[2],sprime[,1],sigma.u.cand)-pnorm(xlim[1],sprime[,1],sigma.u.cand)))
        ll.u.cand=ll.u.cand+log(dnorm(u[z1idx,2],sprime[,2],sigma.u.cand)/
                                  (pnorm(ylim[2],sprime[,2],sigma.u.cand)-pnorm(ylim[1],sprime[,2],sigma.u.cand)))
        if(!is.finite(sum(ll.u.cand)))stop(paste("ll.u.cand not finite in sigma.u update on iter",iter))
        if(runif(1)<exp(sum(ll.u.cand)-sum(ll.u))){
          sigma.u=sigma.u.cand
          ll.u=ll.u.cand
        }
      }
      
      if(plotLatent){
        cex=1
        if(iter%%100==0){
          ncluster=sum(z2)
          nheard=length(table(clusterID[zero.guys==0]))
          par(mar=c(8.1, 4.1, 4.1, 2.1), xpd=TRUE)
          plot(s[z2==1,],xlim=xlim,ylim=ylim,pch=16,
               main=paste("N (total) = ", ncluster, ", n (detected) = ", nheard),
               xlab="X",ylab="Y",cex=cex)
          points(u[z1==1&zero.guys==0,],col="#332288",pch=16,cex=cex)
          points(u[z1==1&zero.guys==1,],col="#6699CC",pch=16,cex=cex)
          for(i in 1:M1){
            if(z1[i]==1){
              lines(x=c(u[i,1],s[clusterID[i],1]),y=c(u[i,2],s[clusterID[i],2]))
            }
          }
          points(X,pch=4,cex=cex)
          points(s[z2==1,],col="#F0E442",pch=16,cex=cex)
          legend("bottomleft", inset=c(0,-0.3), legend=c("Detected","Undetected"), pch=c(16,16),
                 col=c("#332288","#6699CC"),title="Localized Calls",cex=0.85)
          legend("bottomright", inset=c(-0.05,-0.3), legend=c("Individual Activity Center","Bioacoustic Detector","Individual Linkage"), pch=c(16,4,NA),
                 col=c("#F0E442","black","black"),lty=c(NA,NA,1),cex=0.85)
          print(c(c("sigma,lambda.C= "),c(sigma.u,lambda.C)))
          print(c("n=",nheard))
        }
      }
      #store output
      if(iter>nburn&iter%%nthin==0){
        out[iteridx,]= c(beta0, beta1, sigma.d,sigma.u,lambda.C,psi, sum(z1),
                          length(table(clusterID[zero.guys==0])),sum(z2))
        iteridx=iteridx+1
      }
      if(storeLatent){
        if(iter>nburn&iter%%nthin2==0){
          IDout[iteridx2,]= clusterID
          uout[iteridx2,,]= u
          sout[iteridx2,,]= s
          z1out[iteridx2,]= z1
          z2out[iteridx2,]= z2
          iteridx2=iteridx2+1
        }
      }
    }
    if(storeLatent){
      out2=list(out=out, uout=uout,sout=sout,z1out=z1out,z2out=z2out,IDout=IDout,s.up.warn=s.up.warn)
    }else{ 
      out2=list(out=out,s.up.warn=s.up.warn)
    }
    if(savestate){#Allows us to restart the chain from final states
      states=list()
      states$parms=c(beta0, beta1, sigma.d,sigma.u,lambda.C,psi, sum(z1),
                     length(table(clusterID[zero.guys==0])),sum(z2))
      states$dB.obs=dB.obs
      states$s=s
      states$u=u
      states$z1=z1
      states$z2=z2
      states$counts=counts
      states$clusterID=clusterID
      states$tune=list(S.beta=S.beta,S.sigma.d=S.sigma.d,S.lambda.C=S.lambda.C)
      out2$states=states
    }
    return(out2)
  }





