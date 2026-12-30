# Shared tile geometry and positive-trap list from SCR-Estimation-Methods.
# Acoustic radii are in map units, so every geometric multiplier is one.
positive.traps <- function(y){
  #Store positive trap IDs separately so trimming never drops detections.
  n.pos <- rowSums(y>0)
  detected <- matrix(0,nrow(y),max(2,1+max(n.pos)))
  detected[,1] <- n.pos
  for(i in which(n.pos>0)){
    detected[i,2:(n.pos[i]+1)] <- which(y[i,]>0)
  }
  detected
}

make.tile.index <- function(X,xlim,ylim,cuts,sigma.ref,tile.width=NULL,sigma.cap=NULL){
  J <- nrow(X)
  if(!is.numeric(cuts) || length(cuts)!=J || any(!is.finite(cuts)) || any(cuts<0))
    stop("Supply one finite nonnegative multiplier per trap.")
  if(is.null(tile.width)){
    tile.width <- sigma.ref
  }
  if(is.null(sigma.cap)){
    sigma.cap <- 3*sigma.ref
  }
  for(value in list(sigma.ref,tile.width,sigma.cap)){
    if(!is.numeric(value) || length(value)!=1 || !is.finite(value) || value<=0)
      stop("Use positive finite values for sigma.ref, tile.width and sigma.cap.")
  }
  if(!J || ncol(X)!=2 || any(!is.finite(X))) stop("Supply finite trap coordinates.")
  if(length(xlim)!=2 || length(ylim)!=2 || any(!is.finite(c(xlim,ylim))) ||
     diff(xlim)<0 || diff(ylim)<0) stop("Invalid tile extent.")

  #A negative squared radius signals a full distance scan. Pad short vectors for NIMBLE.
  ids <- c(1,1)
  meta <- c(xlim[1],ylim[1],tile.width,1,1,-1,max(cuts),0,0,0)
  nx <- max(1,ceiling(diff(xlim)/tile.width))
  ny <- max(1,ceiling(diff(ylim)/tile.width))
  if(max(cuts)>0 && nx*ny<=1e6 && nx*ny*J<=2e7){
    cap2 <- (max(cuts)*sigma.cap)^2
    lists <- bounds <- vector("list",nx*ny)
    #Round tile bounds outward, including when coordinates have a large offset.
    pad <- 16*.Machine$double.eps*max(abs(c(xlim,ylim,X,tile.width)))
    for(k in seq_len(nx*ny)){
      left <- xlim[1]+((k-1)%%nx)*tile.width
      bottom <- ylim[1]+((k-1)%/%nx)*tile.width
      dx <- pmax(0,left-pad-X[,1],X[,1]-(left+tile.width+pad))
      dy <- pmax(0,bottom-pad-X[,2],X[,2]-(bottom+tile.width+pad))
      lower <- dx^2+dy^2
      take <- which(lower<=cap2)
      ord <- take[order(lower[take],take)]
      lists[[k]] <- ord
      bounds[[k]] <- lower[ord]
    }
    ids <- c(as.numeric(unlist(lists,use.names=FALSE)),1,1)
    #Seven settings, cumulative list lengths starting at zero, then squared lower bounds.
    meta <- c(xlim[1],ylim[1],tile.width,nx,ny,cap2,max(cuts),0,cumsum(lengths(lists)),
              unlist(bounds,use.names=FALSE))
  }
  list(trap.cut=c(cuts,0),trap.order=ids,tile.info=meta,n.links=length(ids),n.bounds=length(meta))
}

# Pack offsets, recorder IDs and squared lower bounds for the one-vector
# interface. Negative width distinguishes tiles from fixed bins and rows.
pack.tile.index <- function(index){
  meta <- index$tile.info
  n <- meta[4]*meta[5]
  offsets <- meta[8:(8+n)]
  links <- seq_len(offsets[n+1])
  c(meta[1:2],-meta[3],meta[4:6],8+n+offsets,
    index$trap.order[links],meta[8+n+links])
}

#Initializers can build the index in base R before NIMBLE is loaded.
makeTrapTile <- function(){
  nimbleFunction(
    run=function(s=double(1),limit=double(0),meta=double(1)){
      returnType(double(0))
      #A zero tile means scan all distances, still applying the requested cutoff.
      if(limit>meta[6]){
        return(0.0)
      }
      ix <- floor((s[1]-meta[1])/meta[3])
      iy <- floor((s[2]-meta[2])/meta[3])
      if(ix<0 | iy<0 | ix>=meta[4] | iy>=meta[5]){
        return(0.0)
      }
      return(1+ix+meta[4]*iy)
    }
  )
}

makeLastTrap <- function(){
  nimbleFunction(
    run=function(tile=double(0),limit=double(0),meta=double(1)){
      returnType(double(0))
      first <- meta[7+tile]+1
      last <- meta[8+tile]
      offset <- 8+meta[4]*meta[5]
      #Find the last possible trap without copying the list. Empty if last<first.
      lo <- first
      while(lo<=last){
        mid <- floor((lo+last)/2)
        if(meta[offset+mid]<=limit){
          lo <- mid+1
        }else{
          last <- mid-1
        }
      }
      return(last)
    }
  )
}
