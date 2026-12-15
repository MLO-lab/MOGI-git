#' Gibbs sampling for pathway-informed group factor analysis
#'
#' \code{mogi} returns posterior samples of a group factor analysis model.
#'
#' MOGI allows factor analysis of multiple omics layers. Factors are informed by
#' pathways, which can be passed as a GMT file. Missing values (NAs) are
#' inherently supported. They will not affect model parameters, but can be
#' predicted using \code{\link{reconstruction}} based on observed values.
#'
#' If features are not standardized, preprocessing with
#' \code{\link{normalizeData}} is recommended.
#'
#' @param object A pre-initialized MOFA2 object created using
#' \code{\link[MOFA2]{create_mofa}}. This object serves as the structural
#' backbone for the MOGI model and is used to integrate with MOFA2 utilities
#' for downstream analysis and visualization.
#'
#' Before running \code{mogi}, the user should prepare a raw MOFA2 object,
#' for example:
#' \preformatted{
#' MOFAobject <- MOFA2::create_mofa(lapply(data_norm$train, t))
#' samples_metadata(MOFAobject) <- morphology
#' }
#'
#' @param Y Data sources: list of matrices where Y[[m]] is N x D_m numeric matrix
#' @param opts List of model options; see \code{\link{getDefaultOpts}}
#' @param filename File path to save sampling chain every 100 iterations (default "")
#'
#' @return A list containing posterior samples and model outputs:
#' \describe{
#'  \item{W}{Loading matrix (final posterior sample), D × K matrix.}
#'  \item{X}{Latent variables (final posterior sample), N × K matrix.}
#'  \item{Z}{Spike-and-slab indicators (final posterior sample), D × K matrix.}
#'  \item{r}{Inclusion probabilities for Z (final sample).}
#'  \item{rz}{Spike-and-slab probabilities for latent variables X (final sample).}
#'  \item{tau}{Noise precision parameters (final sample), vector of length D.}
#'  \item{alpha}{Precision of loading weights W (final sample), D × K matrix.}
#'  \item{beta}{Precision of latent variables X (final sample), N × K matrix.}
#'  \item{groups}{List mapping features to data sources.}
#'  \item{D}{Vector of data dimensionalities for each omics layer.}
#'  \item{K}{Number of inferred components.}
#'  \item{cost}{Log-likelihood values across posterior samples.}
#'  \item{aic}{Akaike Information Criterion across posterior samples.}
#'  \item{posterior}{Full posterior samples of selected parameters.}
#'  \item{W_mean}{Posterior mean of loading matrix W.}
#'  \item{X_mean}{Posterior mean of latent variables X.}
#'  \item{MOFAobject}{Original model object used for inference (if provided).}
#'  \item{opts}{Model options used for inference.}
#'  \item{conv}{Convergence diagnostic (Geweke-based). Values > 0.05 indicate poor convergence.}
#'  \item{time}{CPU time used for sampling (in seconds).}
#'  \item{data_norm}{Normalized input data used in inference.}
#'}
#' @examples
#' X <- matrix(rnorm(20*3),20,3)
#' W <- matrix(rnorm(30*3),30,3)
#' Y <- tcrossprod(X,W) + matrix(rnorm(20*30),20,30)
#' res <- mogi(list(Y[,1:10],Y[,11:30]), opts=getDefaultOpts())
#'
#' @export
mogi <- function(object=NULL,Y, opts, filename="") {
  data_norm=Y
  projection=NULL #not supported
  K=NULL # init K
  if(file.exists(filename)) {
    print("Part of the sampling done already.")
    load(filename)
    print(paste("Continuing from iteration",iter))
    ptm <- proc.time()[1] - time #Starting time - time used so far

  } else {
    ptm <- proc.time()[1] #timing
    is_binary=unlist(lapply(Y, function(x) {
      all(na.omit(x) %in% c(0, 1))
    }))


    ## Initialization
    init <- initializeParameters(Y=Y,opts=opts,K=K,projection=projection)
    bin_ind=which(is_binary)
    bin_Y=list()
    if(!opts$bernoulli)
      bin_ind=c()

    if(length(bin_ind)>0)
    {
      V=length(init$Y)
      for(v in 1:V){
        gr=init$gr[[v]]
        Y=init$Y[[v]]
        W=init$W[[v]]
        X=init$X[[v]]
        grBin=gr[bin_ind]
        Yup=list()
        sepY=lapply(gr,function(g) return(Y[,g]))
        sepW=lapply(gr,function(g) return(W[g,]))

        binY=sepY[is_binary]
        binW=sepW[is_binary]

        for(g in names(gr))
        {
          if(g %in% names(binY))
            Yup[[g]]=calculate_sudoY(Y = binY[[g]],W = binW[[g]],X = X)
          else
            Yup[[g]]=sepY[[g]]
        }
        Yup=do.call(cbind,Yup)
        init$Y[[v]]=Yup
      }
    }

    for(param in init$unlist) { #Unlist the initialized model parameters (to be sampled)
      eval(parse(text=paste0(param," <- init$",param)))
      eval(parse(text=paste0("init$",param," <- NULL")))
    }
    gc()
    V <- length(Y) #Number of data modes
    ov <- V:1 #Indicator for the other data mode
    gr <- init$gr #Indicators pointing which features belong to which data views
    M <- sapply(gr, length) #Number of data views/sources in each mode
    N <- sapply(Y, nrow) #Number of samples per mode
    D <- sapply(Y, ncol) #Number of features per mode
    opts$K <- opts$initK <- init$K
    opts$termsKeep = opts$termNames
    opts$missingValues <- init$missingValues
    opts$projection.fixed <- init$projection.fixed

    posterior <- NULL
    iter <- 1
  }

  ##
  ## The main loop - Gibbs updates
  ##
  for(iter in iter:opts$iter.max) {
    if (!opts$projection.fixed) {
      ##
      ## Sample the projections W
      ##
      for(v in 1:V) {
        # if(length(bin_ind)>0)
        # {
        #   if(iter>1){
        #     Y[[v]]=updateY(sepY = sepY,listW = listW[[v]],listX = listX[[v]],gr = gr[[v]],is_binary=is_binary)
        #   }
        # }
        tmpY <- Y[[v]]
        if(V==2) {
          stop("Only paired data supported (shared dimension in number of samnples)")
        }
        groups <- if(opts$spikeW=="group") gr[[v]] else NULL #Group sparsity or not
        up <- updateSpikeAndSlab(Y=tmpY, A=W[[v]], Z=Z[[v]], mode=2, B=X[[v]], BB=XX[[v]], alpha=alpha[[v]],
                                 r=r[[v]], tau=tau[[v]], gr=groups, na.inds=list(V=init$na[[v]],Y=init$na$Y[[v]]),
                                 opts=opts, updateSpike=iter>opts$sampleZ,bin_ind=bin_ind)
        #W[[v]] <- up$A
        listW=list()
        listW[[v]]=up$listA
        W[[v]] <- listW[[v]][[1]]
        Z[[v]] <- up$Z
      }
    }

    ## Check if components can be removed.
    # If Gibbs samples are going to be saved, components are dropped only during the burn-in.
    # If the projection has been given as an argument (e.g. for prediction), components will not be dropped.
    if ((iter<=opts$iter.burnin | opts$iter.saved==0) & !opts$projection.fixed) {
      for(v in 1:V) {
        keep <- which(colSums(Z[[v]])!=0 & colSums(abs(X[[v]]))>0)
        if(length(keep)==0) {
          print(paste0("All components shut down (mode ",v,"), returning a NULL model."))
          return(list())
        }
        if(length(keep)!=opts$K[v]) { #Prune out the shut down components
          opts$K[v] <- length(keep)
          for(param in c("X","W","Z","alpha","beta","r","rz")) {
            eval(parse(text=paste0(param,"[[v]] <- ",param,"[[v]][,keep,drop=FALSE]")))
          }
          opts$termsKeep = opts$termsKeep[keep]
        }
        mm <- ""; if(V==2) mm <- paste0(" (mode ",v,")")
        if(iter==opts$iter.burnin & opts$K[v] <= opts$initK[v]*.4 & opts$initK[v]>10)
          warning(paste0("Over 60% of the initial components shut down",mm,". Excessive amount of
  initial components may result in a bad initialization for the model parameters.
  Rerun the model with K=",length(keep)+5,"."))
      }
    }


    for(v in 1:V) {
      if(iter>opts$sampleZ & !opts$projection.fixed){
        ## sample r (the probability of slab)
        r[[v]] <- updateBernoulli(r[[v]], Z[[v]], gr[[v]], opts)
      }

      ##
      ## Sample the latent variables X
      ##
      if(iter>opts$sampleZ & !opts$normalLatents) {
        # Spike-and-slab prior for X (biclustering)
        if(!exists(listX[[v]])){
          listX=list()
          listX[[v]]=X[[v]]
        }
        if(length(bin_ind)>0 && iter==1)
        {
          Y[[v]] <- updateY(sepY,listW=listW[[v]],listX=listX[[v]],gr[[v]],is_binary=is_binary)
        }
        tmpY=Y[[v]]
        if(V==2) { #Substract the components of the other mode from the shared data view
          tmpY[,gr[[v]][[1]]] <- tmpY[,gr[[v]][[1]]] -
            t(tcrossprod(X[[ov[v]]],W[[ov[v]]][gr[[ov[v]]][[1]],]))
        }
        up <- updateSpikeAndSlab(Y=tmpY, A=X[[v]], Z=NULL, mode=1, B=W[[v]], BB=crossprod(W[[v]]*sqrt(tau[[v]])),
                                 alpha=beta[[v]], r=rz[[v]], tau=tau[[v]], gr=NULL, na.inds=list(V=init$na[[v]], Y=init$na$Y[[v]]),
                                 opts=opts, updateSpike=iter>opts$sampleZ,bin_ind=bin_ind)
        listX=list()
        listX[[v]] <- up$listA
        X[[v]] <- listX[[v]][[1]]



        if (!opts$projection.fixed) {
          ## sample rz (the probability of slab)
          for(k in 1:opts$K[v])
            rz[[v]][,k] <- (sum(up$Z[,k])+opts$prior.betaX[1])/(N[v]+sum(opts$prior.betaX))
        }

      } else {
        #Normal prior for X
        if (!exists("listX")) {
          listX=list()
          listX[[v]]=X[[v]]
        }
        if(length(bin_ind)>0 && iter ==1)
        {
          Y[[v]]=updateY(sepY=sepY,listW=listW[[v]] ,listX=listX[[v]],gr[[v]],is_binary)
        }
        tmpY <- Y[[v]]
        if(V==2) {
          tmpY[,gr[[v]][[1]]] <- tmpY[,gr[[v]][[1]]] - t(tcrossprod(X[[ov[v]]],W[[ov[v]]][gr[[ov[v]]][[1]],]))
        }
        listX<- list()
        listX[[v]] <- updateNormal(Y=tmpY, W=W[[v]], tau=tau[[v]],
                                   na.inds=list(V=init$na[[v]], Y=init$na$Y[[v]], Nlist=init$na$Nlist[[v]]), opts=opts,bin_ind=bin_ind)
        X[[v]]=listX[[v]][[1]]


      }
      XX[[v]] <- crossprod(X[[v]])


      ##
      ## Update alpha and beta, the ARD parameters
      ##
      if(!opts$normalLatents) {
        # Spike-and-slab prior for X, including normal precision beta (ARD)
        groups <- if(opts$ARDLatent=="shared") list(1:N[v]) else as.list(1:N[v])
        beta[[v]] <- updateGamma(alpha=beta[[v]], A=X[[v]],Z=(X[[v]]!=0)*1,alpha_0=init$prior.alpha_0X[v],
                                 beta_0=init$prior.beta_0X[[v]],gr=groups)

      }
      if (!opts$projection.fixed) {
        groups <- if(opts$ARDW=="shared") list(1:D[v]) else if(opts$ARDW=="grouped") gr[[v]] else as.list(1:D[v])
        alpha[[v]] <- updateGamma(alpha=alpha[[v]], A=W[[v]],Z=Z[[v]],alpha_0=init$alpha_0[[v]],beta_0=init$beta_0[[v]],gr=groups)


        ##
        ## Update tau, the noise precisions
        ##
        if(length(bin_ind)>0 && iter==1)
        {
          Y[[v]]=updateY(sepY,listW = listW[[v]], listX = listX[[v]],gr=gr[[v]],is_binary)
        }
        tmpY=Y[[v]]
        tmp <- updateTau(tau=tau[[v]], Y=tmpY, X=X[[v]], W=W[[v]], a_tau=init$a_tau, b_tau=b_tau[[v]],
                         alpha_0t=init$alpha_0t[[v]], beta_0t=init$beta_0t[[v]], gr=gr[[v]],
                         na.inds=init$na[[v]], opts, V=V, v=v, iter=iter)
        tau[[v]] <- tmp$tau
        b_tau[[v]] <- tmp$b_tau

        # Calculate the likelihood.
        cost[iter] <- cost[iter] + N[v]*sum(log(tau[[v]][tmp$id]))/2 -
          crossprod(b_tau[[v]][tmp$id],tau[[v]][tmp$id])
      }

    } #Loop over v (data collections) ends

    #Update tau for the paired view (pairing in two modes)
    if(!opts$projection.fixed & V==2) {
      XW <- tcrossprod(X[[1]],W[[1]][gr[[1]][[1]],]) + t(tcrossprod(X[[2]],W[[2]][gr[[2]][[1]],]))
      if(opts$missingValues && length(init$na[[3]])) {
        XW <- Y[[1]][,gr[[1]][[1]]] - XW
        XW[init$na[[3]]] <- 0
        b_tau[[1]][gr[[1]][[1]]] <- colSums(XW[,gr[[1]][[1]]]^2)/2
      } else {
        b_tau[[1]][gr[[v]][[1]]] <- colSums((Y[[1]][,gr[[1]][[1]]]-XW)^2)/2
      }

      if(opts$tauGrouped){
        tau[[1]][gr[[1]][[1]]] <- rgamma(1, shape=init$alpha_0t[[1]][1],
                                         rate=init$beta_0t[[1]][1] + sum(b_tau[[1]][gr[[1]][[1]]]))
        tau[[2]][gr[[2]][[1]]] <- tau[[1]][gr[[1]][[1]][1]]
      }else{
        stop("Tau needs to be grouped: otherwise the noise prior for the shared view is ill-defined")
      }
      cost[iter] <- cost[iter] + N[1]*sum(log(tau[[1]][gr[[1]][[1]]]))/2 -
        crossprod(b_tau[[1]][gr[[1]][[1]]],tau[[1]][gr[[1]][[1]]])
    }
    aic[iter] <- 2*cost[iter] #Akaike information criterion
    for(v in 1:V) aic[iter] <- aic[iter] - (D[v]*(opts$K[v]+1)-opts$K[v]*(opts$K[v]-1)/2)*2


    if(filename != "" & iter%%100==0) { #Every 100 iterations, save the sampling
      time <- proc.time()[1]-ptm
      save(list=ls(),file=filename)
      if(opts$verbose>0)
        print(paste0("Iter ", iter, ", saved chain to '",filename,"'"))
    }

    # Calculate likelihood of observed views
    if(opts$projection.fixed) {
      for(v in 1:V) {
        tautmp <- ( init$Yconst[[v]] + rowSums((W[[v]]%*%XX[[v]])*W[[v]]) -
                      2*rowSums(crossprod(Y[[v]],X[[v]])*W[[v]]) )/2
        for(m in which(opts$prediction[[v]]==F)) {
          cost[iter] <- cost[iter] + N[v]*sum(log(tautmp[gr[[v]][[m]]]))/2 -
            crossprod(b_tau[[v]][gr[[v]][[m]]],tautmp[gr[[v]][[m]]])
        }
      }
    }

    ##
    ## Prediction and collection of Gibbs samples
    ##
    for(v in 1:V) {
      if (any(opts$prediction[[v]])) { ## Prediction
        if (iter%%10==0 & opts$verbose>1)
          print(paste0("Predicting: ",iter,"/",opts$iter.max))
        if (iter>opts$iter.burnin & ((iter-opts$iter.burnin)%%init$mod.saved)==0) {
          init$i.pred <- init$i.pred+1/V
          for (m in which(opts$prediction[[v]])) # Go through the views that will be predicted.
            prediction[[v]][[m]] <- prediction[[v]][[m]] + tcrossprod(X[[v]], W[[v]][gr[[v]][[m]],])
        }

      } else if(!any(unlist(opts$prediction))) {
        if (((iter%%10==0 & opts$verbose>1) | (iter%%100==0 & opts$verbose>0)) & v==1) {
          print(paste0("Learning: ",iter,"/",opts$iter.max," - K=",paste0(opts$K,collapse=",")," - ",Sys.time()))
        }
        ## Collection of Gibbs samples
        if (opts$iter.saved>0 && iter>opts$iter.burnin && ((iter-opts$iter.burnin)%%init$mod.saved)==0) {
          if (iter-opts$iter.burnin==init$mod.saved) { # Initialize the list containing saved Gibbs samples.
            if(v==1) posterior <- NULL
            posterior <- initializePosterior(posterior=posterior,Y=Y[[v]],V=V,v=v,N=N[v],D=D[v],M=M[v],S=init$S,opts=opts)
            if(v==1) {gr.start <- list()}
            gr.start[[v]] = vector(mode="integer", length=length(gr[[v]]))
            for (m in 1:length(gr[[v]])) { # Find the first index of each view.
              gr.start[[v]][m] = gr[[v]][[m]][1]
            }
          }

          s <- (iter-opts$iter.burnin)/init$mod.saved
          if (!opts$projection.fixed) {
            if (opts$save.posterior$W | (opts$convergenceCheck && s%in%c(init$psStart,init$psEnd)))
              posterior$W[[v]][s,,] <- W[[v]]
            posterior$tau[[v]][s,] <- tau[[v]]
            posterior$rz[[v]][s,] <- rz[[v]][1,] #rz is identical for all samples
            posterior$r[[v]][s,,] <- r[[v]][gr.start[[v]],]
            #r is identical for all variables within a view. Thus, save only these.
            posterior$beta[[v]][s,,] <- beta[[v]]
          }
          if (opts$save.posterior$X | (opts$convergenceCheck && s%in%c(init$psStart,init$psEnd)))
            posterior$X[[v]][s,,] <- X[[v]]
        }
      }
    }
  } ## Gibbs sampling done

  if(opts$convergenceCheck && opts$iter.saved>=8 && !opts$projection.fixed) {
    #Estimate the convergence of the data reconstruction, based on the Geweke diagnostic
    conv <- checkConvergence(posterior=posterior, V=V, N=N, D=D, start=init$psStart,
                             end=init$psEnd, opts=opts)
    if(!opts$save.posterior$X)
      posterior$X[[v]] <- NULL
    if(!opts$save.posterior$W)
      posterior$W[[v]] <- NULL
    gc()

  } else {
    conv <- NA
  }

  if(filename!="" & opts$iter.max>=10)
    file.remove(filename) #No need for temporary storage any more


  if(opts$projection.fixed) {
    for(v in 1:V) {
      if(any(opts$prediction[[v]])) {
        for (m in which(opts$prediction[[v]])) # Go through the views that will be predicted.
          prediction[[v]][[m]] <- prediction[[v]][[m]]/init$i.pred
        prediction[[v]]$cost <- cost
      }
    }
    return(prediction)

  } else {
    for(v in 1:V) {
      d1 <- unlist(lapply(gr[[v]],function(x){x[1]}))
      if(opts$ARDW=="grouped")
        alpha[[v]] <- alpha[[v]][d1,]
      if(opts$spikeW=="group")
        Z[[v]] <- Z[[v]][d1,]
    }
    for(v in 1:V) {
      rownames(X[[v]]) <- rownames(Y[[v]])
      rownames(W[[v]]) <- colnames(Y[[v]])
    }
    if(V==1) { #List not needed for one set of data sources (paired in one mode)
      params <- c("W","X","Z","r","rz","tau","alpha","beta","gr")
      if(!is.null(posterior)) params <- c(params, paste0("posterior$",names(posterior)))
      for(param in params)
        eval(parse(text=paste0(param," <- ",param,"[[1]]")))
      D <- D[1]; opts$K <- opts$K[1]

    }

    time <- proc.time()[1] - ptm

    X_mean=matrix(0,nrow = nrow(X),ncol = ncol(X))
    W_mean=matrix(0,nrow = nrow(W),ncol = ncol(W))

    rownames(X_mean)=rownames(X)
    rownames(W_mean)=rownames(W)
    colnames(X_mean)=opts$termsKeep
    colnames(W_mean)=opts$termsKeep
    if(is.null(posterior)==F){
      ps <- nrow(posterior$X)
      for(p in 1:ps) {
        X_mean <- X_mean + posterior$X[p,,]/ps
        W_mean <- W_mean + posterior$W[p,,]/ps
        # X <- model$X
        # W <- model$W
      }
    }else{
      W_mean = W
      X_mean = X
    }

    Wlist=lapply(gr,function(g) return(W_mean[g,]))
    if (!is.null(object)) {

      views <- names(object@data)

      names(Wlist) <- views

      object@expectations$Z <- list()

      object@expectations$Z[["group1"]] <- as.matrix(X_mean)

      object@expectations$W <- Wlist

      object@dimensions[["K"]] <- opts$K
    }

    return(list(W=W, X=X, Z=Z, r=r, rz=rz, tau=tau, alpha=alpha, beta=beta, groups=gr, D=D,
                K=opts$K, cost=cost, aic=aic, posterior=posterior, W_mean=W_mean,X_mean=X_mean,MOFAobject=object, opts=opts, conv=conv, time=time, data_norm=data_norm))
  }
}


## An internal function for updating the bernoulli spike and slab variable
# A is the factorization parameter being updated, and B the one fixed
updateSpikeAndSlab <- function(Y,A,Z,mode,B,BB,alpha,r,tau,gr,na.inds,opts,V,updateSpike,bin_ind) {
  if(length(bin_ind)>0)
    numA=10
  else{
    numA=1
  }
  BBdiag <- diag(BB)
  diag(BB) <- 0
  if(opts$missingValues) {
    xx <- B^2
    if(mode==1) xx <- xx*tau
  }

  tt <- if(mode==1) 1 else if(mode==2) tau

  Alist=replicate(numA, A, simplify = FALSE)

  for(k in 1:ncol(A)) {
    if(opts$missingValues) {
      if(opts$imputation=="Bayesian") { #||x||^2, based on observations only
        BBdiag <- apply(na.inds$Y, mode, function(y) sum(xx[,k]*y))
        lambda <- tt*BBdiag + alpha[,k]
      } else if(opts$imputation=="conservative") {
        lambda <- tt*BBdiag[k] + alpha[,k]
      } else {
        stop("Ill-defined option 'imputation'")
      }
      if(mode==1) ss <- tcrossprod(A[,-k],B[,-k])
      if(mode==2) ss <- tcrossprod(B[,-k],A[,-k])
      tmp <- Y-ss
      tmp[na.inds$V] <- 0 #YX based on observations only
      if(mode==1) mu <- tmp%*%(B[,k]*tau)/lambda
      if(mode==2) mu <- tau/lambda*c(crossprod(tmp,B[,k]))
    } else {
      lambda <- tt*BBdiag[k] + alpha[,k]
      if(mode==1) mu <- (Y%*%(B[,k]*tau) - A%*%BB[k,])/lambda
      if(mode==2) mu <- tau/lambda*c(crossprod(Y,B[,k]) - A%*%BB[k,])
    }
    for(i in 1:numA){
      #A[,k] <- mu + rnorm(nrow(A))*lambda^(-0.5)
      Alist[[i]][,k] <- mu + rnorm(nrow(A))*lambda^(-0.5)
    }
    #A[,k] <- mu + rnorm(nrow(A))*lambda^(-0.5)

    ##
    ## Updating the spike and slab prior, parameter Z (H in publications)
    ##
    if(updateSpike) {
      if(is.null(Z)) Z <- matrix(NA, nrow(A), ncol(A))
      if(is.null(gr)) {
        zone <- 0.5*( log(alpha[,k]) - log(lambda) + lambda*mu^2) +
          log(r[,k]) - log(1-r[,k])
        zone <- 1/(1+exp(-zone))
        zone <- as.double(runif(nrow(Z)) < zone)
        Z[,k] <- zone
      } else {
        zone <- 0.5*(log(alpha[,k])-log(lambda) + lambda*mu^2)
        for(m in 1:length(gr)) {
          logpr <- sum(zone[gr[[m]]]) + log(r[gr[[m]][1],k]) -
            log( 1-r[gr[[m]][1],k] )
          logpr <- 1/(1+exp(-logpr))
          Z[gr[[m]],k] <- as.double(runif(1)<logpr)
        }
      }
    }
    for(i in 1:numA){
      Alist[[i]][,k]=Alist[[i]][,k]*Z[,k]
    }
    #A[,k] <- A[,k]*Z[,k]
  }

  return(list(listA=Alist,Z=Z))
}


## An internal function for updating normally distributed X
updateNormal <- function(Y, W, tau, na.inds, opts,bin_ind) {
  if(length(bin_ind)>0)
    numX=10
  else{
    numX=1
  }
  N <- nrow(Y)
  K <- ncol(W)
  id <- rep(1,K)

  covZ <- diag(1,K) + crossprod(W*sqrt(tau))
  eS <- eigen(covZ)
  tmp <- eS$vectors*outer(id,1/sqrt(eS$values))
  covZ <- tcrossprod(tmp)

  if(opts$missingValues) {
    Y[na.inds$V] <- 0
    X <- Y%*%(W*tau)
    Xlist <- replicate(numX, X, simplify = FALSE)
    if(opts$imputation=="Bayesian") {
      #Missing values cause each sample to have a different covariance matrix
      #NOTE/TODO: Sampling components independently would be faster, but converge slower
      nn <- na.inds$Nlist #Samples ordered to avoid duplicate covX computations
      compcovX <- TRUE
      for(i in 1:N) {
        if(all(na.inds$Y[nn[i],]==1)) { #All features observed for this sample
          for(j in 1:numX){
            Xlist[[j]][nn[i],] <- Xlist[[j]][nn[i],,drop=F]%*%covZ + matrix(rnorm(K),1,K)%*%tmp
          }
          #X[nn[i],] <- X[nn[i],,drop=F]%*%covZ + matrix(rnorm(K),1,K)%*%tmp
        } else {
          if(i>1) { #If different features observed, compute a new inverse (covX)
            if(any(na.inds$Y[nn[i],]!=na.inds$Y[nn[i-1],])) compcovX <- TRUE
            else compcovX <- FALSE
          }
          if(compcovX) {
            covX <- diag(1,K) + crossprod(W*na.inds$Y[nn[i],]*sqrt(tau))
            eS <- eigen(covX) #Main source of computation!
            tmp2 <- eS$vectors*outer(id,1/sqrt(eS$values))
            covX <- tcrossprod(tmp2)
          }
          for(j in 1:numX){
            Xlist[[j]][nn[i],] <- Xlist[[j]][nn[i],,drop=F]%*%covX + matrix(rnorm(K),1,K)%*%tmp2
          }

          #X[nn[i],] <- X[nn[i],,drop=F]%*%covX + matrix(rnorm(K),1,K)%*%tmp2
        }
      }
    } else if(opts$imputation=="conservative") {
      Xlist <- lapply(Xlist,function(x){
        return(x%*%covZ + matrix(rnorm(N*K),N,K)%*%tmp)
      })
      #X <- X%*%covZ + matrix(rnorm(N*K),N,K)%*%tmp
    }

  } else {

    X <- Y%*%(W*tau)%*%covZ
    Xlist <- replicate(numX, X, simplify = FALSE)
    Xlist<-lapply(Xlist,function(x){
      return( x + matrix(rnorm(N*K),N,K)%*%tmp)})
    #X <- X + matrix(rnorm(N*K),N,K)%*%tmp
  }
  return(Xlist)
}


## An internal function for updating a Gamma distribution
updateGamma <- function(alpha, A, Z, alpha_0, beta_0, gr) {
  for(m in 1:length(gr)) {
    alpha[gr[[m]],] <- rep(rgamma(ncol(alpha), shape=colSums(Z[gr[[m]],,drop=F])/2+alpha_0[m],
                                  rate=colSums(A[gr[[m]],,drop=F]^2)/2+beta_0[m]), each=length(gr[[m]]))
  }
  return(alpha+1e-7) #1e-7 added to precision to avoid ridiculously small values (huge variance)
}


## An internal function for updating a Bernoulli distribution
updateBernoulli <- function(r, Z, gr, opts) {
  if(opts$spikeW=="shared"){
    zm <- colSums(Z)
    for(k in 1:ncol(r))
      r[,k] <- (zm[k]+opts$prior.beta[1])/(nrow(r)+sum(opts$prior.beta))
  }
  if(opts$spikeW=="element"){
    for(m in 1:length(gr)) { #idea: do this twice after, one for gr_on and once for gr_off; make it part of opts...; also need to change prios and init!
      zm <- colSums(Z[gr[[m]],,drop=FALSE])
      for(k in 1:ncol(r))
        r[gr[[m]],k] <- (zm[k]+opts$prior.beta[1])/(length(gr[[m]])+sum(opts$prior.beta))
    }
    for(m in 1:length(opts$gr_on)) {
      if(is.null(opts$gr_on[[m]])==F){
        for(k in opts$n_hidden:ncol(r)){
          zm <- colSums(Z[opts$gr_on[[m]][[k]],,drop=FALSE])
          r[opts$gr_on[[m]][[k]],k] <- (zm[k]+opts$prior.beta.on[1])/(length(opts$gr_on[[m]][[k]])+sum(opts$prior.beta.on))
        }
      }
    }
    for(m in 1:length(opts$gr_off)) {
      if(is.null(opts$gr_off[[m]])==F){
        for(k in opts$n_hidden:ncol(r)){
          zm <- colSums(Z[opts$gr_off[[m]][[k]],,drop=FALSE])
          r[opts$gr_off[[m]][[k]],k] <- (zm[k]+opts$prior.beta.off[1])/(length(opts$gr_off[[m]][[k]])+sum(opts$prior.beta.off))
        }
      }
    }


  }
  if(opts$spikeW=="group"){
    zm <- rep(0,ncol(r))
    for(m in 1:length(gr)){
      zm <- zm + Z[gr[[m]][1],]
    }
    for(m in 1:length(gr)){
      for(k in 1:ncol(r)){
        r[gr[[m]],k] <- (zm[k]+opts$prior.beta[1])/(length(gr)+sum(opts$prior.beta))
      }
    }
  }
  return(r)
}


## Internal function for updating noise residual tau
updateTau <- function(tau, Y, X, W, a_tau, b_tau, alpha_0t, beta_0t, gr, na.inds, opts, V, v, iter) {
  tmpid <- 1:length(tau)
  if(V==2) tmpid <- tmpid[-gr[[1]]]

  XW <- tcrossprod(X,W)
  if(opts$missingValues) {
    if(iter==opts$iter.max && !opts$projection.fixed && opts$missingValues) {
      id <- na.inds[,1] + (na.inds[,2]-1)*nrow(XW)
      if(length(id)>0 && (max(abs(XW)) > 2*max(abs(XW[-id])))) {
        vv <- if(V==1) "" else paste0(" (mode ",v,")")
        warning(paste0("Reconstruction of missing values resulted in larger scale than observed data",vv,".
    This may be a sign of overfitting to sparsely observed samples/columns. Consider
    using informative Gamma-priors for the parameters X and W to avoid this."))
      }
    }
    XW <- Y - XW
    XW[na.inds] <- 0
    b_tau[tmpid] <- colSums(XW[,tmpid]^2)/2
  } else{
    b_tau[tmpid] <- colSums((Y[,tmpid]-XW[,tmpid])^2)/2
  }
  if(opts$tauGrouped) {
    for(m in V:length(gr)) { #For pairing in two modes (V==2), update m=1 later
      tau[gr[[m]]] <- rgamma(1, shape=alpha_0t[m], rate=beta_0t[gr[[m]][1]]+sum(b_tau[gr[[m]]]))
    }
  } else {
    if(V==2)
      stop("Tau needs to be grouped: otherwise the noise prior for the shared view is ill-defined")
    for(d in 1:length(tau))
      tau[d] <- rgamma(1,shape=a_tau[d], rate= beta_0t[[1]][d]+b_tau[[1]][d])
  }
  return(list(tau=tau, b_tau=b_tau, id=tmpid))
}


## An internal function for intialization a list for storage of posterior samples
initializePosterior <- function(posterior,Y,V,v,N,D,M,S,opts) {
  add <- ""; if(V==2) add <- paste0(" (mode ",v,")")
  if(opts$K[v]==opts$initK[v]) {
    if(opts$initK[v]<min(N,D)) {
      warning(paste0("Burn-in period finished, but no components have been shut down",add,",
  preventing automatic model complexity selection. Consider higher inital K, if
  computational resources permit (up to K=",min(N,D),", default K=",
                     round(min(N,D)/2),").
  Otherwise, refer to function informativeNoisePrior() for defining
  an informative prior for residual noise, which should enable
  automated model complexity selection."))
    } else {
      warning(paste0("Burn-in period finished, but no components have been shut down",add,".
  The model seems to have a hard time determining suitable complexity
  for this specific data set. Refer to function informativeNoisePrior()
  for defining an informative prior for residual noise, which should enable
  automated model complexity selection."))
    }

  }
  if(v==1)
    posterior <- list(r=list(),rz=list(),beta=list()) # List containing saved Gibbs samples
  if ((opts$save.posterior$W | opts$convergenceCheck) & !any(opts$prediction[[v]])) {
    if(v==1) {posterior$W <- list()}
    posterior$W[[v]] <- array(dim=c(S, D, opts$K[v]))
    colnames(posterior$W[[v]]) <- colnames(Y)
  }
  posterior$rz[[v]] <- array(dim=c(S, opts$K[v])) #Same rz for all samples. Thus, save only a vector per iteration.
  posterior$r[[v]] <- array(dim=c(S, M, opts$K[v])) #Same r for all variables of a view.
  posterior$tau[[v]] <- array(dim=c(S, D)) # SxD
  colnames(posterior$tau[[v]]) = colnames(Y)
  if ((opts$save.posterior$X | opts$convergenceCheck) & !any(opts$prediction[[v]])) {
    if(v==1) {posterior$X <- list()}
    posterior$X[[v]] <- array(dim=c(S, N, opts$K[v]))
    colnames(posterior$X[[v]]) <- rownames(Y)
  }
  posterior$beta[[v]] = array(dim=c(S, N, opts$K[v]))
  return(posterior)
}



## An internal function for checking the convergence of the sampling
checkConvergence <- function(posterior,V,N,D,start,end,opts) {
  if(opts$verbose>0)
    print("Starting convergence check")
  conv <- 0
  for(v in 1:V) {
    for(i in 1:N[v]) {
      if(opts$verbose>1) {
        if(i%%10==0)
          cat(".")
        if(i%%100==0)
          print(paste0(i,"/",N[v]))
      }
      y <- matrix(NA,0,D[v])
      for(ps in c(start,end)) {
        y <- rbind(y, tcrossprod(posterior$X[[v]][ps,i,],posterior$W[[v]][ps,,]))
      }
      foo <- rep(NA,D[v])
      for(j in 1:D[v]) {
        if(sd(y[start,j])>1e-10 & sd(y[-start,j])>1e-10) {
          foo[j] <- t.test(y[start,j],y[-start,j])$p.value
        } else { #Essentially constant reconstruction
          if(abs(mean(y[start,j])-mean(y[-start,j]))<1e-10)
            foo[j] <- 1 #Same constant
          else
            foo[j] <- 0 #Different constant
        }
      }
      conv <- conv + sum(foo<0.05)/length(foo)/N[v]/V #check how many values are below 0.05
    }
  }
  if(opts$verbose>0) {
    print(paste("Convergence diagnostic:",round(conv,4)))
    print("Values significantly greater than 0.05 imply a non-converged model.")
  }
  return(conv)
}


## An internal function for initializing the GFA parameters
## note: no roxygen-comments, so that this function is undocumented in the manuals
initializeParameters <- function(Y,opts,K,projection) {
  init <- list()

  if(typeof(Y[[1]])=="list") { #Pairing in two modes
    V <- length(Y)
    if(V==2)
      if(!identical(Y[[1]][[1]], t(Y[[2]][[1]])))
        stop("The two sets of views must have the first view shared (transposed).")
    if(opts$verbose>0 & is.null(projection))
      print("Running MOGI.")
  } else {
    Y <- list(Y); V <- 1
    if(opts$verbose>0) print(paste("Running MOGI with",length(Y[[1]]),"data sources paired in one mode (experimental)."))
  }

  # Store dimensionalities of the data sets
  M <- D <- N <- rep(NA,V)
  init$ov <- V:1 #The other view (in case of pairing in two modes)
  gr <- list()
  for(v in 1:V) {
    M[v] <- length(Y[[v]])
    d <- sapply(Y[[v]],ncol)
    Ds <- c(1,cumsum(d)+1) ; De <- cumsum(d)
    gr[[v]] <- vector("list")
    for(m in 1:M[v]) {
      gr[[v]][[m]] <- Ds[m]:De[m]
      if (!is.null(colnames(Y[[v]][[m]]))) {
        names(gr[[v]][[m]]) <- colnames(Y[[v]][[m]])
      }
    }
    names(gr[[v]])=names(Y[[v]])
    if(!is.null(names(Y[[v]]))) names(gr[[v]]) <- names(Y[[v]])
    Y[[v]] <- do.call(cbind,Y[[v]])
    D[v] <- ncol(Y[[v]])
    N[v] <- nrow(Y[[v]])
  }
  if(is.null(K) & is.null(projection) & (opts$informed==F)) {
    K <- round(apply(matrix(c(N,D),V),1,min)/2) #Half the components of a full initialization
    if(opts$verbose>0)
      print(paste("Initializing GFA with",paste0(K,collapse=","),"components."))
  }
  if(opts$informed==T)
    K <- opts$n_latent

  if(any(K>=200) & opts$verbose>0) {
    print("Using K>=200 pathways; computational cost may be high. This can be redeemed by
             setting lower number of pathways, or if that does not allow automated model
             complexity selection (does not shut down any components), with the help
             of function informativeNoisePrior().")
  }

  for(p in c("Y","gr","K")) #Store the often used data dimensions in the init-list too
    eval(parse(text=paste0("init$",p," <- ",p)))

  init$alpha_0 <- opts$prior.alpha_0
  init$beta_0 <- opts$prior.beta_0
  init$alpha_0t <- opts$prior.alpha_0t
  init$beta_0t <- opts$prior.beta_0t
  #Make the alpha prior vector-valued, if it is not already
  if(typeof(init$alpha_0)!="list" && length(init$alpha_0)==1) {
    init$alpha_0 <- init$beta_0 <- list()
    for(v in 1:V) {
      if(opts$ARDW=="shared") Nrep <- 1
      if(opts$ARDW=="grouped") Nrep <- M[v]
      if(opts$ARDW=="element") Nrep <- D[v]
      init$alpha_0[[v]] <- rep(opts$prior.alpha_0, Nrep)
      init$beta_0[[v]] <- rep(opts$prior.beta_0, Nrep)
    }
  }
  init$prior.alpha_0X <- rep(opts$prior.alpha_0X, V)
  init$prior.beta_0X <- rep(opts$prior.beta_0X, V)
  #Make the tau prior vector-valued, if it is not already
  if(length(init$alpha_0t)==1 & typeof(init$alpha_0t)=="double") {
    init$alpha_0t <- list()
    for(v in 1:V) init$alpha_0t[[v]] <- rep(opts$prior.alpha_0t, D[v])
  }
  if(length(init$beta_0t)==1 & typeof(init$beta_0t)=="double") {
    init$beta_0t <- list()
    for(v in 1:V) init$beta_0t[[v]] <- rep(opts$prior.beta_0t, D[v])
  }

  const <- rep(NA,V)
  for(p in c("Yconst", "b_tau", "Z", "alpha", "r", "na",
             "W","beta","rz","tau","prediction","X","XX"))
    init[[p]] <- list()

  if (!is.null(projection)) { #Projection given as an argument.
    for(p in c("W","rz","tau","beta")) {
      init[[p]] <- projection[[p]]
    }
    init$projection.fixed <- TRUE
    for(v in 1:V) {
      K[v] <- init$K[v] <- ncol(init$W[[v]])
    }

  } else {
    init$projection.fixed <- FALSE
  }

  for(v in 1:V) {
    # Some constants for speeding up the computation
    squeredY=Y[[v]]^2
    init$Yconst[[v]] <- colSums(squeredY,na.rm = T) #unlist(lapply(Y[[v]],function(x){sum(x^2)}))

    ##
    ## Initialize the model randomly
    ##
    # Other initializations could be done, but overdispersed random initialization is quite good.

    # Latent variables
    #init$X[[v]] <- matrix(rnorm(N[v]*K[v],0,1),N[v],K[v])
    if(opts$initHidden!='None'){
      initXW=init_XW(Y,v,opts,gr,init_hid=opts$initHidden)
      init$X[[v]] <- initXW[["initX"]]
    } else{
      init$X[[v]] <- matrix(rnorm(N[v]*K[v],0,1),N[v],K[v])
    }
    init$X[[v]] <- scale(init$X[[v]])
    init$XX[[v]] <- crossprod(init$X[[v]]) # Second moments







    if(!opts$normalLatents & init$projection.fixed) {
      init$beta[[v]] <- matrix(colMeans(init$beta[[v]]),N,K,byrow=T) #Initialize as the mean over samples
    }else{
      init$beta[[v]] <- matrix(1,N[v],K[v])
    }
  }

  init$i.pred <- 0
  if (opts$iter.saved>0 & opts$iter.burnin<opts$iter.max) {
    init$mod.saved <- ceiling((opts$iter.max-opts$iter.burnin)/opts$iter.saved)
    #Save every 'mod.saved'th Gibbs sample.
    init$S <- floor((opts$iter.max-opts$iter.burnin)/init$mod.saved) # Number of saved Gibbs samples.
  }

  if(init$projection.fixed) { # Projection given as an argument to the sampler
    for(v in 1:V) {
      obs = NULL # variable indices of the source views
      for (mi in 1:length(opts$prediction[[v]])) { # Go through all views.
        if (!opts$prediction[[v]][mi]) {
          obs = c(obs, gr[[v]][[mi]])
        }
      }
      if(!opts$normalLatents && is.null(dim(init$rz[[v]]))) {
        init$rz[[v]] = matrix(data=init$rz[[v]], nrow=N[v], ncol=K[v], byrow=TRUE)
      }
      if (any(opts$prediction[[v]])) {
        init$prediction[[v]] <- vector(mode="list", length=length(gr[[v]]))
        for (m in which(opts$prediction[[v]])) {
          init$prediction[[v]][[m]] = matrix(0,N[v],length(gr[[v]][[m]]))
          init$Y[[v]][,gr[[v]][[m]]] <- 0
        }
      }
      #Added things
      const[v] <- 0
      for(m in which(opts$prediction[[v]]==F))
        const[v] <- const[v] - N[v]*length(gr[[v]][[m]])*log(2*pi)/2
      init$cost <- init$aic <- rep(sum(const),opts$iter.max)
      init$b_tau[[v]] <- init$beta_0t[[v]]
      #
    }

  } else { #Non-fixed projections
    for(v in 1:V) {
      const[v] <- - N[v]*D[v]*log(2*pi)/2
      init$tau[[v]] <- rep(opts$init.tau,D[v]) # The mean noise precisions
      init$b_tau[[v]] <- init$beta_0t[[v]]

      if(opts$initHidden!='None'){
        init$W[[v]] <- initXW$initW
      } else{
        init$W[[v]] <- matrix(0,D[v],K[v])
      }

      init$Z[[v]] <- matrix(1,D[v],K[v])

      init$alpha[[v]] <- matrix(1,D[v],K[v])

      init$cost <- init$aic <- rep(sum(const), opts$iter.max)
      if(v==2) init$cost <- init$cost + N[v]*length(gr[[1]][[1]])*log(2*pi)/2
      init$r[[v]] <- matrix(0.5,D[v],K[v])
      init$rz[[v]] <- matrix(0.5,N[v],K[v])

      if(opts$informed==TRUE){
        for(m in 1:M){
          if(is.null(opts$gr_on[[m]])==F){
            for(k in (opts$n_hidden+1):K){
              init$r[[v]][opts$gr_on[[m]][[k]],k] = 1-opts$fpr
              init$r[[v]][opts$gr_off[[m]][[k]],k] = opts$fnr
            }
          }
        }
      }
    }
  }

  ## Missing values (NAs) in the data
  init$missingValues <- FALSE
  for(v in 1:V) {
    init$na[[v]] <- which(is.na(init$Y[[v]]),arr.ind=T)
    if(V==2) init$na[[2+v]] <- which(is.na(Y[[v]][,gr[[v]][[1]]]),arr.ind=T) #Shared data view
    if(length(init$na[[v]])>0 & !init$projection.fixed) {
      init$missingValues <- TRUE
      if(opts$verbose>0)
        print("Missing Values detected, prediction using EM type approximation")
      #Update alpha_0t to take into account the observed data size
      if(V==1) init$a_tau <- init$alpha_0t[[1]] + colSums(!is.na(Y[[1]]))/2
      for(m in 1:M[v])
        init$alpha_0t[[v]][gr[[v]][[m]]] <- init$alpha_0t[[v]][gr[[v]][[m]]] + sum(!is.na(Y[[v]][,gr[[v]][[m]]]))/2

    } else {
      if(V==1) init$a_tau <- init$alpha_0t[[1]] + N/2 #Elementwise noise
      for(m in 1:M[v]) #View-wise noise
        init$alpha_0t[[v]][gr[[v]][[m]]] <- init$alpha_0t[[v]][gr[[v]][[m]]] + N[v]*length(gr[[v]][[m]])/2
    }
    for(m in 1:M[v])
      init$alpha_0t[[v]][m] <- init$alpha_0t[[v]][[gr[[v]][[m]][1]]]
    init$alpha_0t[[v]] <- init$alpha_0t[[v]][1:M[v]]
  }
  if(init$missingValues) {
    init$na$Y <- list()
    for(v in 1:V)
      init$na$Y[[v]] <- (!is.na(Y[[v]]))*1
    #Many matrix inversions are done - avoid duplicates by ordering
    init$na$Nlist <- list()
    for(v in 1:V)
      init$na$Nlist[[v]] <- hclust(dist(init$na$Y[[v]]))$order
  }

  #Which X and W posterior samples to save in case of convergenceCheck?
  if(opts$convergenceCheck & opts$iter.saved>=8 & !init$projection.fixed) {
    init$ps <- floor(opts$iter.saved/4)
    init$psStart <- 1:init$ps
    init$psEnd <- (-init$ps+1):0+opts$iter.saved
  } else {
    init$psStart <- init$psEnd <- c()
  }

  ## W initialization
  if(!init$projection.fixed) {
    for(v in 1:V) {
      covW <- diag(1,init$K[v]) + opts$init.tau*init$XX[[v]]
      eS <- eigen(covW)
      tmp <- eS$vectors*outer(rep(1,init$K[v]),1/sqrt(eS$values))
      covW <- tcrossprod(tmp)

      estimW = matrix(0,D[v],K[v])
      tmpY <- init$Y[[v]]
      if(v==2) { #Some variance explained by the first mode already
        tmpY[,gr[[v]][[1]]] <- tmpY[,gr[[v]][[1]]] -
          t(tcrossprod(init$X[[init$ov[v]]], init$W[[init$ov[v]]][gr[[init$ov[v]]][[1]],]))
      }
      for(k in 1:init$K[v]){
        tmpY[init$na[[v]]] <- 0
        estimW[,k] <- crossprod(tmpY,init$X[[v]][,k])
      }
      init$W[[v]] <- estimW%*%covW*opts$init.tau + matrix(rnorm(D[v]*K[v]),D[v],K[v])%*%tmp
    }
  }

  #Which parameters to unlist from init?
  init$unlist <- c("Y","X","XX","W","Z","alpha","beta","r","rz","tau","b_tau","prediction","aic","cost")
  rownames(init$Z[[1]]) = colnames(init$Y[[1]])
  colnames(init$Z[[1]]) = opts$termNames
  return(init)
}


#' A function for generating default priors of the MOGI model
#'
#' \code{getDefaultOpts} returns a list of default hyperparameters and prior
#' settings used to configure the MOGI model.
#'
#' This function defines the model's high-level structure (sparsity priors),
#' hyperparameters, and Gibbs sampling settings. These defaults are intended
#' to work well in most applications and typically do not require tuning.
#'
#' If the model does not sufficiently prune inactive components (e.g., when the
#' initial number of components is large), leading to potential overfitting,
#' we recommend adjusting the noise prior using
#' \code{\link{informativeNoisePrior}}.
#'
#' @param bicluster Logical. If FALSE (default), components are group-sparse
#'        across data views. If TRUE (experimental), binary sparsity is inferred
#'        at the level of samples and features, enabling bicluster structure.
#'
#' @return A list of model options:
#' \describe{
#'  \item{tauGrouped}{If TRUE (default), each data view has a separate noise precision.}
#'  \item{normalLatents}{If TRUE, latent variables X follow a Gaussian prior;
#'        if FALSE, a spike-and-slab prior is used.}
#'  \item{spikeW}{Sparsity structure of W:
#'        "group", "element", or "shared".}
#'  \item{ARDW}{ARD prior type for W:
#'        "grouped" (default), "shared", or "element".}
#'  \item{ARDLatent}{ARD prior for X:
#'        "shared" (default) or "element".}
#'  \item{imputation}{Missing data handling:
#'        "Bayesian" (default) or "conservative".}
#'  \item{iter.max}{Total number of Gibbs iterations (default 5000).}
#'  \item{iter.saved}{Number of saved posterior samples (default 100).}
#'  \item{iter.burnin}{Number of burn-in iterations (default 2500).}
#'  \item{init.tau}{Initial noise precision (default 1000).}
#'  \item{sampleZ}{Iteration at which spike-and-slab updates begin (default 1).}
#'  \item{prior.alpha_0t}{Shape parameter for tau prior (default 10).}
#'  \item{prior.beta_0t}{Rate parameter for tau prior (default 10).}
#'  \item{prior.alpha_0}{Shape parameter for alpha prior (default 10).}
#'  \item{prior.beta_0}{Rate parameter for alpha prior (default 1).}
#'  \item{prior.alpha_0X}{Shape parameter for beta prior (default 10).}
#'  \item{prior.beta_0X}{Rate parameter for beta prior (default 1).}
#'  \item{prior.beta}{Bernoulli prior for uninformed factors in W (default c(1,1)).}
#'  \item{prior.beta.on}{Bernoulli prior for annotated entries in W (default c(100,1)).}
#'  \item{prior.beta.off}{Bernoulli prior for unannotated entries in W (default c(1,100)).}
#'  \item{prior.betaX}{Bernoulli prior for spike-and-slab prior on X (default c(1,1)).}
#'  \item{fpr}{False positive rate for annotations used in initialization (default 0.01).}
#'  \item{fnr}{False negative rate for annotations used in initialization (default 0.01).}
#'  \item{verbose}{Verbosity level: 0 (none), 1 (default), 2 (debug).}
#'  \item{convergenceCheck}{If TRUE, performs Geweke-based convergence check (default FALSE).}
#'  \item{save.posterior}{List of parameters for which posterior samples are stored.}
#'  \item{bernoulli}{If TRUE, enables Bernoulli spike-and-slab structure.}
#'  \item{initHidden}{Initialization method for latent structure (e.g., "pca").}
#' }
#'
#' @export
#'
#' @examples
#' # Default settings (standard group-sparse model)
#' opts <- getDefaultOpts()
#'
#' # Enable bicluster mode (experimental)
#' opts_bc <- getDefaultOpts(bicluster = TRUE)
#'
#' # Inspect some key options
#' opts$spikeW
#' opts$iter.max
#'
getDefaultOpts <- function(bicluster=FALSE) {
  normalLatents <- TRUE
  spikeW <- "group"
  if(bicluster) {
    normalLatents <- FALSE
    spikeW <- "element"
  }

  return(list(tauGrouped=TRUE,normalLatents=normalLatents,spikeW=spikeW,ARDW="grouped",
              ARDLatent="shared",imputation="Bayesian",iter.max=5000,iter.saved=100,iter.burnin=2500,
              init.tau=10^3,sampleZ=1,prior.alpha_0t=10,prior.beta_0t=10,prior.alpha_0=10,prior.beta_0=1,
              prior.alpha_0X=10,prior.beta_0X=1,prior.beta=c(1,1),prior.beta.on=c(100,1),prior.beta.off=c(1,100),prior.betaX=c(1,1),
              fnr=0.01,fpr=0.01,verbose=1,convergenceCheck=FALSE,save.posterior=list(X=TRUE,W=TRUE,tau=TRUE),bernoulli=TRUE,initHidden="pca"))


}

#' Process gene sets for pathway-informed priors
#'
#' \code{processGeneSets} integrates a \code{GeneSetCollection} (GSEABase)
#' into the model options to define pathway-informed priors for MOGI.
#'
#' This function augments the \code{opts} list with pathway structure derived
#' from the provided gene sets, allowing selected data views to be guided by
#' biological prior knowledge.
#'
#' Gene sets are used to define structured sparsity in the loading matrix,
#' enabling components to be informed by known pathways.
#'
#' @export
#'
#' @param Y A list of data matrices with shared samples, where each element
#'   Y[[m]] is an N × D_m numeric matrix.
#'   Features should be approximately zero-centered and scaled.
#'   If not, preprocessing with \code{\link{normalizeData}} is recommended.
#'
#' @param opts List of model options (see \code{\link{getDefaultOpts}}).
#'
#' @param genesets A \code{GeneSetCollection} object (from GSEABase)
#'   containing pathway definitions used to inform the model.
#'
#' @param idx_informed Integer vector (or scalar) specifying which data views
#'   should be informed by \code{genesets}.
#'
#'   Gene identifiers in the corresponding views must match those in the gene
#'   sets (e.g., all SYMBOL or all ENTREZ IDs).
#'
#' @param n_hidden Number of uninformed latent factors capturing global
#'   variation (recommended range: 2–5).
#'
#' @param min_genes Minimum number of overlapping genes required for a gene set
#'   to be retained.
#'
#'   If multiple views are informed, this should be set to \code{NULL}.
#'
#' @param gn_fraction_Hallmark Fraction threshold for filtering Hallmark gene sets.
#'
#' @param gn_fraction_Curated Fraction threshold for filtering Curated gene sets.
#'
#' @return An updated \code{opts} list containing pathway-informed prior
#'   structures used by the MOGI model.
#'
#' @examples
#' # Default options
#' opts <- getDefaultOpts()
#'
#' ## Not run:
#' # opts <- processGeneSets(Y, opts, genesets, idx_informed = 1)
#' # model <- mogi(Y, opts)
#'
processGeneSets <- function(Y, opts, genesets, idx_informed, n_hidden = 3, min_genes = 15,gn_fraction_Hallmark=0, gn_fraction_Curated=0){
  if(length(idx_informed)>1 & is.null(min_genes)==F)
    stop("Not implemented. When informing more than 1 views, perform filtering on min_genes before calling this function.")
  if(is.null(min_genes))
    min_genes = 0
  #anno_fpr = opts$fpr
  #anno_fnr = opts$fnr
  I_list <-  vector(mode = "list", length = length(Y))
  p_init_list = vector(mode = "list", length = length(Y))

  gr <- list()

  M <- length(Y)
  d <- sapply(Y,ncol)
  Ds <- c(1,cumsum(d)+1) ; De <- cumsum(d)
  gr <- vector("list")
  for(m in 1:M) {
    gr[[m]] <- Ds[m]:De[m]
    if (!is.null(colnames(Y[[m]]))) {
      names(gr[[m]]) <- colnames(Y[[m]])
    }
  }
  if(!is.null(names(Y))) names(gr) <- names(Y)



  for(i in seq(M)){
    if(is.element(i,idx_informed)){
      Yi = Y[[i]]
      I <- lapply(genesets, function(x) {colnames(Yi) %in% GSEABase::geneIds(x)})
      names(I) <- names(genesets)
      I <- as.matrix(as.data.frame(I))
      rownames(I) <- colnames(Yi)
      ## filter genesets on min_genes
      n_sets_pass <- colSums(I) >= min_genes
      # Extract the gene IDs for each geneset
      gene_lists <- lapply(genesets, GSEABase::geneIds)
      # Count the number of genes in each geneset
      gene_counts <- sapply(gene_lists, length)
      # Create a data frame with the results
      passed_fr = colSums(I) / gene_counts

      #gn_fraction_filter <- passed_fr >= gn_fraction
      gn_fraction_filter <- logical(length(passed_fr))
      # Loop through the names and numbers
      for (f in 1:length(passed_fr)) {
        if (startsWith(names(passed_fr)[f], "hallmark50")) {
          gn_fraction_filter[f] <- passed_fr[f] > gn_fraction_Hallmark
        } else {
          gn_fraction_filter[f] <- passed_fr[f] > gn_fraction_Curated
        }
      }
      #gn_fraction_filter <- passed_fr>= gn_fraction

      # Combined filter
      combined_filter <- n_sets_pass & gn_fraction_filter
      #combined_filter <- n_sets_pass

      # Apply the combined filter to your data
      filtered_data <- I[, combined_filter]
      if (sum(combined_filter) > 0L) {
        I <- I[, combined_filter]
        if (opts$verbose>0)
          cat(sum(combined_filter), "annotated factors retained; ",
              length(genesets) - sum(combined_filter), "annotated factors dropped.\n")
      } else
        stop("No gene sets found containing more than min_genes genes or passed gn_fraction filter.")


      ## add hidden factors
      if (n_hidden > 0L) {
        hidden_factors <- matrix(TRUE, nrow = nrow(I), ncol = n_hidden)
        colnames(hidden_factors) <- paste0("hidden", sprintf("%02d", 1:n_hidden))
        I <- cbind(hidden_factors, I)
      }

      ## set some attributes that we need frequently for the updates, inculuding
      ## number and idx of hidden (unannotated) terms
      pi_init <- I * 1L
      #pi_init[pi_init > 0.5] <- 1 - anno_fpr
      pi_init[pi_init > 0.5] <- 1 - opts$fpr
      #pi_init[pi_init < 0.5] <- anno_fnr
      pi_init[pi_init < 0.5] <- opts$fnr


      I_list[[i]] = I
      p_init_list[[i]] = pi_init
      termNames = colnames(I)

    }


  }

  gr_on = vector(mode = "list", length = length(Y))
  gr_off = vector(mode = "list", length = length(Y))
  for( v in seq(M)){
    print(v)
    if(is.element(v, idx_informed)){
      gr_on[[v]] = list()
      gr_off[[v]] = list()
      K = dim(I_list[[v]])[2]
      #print(K)
      for(k in seq(K)){
        gr_on[[v]][[k]] = gr[[v]][I_list[[v]][,k]==T]
        gr_off[[v]][[k]] = gr[[v]][I_list[[v]][,k]==F]
      }
    }
  }

  # geneIds=GSEABase::geneIds(genesets)
  # genes <- unique(unlist(geneIds))
  # binary_matrix <- matrix(F, nrow = length(genesets), ncol = length(genes), dimnames = list(names(genesets), genes))
  # #binary_matrix_hallmark_test <- matrix(0, nrow = length(genesets_h), ncol = length(genes), dimnames = list(names(genesets_h), genes))
  #
  # #gene_set <- geneIds[1]
  # # Loop through each gene set
  # for (i in 1:length(genesets)) {
  #   binary_matrix[i, geneIds[[i]]] <- T
  # }

  genesets_filtered <- genesets[names(genesets) %in% names(which(combined_filter))]

  all_genes <- unique(unlist(geneIds(genesets_filtered)))

  binary_matrix <- matrix(
    0,
    nrow = length(genesets_filtered),
    ncol = length(all_genes),
    dimnames = list(names(genesets_filtered), all_genes)
  )
  for (i in seq_along(genesets_filtered)) {
    genes_in_set <- geneIds(genesets_filtered[[i]])
    binary_matrix[i, genes_in_set] <- 1
  }


  opts$termNames <- termNames
  opts$pi_init = p_init_list
  opts$I = I_list
  opts$idx_informed=idx_informed
  opts$gr_off = gr_off
  opts$gr_on = gr_on
  opts$n_hidden = n_hidden
  opts$n_latent = max(unlist((lapply(opts$I, function(x)dim(x)[2]))))
  opts$informed = T
  opts$binary_genesets=binary_matrix
  opts$genesets=genesets


  return(opts)

}

## Internal function to initialize hidden factors in X and W based on init_hid
## If init_hid = "random", factors are initialized randomly; otherwise PCA-based initialization is used.
init_XW<-function(Y,v,opts,gr,init_hid="pca"){

  #Y=data_norm$train[[1]]
  gr=gr[[v]]
  Y=Y[[v]]
  n_hidden=opts$n_hidden
  initX=c()
  initW=c()
  paths=opts$termNames
  sepY=lapply(gr,function(g) return(Y[,g]))
  #sepW=lapply(gr,function(g) return(W[g,]))
  if(init_hid=="pca"){
    ##### using ppca for hidden factors #####

    pca_hidden = ppca(Matrix = Y,nPcs = n_hidden, threshold = 1e-05,maxIterations = 1000)
    pca_hiddenScores=pca_hidden@scores
    pca_hiddenLoading=pca_hidden@loadings
  } else if(init_hid=="random"){
    pca_hiddenScores=matrix(rnorm(nrow(Y)*n_hidden,0,1),nrow = nrow(Y),ncol = n_hidden)
    #pca_hiddenLoading=matrix(0,nrow = ncol(Y),ncol = n_hidden)
    pca_hiddenLoading=matrix(rnorm(ncol(Y)*n_hidden,0,1),nrow = ncol(Y),ncol = n_hidden)
  }

  ##########




  ##### using imputation to get actual pcs3 for hidden factors ######
  # Y_imputed <- apply(Y, 2, function(x) ifelse(is.na(x), mean(x, na.rm = TRUE), x))
  # zero_var_columns <- apply(Y_imputed, 2, function(x) var(x) == 0)
  #
  # # Remove the zero-variance columns from the matrix/dataframe
  # Y_cleaned <- Y_imputed[, !zero_var_columns]
  #
  # pca_Y_cleaned <- prcomp(Y_cleaned, center = TRUE, scale. = TRUE)
  # pca_hidden <- pca_Y_cleaned$x[,1:n_hidden]
  ###########


  ########### unig gausian random values for hidden factors #########
  #rand_hidden=matrix(rnorm(N[v]*n_hidden,0,1),nrow(Y),n_hidden)
  ##########



  initX=cbind(pca_hiddenScores,initX)
  initW=cbind(pca_hiddenLoading,initW)
  rownames(initW)=colnames(Y)
  nW=nrow(initW)

  #ind=which(!is.na(opts$I))
  I=opts$I[[opts$idx_informed]]
  I=as.matrix(I)
  I=t(I)
  Wload=vector("numeric",length = nW)
  names(Wload)=colnames(Y)
  Y=sepY[[opts$idx_informed]]
  nW_inf=ncol(Y)
  WloadSep=lapply(gr,function(g) return(Wload[g]))
  #nW_inf=length(WloadSep[[opts$idx_informed]])
  for(i in (n_hidden+1):length(paths)){

    Yfilt=Y[,I[i,]==T]
    if(!is.matrix(Yfilt)){
      #WloadSep[[opts$idx_informed]][]=0
      #WloadVect=unlist(WloadSep)
      initX=cbind(initX,rnorm(nrow(initX),0,1))
      initW=cbind(initW,0)
      next
    }
    #### actual Pca and data imputing ####
    # Yfilt_imput=apply(Yfilt, 2, function(x) ifelse(is.na(x), mean(x, na.rm = TRUE), x))
    # zero_var_columns <- apply(Yfilt_imput, 2, function(x) var(x) == 0)
    # Yfilt_cleaned <- Yfilt_imput[, !zero_var_columns]
    #
    # pc=prcomp(Yfilt_cleaned,center = TRUE, scale. = TRUE)
    #pc1=pc$x[,1]
    ######


    #### using ppca #######
    pc=ppca(Matrix = Yfilt,nPcs=1,threshold = 1e-05,maxIterations = 1000)
    pc1Scores=pc@scores
    pc1Loadings=pc@loadings
    #####

    WloadSep[[opts$idx_informed]][]=0
    WloadSep[[opts$idx_informed]][rownames(pc1Loadings)]<-pc1Loadings
    WloadVect=unlist(WloadSep)
    initX=cbind(initX,pc1Scores)
    initW=cbind(initW,WloadVect)

    #initW=cbind(initW,pc1Loadings)

  }
  colnames(initX)=paths
  colnames(initW)=paths
  initxw=list("initX"=initX,"initW"=initW)
  return(initxw)
}

## Internal function to identify binary data modalities in the input list.
## For each view, it checks whether all non-missing values are 0 or 1.
## This is used when the Bernoulli option is enabled in the model.

check4bin<-function(Y){
  is_binary=lapply(Y, function(x) {
    all(na.omit(x) %in% c(0, 1))
  })
  return(is_binary)
}

## Internal function for computing the reconstructed data matrix (pseudo-Y)
## when the Bernoulli option is enabled in the model.

calculate_sudoY<-function(Y,W,X){
  if(!is.list(W)){
    W=list(W)
  }
  if(!is.list(X)){
    X=list(X)
  }
  Clist=list()
  if(length(W)==length(X)){

    for(i in 1:length(X)){
      Clist[[i]]=tcrossprod(X[[i]],W[[i]])
    }
    Clist2=lapply(Clist, function(x) x^2)
    matrix_array <- array(unlist(Clist2), dim = c(nrow(Clist2[[1]]), ncol(Clist2[[1]]), length(Clist2)))
    expzeta2 <- apply(matrix_array, c(1, 2), mean)
    zeta_matrix <- sqrt(expzeta2)
    lambda_zeta_matrix=tanh(zeta_matrix/2)/(4*zeta_matrix)
    lenZero=length(which(lambda_zeta_matrix==0))
    lambda_zeta_matrix[lambda_zeta_matrix=0]<-abs(jitter(rep(0,lenZero)))
    Ysudo=(2*Y-1)/(4*lambda_zeta_matrix)
  } else {
    if(length(W)==1){
      for(i in 1:length(X)){
        Clist[[i]]=tcrossprod(X[[i]],W[[1]])
      }
      Clist2=lapply(Clist, function(x) x^2)
      matrix_array <- array(unlist(Clist2), dim = c(nrow(Clist2[[1]]), ncol(Clist2[[1]]), length(Clist2)))
      expzeta2 <- apply(matrix_array, c(1, 2), mean)
      zeta_matrix <- sqrt(expzeta2)
      lambda_zeta_matrix=tanh(zeta_matrix/2)/(4*zeta_matrix)
      lenZero=length(which(lambda_zeta_matrix==0))
      lambda_zeta_matrix[lambda_zeta_matrix=0]<-abs(jitter(rep(0,lenZero)))
      Ysudo=(2*Y-1)/(4*lambda_zeta_matrix)

    } else {
      for(i in 1:length(W)){
        Clist[[i]]=tcrossprod(X[[1]],W[[i]])
      }
      Clist2=lapply(Clist, function(x) x^2)
      matrix_array <- array(unlist(Clist2), dim = c(nrow(Clist2[[1]]), ncol(Clist2[[1]]), length(Clist2)))
      expzeta2 <- apply(matrix_array, c(1, 2), mean)
      zeta_matrix <- sqrt(expzeta2)
      lambda_zeta_matrix=tanh(zeta_matrix/2)/(4*zeta_matrix)
      lenZero=length(which(lambda_zeta_matrix==0))
      lambda_zeta_matrix[lambda_zeta_matrix=0]<-abs(jitter(rep(0,lenZero)))
      Ysudo=(2*Y-1)/(4*lambda_zeta_matrix)
    }
  }
  if(any(is.infinite(Ysudo)))
    stop("SudoY has Inf value")
  return(Ysudo)

}

updateY<-function(sepY,listW,listX,gr,is_binary){
  Yup=list()
  #sepY=lapply(gr,function(g) return(Y[,g]))
  listSepW=list()
  for(i in 1:length(listW)){
    listSepW[[i]]=list()
    listSepW[[i]]=lapply(gr,function(g) return(listW[[i]][g,]))
  }

  binY=sepY[is_binary]
  binWlist=lapply(listSepW,function(sepW){
    return(sepW[is_binary])
  })

  for(g in names(gr))
  {
    if(g %in% names(binY)){
      binW=lapply(binWlist,function(w){return(w[[g]])})
      Yup[[g]]=calculate_sudoY(Y = binY[[g]],W = binW,X = listX)}
    else{
      Yup[[g]]=sepY[[g]]
    }
  }
  Yup=do.call(cbind,Yup)
  return(Yup)
}


# seperate_data<-function(W,gr,v){
#   return(lapply(gr[[v]], function(x) return(W[,x])))
# }
