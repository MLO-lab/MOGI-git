#' Normalize data for MOGI when Bernoulli likelihood is used
#'
#' \code{normalizeData_Bern} transforms a multi-view data collection into a
#' normalized form suitable for the MOGI model when the Bernoulli likelihood
#' is enabled.
#'
#' The function performs mean-centering and optional scaling of continuous
#' data sources. When Bernoulli likelihood is active, binary data views are
#' excluded from scaling operations to avoid distorting their discrete
#' structure.
#'
#' This function follows the same normalization framework as
#' \code{\link{normalizeData_nonBern}}, but applies a modified treatment for
#' binary modalities under the Bernoulli observation model.
#'
#' NOTE: The function assumes that non-binary features are continuous-valued.
#' For sparse binary data (e.g., mutation profiles with rare 1s), centering
#' and scaling are not applied, as this may distort the binary signal.
#'
#' @export
#'
#' @param train A list of training data matrices. Each element corresponds to a
#'   data source (Y[[m]] is an N × D_m numeric matrix; see
#'   \code{\link{mogi}}).
#'
#' @param test Optional list of test data matrices for out-of-sample
#'   normalization. If provided, the same transformations learned from the
#'   training data are applied. Default is NULL.
#'
#' @param type Character string specifying normalization strategy:
#'   \itemize{
#'     \item{"center"}{Only mean-centering is applied.}
#'     \item{"scaleOverall"}{Default. Scales total variance of continuous data.}
#'     \item{"scaleSources"}{Scales each data source to unit variance.}
#'     \item{"scaleFeatures"}{Applies z-normalization per feature.}
#'   }
#'
#' @return A list containing:
#' \describe{
#'   \item{train}{Normalized training data.}
#'   \item{test}{Normalized test data (if provided).}
#'   \item{trainMean}{Means used for centering continuous features.}
#'   \item{trainSd}{Standard deviations used for scaling continuous features.}
#'   \item{type}{Normalization method applied.}
#' }
#'
#' @examples
#' data <- list(matrix(rnorm(100), 10, 10))
#'
#' # Bernoulli-enabled normalization (binary views not scaled)
#' norm <- normalizeData_Bern(data, type = "scaleSources")
#'
#' @export
normalizeData_Bern <- function(train, test=NULL,type="scaleOverall") {
  if(typeof(train[[1]])=="list") { #Pairing in two modes
    V <- length(train)
    if(V==2)
      if(any(train[[1]][[1]]!=t(train[[2]][[1]]),na.rm=T))
        stop("The two sets of views must have the first view shared (transposed).")
  } else {
    train <- list(train); V <- 1
    if(!is.null(test)) test <- list(test)
  }

  trainMean <- trainSd <- list()
  for(v in 1:V) {
    is_binary=lapply(train[[v]], function(x) {
      all(na.omit(x) %in% c(0, 1))
    })

    #bindata=train[[v]][unlist(is_binary)]
    trainMean[[v]] <- lapply(train[[v]],colMeans,na.rm=T)
    trainSd[[v]] <- lapply(train[[v]], function(x) rep(1,ncol(x)))
    for(m in V:length(train[[v]])) { #If V==2, skip m=1 for now
      #Center the data
      if(!is_binary[[m]]){
        train[[v]][[m]] <- sweep(train[[v]][[m]], MARGIN=2, trainMean[[v]][[m]], "-")
        if(!is.null(test)) test[[v]][[m]] <- sweep(test[[v]][[m]], MARGIN=2, trainMean[[v]][[m]], "-")

        if(type=="center") {
          #All done
        } else if(type=="scaleFeatures") {
          trainSd[[v]][[m]] <- apply(train[[v]][[m]],2,sd,na.rm=T)
          trainSd[[v]][[m]][trainSd[[v]][[m]]==0] <- 1
        } else if(type=="scaleSources") {
          trainSd[[v]][[m]][] <- sd(c(train[[v]][[m]]),na.rm=T)
        } else if(type=="scaleOverall") { #First remove the means from each source

        } else {
          stop("Invalid normalization type specified.")
        }
        #Scale the data
        train[[v]][[m]] <- sweep(train[[v]][[m]], MARGIN=2, trainSd[[v]][[m]], "/")
        if(!is.null(test)) test[[v]][[m]] <- sweep(test[[v]][[m]], MARGIN=2, trainSd[[v]][[m]], "/")
      } else {
        trainMean[[v]][[m]]=NA
        trainSd[[v]][[m]]=NA
      }

    }
  }
  # if(type=="scaleOverall") {
  #   s <- sd(unlist(train),na.rm=T)
  #   for(v in 1:V) {
  #     trainSd[[v]] <- lapply(train[[v]], function(x) rep(s,ncol(x)))
  #     for(m in 1:length(train[[v]]))
  #       train[[v]][[m]] <- train[[v]][[m]]/s
  #   }
  # }
  # if(V==2 & !type=="scaleOverall") { #The shared data source separately
  #   ov <- c(2,1) #The other mode
  #   #Centering
  #   for(v in 1:2) {
  #     trainMean[[v]][[1]] <- apply(train[[1]][[1]],ov[v],mean,na.rm=T)
  #     train[[1]][[1]] <- sweep(train[[1]][[1]], MARGIN=ov[v], trainMean[[v]][[1]], "-")
  #     if(!is.null(test)) test[[1]][[1]] <- sweep(test[[1]][[1]], MARGIN=ov[v], trainMean[[v]][[1]], "-")
  #   }
  #   #Scaling
  #   for(v in 1:2) {
  #     if(type=="scaleFeatures") {
  #       trainSd[[v]][[1]] <- apply(train[[1]][[1]],ov[v],sd,na.rm=T)
  #       trainSd[[v]][[1]][trainSd[[v]][[1]]==0] <- 1
  #     } else if(type=="scaleSources") {
  #       trainSd[[v]][[1]][] <- sd(c(train[[1]][[1]]),na.rm=T)
  #     }
  #     train[[1]][[1]] <- sweep(train[[1]][[1]], MARGIN=ov[v], trainSd[[v]][[1]], "/")
  #     if(!is.null(test)) test[[1]][[1]] <- sweep(test[[1]][[1]], MARGIN=ov[v], trainSd[[v]][[1]], "/")
  #   }
  #   train[[2]][[1]] <- t(train[[1]][[1]])
  #   if(!is.null(test)) test[[2]][[1]] <- t(test[[1]][[1]])
  # }
  if(V==1) {
    params <- c("train","trainMean","trainSd")
    if(!is.null(test)) params <- c(params, "test")
    for(param in params)
      eval(parse(text=paste0(param," <- ",param,"[[1]]")))
  }

  return(list(train=train,test=test,trainMean=trainMean,trainSd=trainSd,
              type=type))
}

#' Normalize data for MOGI (non-Bernoulli setting)
#'
#' \code{normalizeData_nonBern} transforms a multi-view data collection into a
#' normalized form suitable for the MOGI model when the Bernoulli likelihood
#' is not used.
#'
#' The function performs mean-centering and scaling of all data views. In this
#' setting, all features across all modalities are treated uniformly, and no
#' special handling of binary data is applied.
#'
#' @export
#'
#' @param train A list of training data matrices. Each element corresponds to a
#'   data source (Y[[m]] is an N × D_m numeric matrix; see
#'   \code{\link{mogi}}).
#'
#' @param test Optional list of test data matrices for out-of-sample
#'   normalization. If provided, the same transformations learned from the
#'   training data are applied. Default is NULL.
#'
#' @param type Character string specifying normalization strategy:
#'   \itemize{
#'     \item{"center"}{Only mean-centering is applied.}
#'     \item{"scaleOverAll"}{Default. Scales total variance of dataset to 1.}
#'     \item{"scaleSources"}{Scales each data source to unit variance.}
#'     \item{"scaleFeatures"}{Applies z-normalization per feature.}
#'   }
#'
#' @return A list containing:
#' \describe{
#'   \item{train}{Normalized training data.}
#'   \item{test}{Normalized test data (if provided).}
#'   \item{trainMean}{Means used for centering continuous features.}
#'   \item{trainSd}{Standard deviations used for scaling continuous features.}
#'   \item{type}{Normalization method applied.}
#' }
#'
#' @examples
#' data <- list(matrix(rnorm(100), 10, 10))
#'
#' # Standard normalization used when Bernoulli likelihood is not active
#' norm <- normalizeData_nonBern(data, type = "scaleSources")
#'
#' @export


normalizeData_nonBern <- function(train, test=NULL,type="scaleOverAll") {
  if(typeof(train[[1]])=="list") { #Pairing in two modes
    V <- length(train)
    if(V==2)
      if(any(train[[1]][[1]]!=t(train[[2]][[1]]),na.rm=T))
        stop("The two sets of views must have the first view shared (transposed).")
  } else {
    train <- list(train); V <- 1
    if(!is.null(test)) test <- list(test)
  }
  trainMean <- trainSd <- list()
  for(v in 1:V) {
    trainMean[[v]] <- lapply(train[[v]],colMeans,na.rm=T)
    trainSd[[v]] <- lapply(train[[v]], function(x) rep(1,ncol(x)))
    for(m in V:length(train[[v]])) { #If V==2, skip m=1 for now
      #Center the data
      train[[v]][[m]] <- sweep(train[[v]][[m]], MARGIN=2, trainMean[[v]][[m]], "-")
      if(!is.null(test)) test[[v]][[m]] <- sweep(test[[v]][[m]], MARGIN=2, trainMean[[v]][[m]], "-")
      if(type=="center") {
        #All done
      } else if(type=="scaleFeatures") {
        trainSd[[v]][[m]] <- apply(train[[v]][[m]],2,sd,na.rm=T)
        trainSd[[v]][[m]][trainSd[[v]][[m]]==0] <- 1
      } else if(type=="scaleSources") {
        trainSd[[v]][[m]][] <- sd(c(train[[v]][[m]]),na.rm=T)
      } else if(type=="scaleOverall") { #First remove the means from each source
      } else {
        stop("Invalid normalization type specified.")
      }
      #Scale the data
      train[[v]][[m]] <- sweep(train[[v]][[m]], MARGIN=2, trainSd[[v]][[m]], "/")
      if(!is.null(test)) test[[v]][[m]] <- sweep(test[[v]][[m]], MARGIN=2, trainSd[[v]][[m]], "/")
    }
  }
  if(type=="scaleOverall") {
    s <- sd(unlist(train),na.rm=T)
    for(v in 1:V) {
      trainSd[[v]] <- lapply(train[[v]], function(x) rep(s,ncol(x)))
      for(m in 1:length(train[[v]]))
        train[[v]][[m]] <- train[[v]][[m]]/s
    }
  }
  if(V==2 & !type=="scaleOverall") { #The shared data source separately
    ov <- c(2,1) #The other mode
    #Centering
    for(v in 1:2) {
      trainMean[[v]][[1]] <- apply(train[[1]][[1]],ov[v],mean,na.rm=T)
      train[[1]][[1]] <- sweep(train[[1]][[1]], MARGIN=ov[v], trainMean[[v]][[1]], "-")
      if(!is.null(test)) test[[1]][[1]] <- sweep(test[[1]][[1]], MARGIN=ov[v], trainMean[[v]][[1]], "-")
    }
    #Scaling
    for(v in 1:2) {
      if(type=="scaleFeatures") {
        trainSd[[v]][[1]] <- apply(train[[1]][[1]],ov[v],sd,na.rm=T)
        trainSd[[v]][[1]][trainSd[[v]][[1]]==0] <- 1
      } else if(type=="scaleSources") {
        trainSd[[v]][[1]][] <- sd(c(train[[1]][[1]]),na.rm=T)
      }
      train[[1]][[1]] <- sweep(train[[1]][[1]], MARGIN=ov[v], trainSd[[v]][[1]], "/")
      if(!is.null(test)) test[[1]][[1]] <- sweep(test[[1]][[1]], MARGIN=ov[v], trainSd[[v]][[1]], "/")
    }
    train[[2]][[1]] <- t(train[[1]][[1]])
    if(!is.null(test)) test[[2]][[1]] <- t(test[[1]][[1]])
  }
  if(V==1) {
    params <- c("train","trainMean","trainSd")
    if(!is.null(test)) params <- c(params, "test")
    for(param in params)
      eval(parse(text=paste0(param," <- ",param,"[[1]]")))
  }
  return(list(train=train,test=test,trainMean=trainMean,trainSd=trainSd,
              type=type))
}

