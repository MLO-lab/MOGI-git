#' Check consistency between inferred factors and prior pathway structure
#'
#' \code{checkNonOverwritten} evaluates whether inferred latent factors are
#' consistent with the prior biological pathway structure used to inform the
#' model.
#'
#' The function performs enrichment analysis (using MOFA2-based factor
#' enrichment) for the first \eqn{k} factors and compares the enriched
#' pathways against the prior gene sets used to construct the model weights.
#'
#' A factor is considered *non-overwritten* if its enriched pathways include
#' the target (prior-informed) pathway in both directions of association.
#' Otherwise, the factor is considered *overwritten*, meaning the learned
#' structure deviates from the prior pathway information.
#'
#' @param k Number of latent factors to evaluate (from 1 to k).
#'
#' @param object A trained MOGI model object returned by \code{\link{mogi}},
#'   containing an embedded \code{MOFA2} object used for enrichment analysis.
#'
#' @param view A character string or integer specifying the data view to use
#'   for enrichment.
#'
#' @param alpha Significance threshold used for enrichment testing.
#'
#' @param mingene Minimum number of genes required for pathway enrichment
#'   analysis (default is 10).
#'
#' @return A logical vector of length \eqn{k}, where each element indicates
#' whether the corresponding factor is consistent with the prior pathway
#' information:
#' \itemize{
#'   \item \code{TRUE}: the factor is consistent with the prior structure
#'     (not overwritten).
#'   \item \code{FALSE}: the factor is inconsistent with the prior structure
#'     (overwritten).
#' }
#'
#' @details
#' This function uses MOFA2 enrichment results to evaluate whether the learned
#' factors preserve the biological pathway structure encoded in the model
#' priors. It is primarily intended as a diagnostic tool to assess whether
#' pathway-informed structure has been retained during inference.
#'
#' @examples
#' # check first 5 factors
#' # checkNonOverwritten(k=5, resMOGI, view = "exp", alpha = 0.05, mingene=10)
#'
#' @export
checkNonOverwritten<-function(k,object,view= "exp",alpha,mingene=10){
  if(is.null(object$sorted_MOFAobject)){
    MOFAobject=object$MOFAobject
  } else {
    MOFAobject=object$sorted_MOFAobject
  }
  binary_matrix=object$opts$binary_genesets
  set.seed(123)
  res.positive <- MOFA2::run_enrichment(MOFAobject,
                                        factors = 1:k,
                                        feature.sets = binary_matrix,
                                        view = view,
                                        sign = "positive",
                                        statistical.test = "permutation",
                                        min.size = 5,
                                        alpha = alpha)

  res.negative <- MOFA2::run_enrichment(MOFAobject,
                                        factors = 1:k,
                                        feature.sets = binary_matrix,
                                        view = view,
                                        sign = "negative",
                                        statistical.test = "permutation",
                                        min.size = 5,
                                        alpha = alpha)

  # resAll <- run_enrichment(MOFAobject,
  #                          factors = 1:k,
  #                          feature.sets = binary_matrix,
  #                          view = view,
  #                          sign = "all",
  #                          statistical.test = "permutation",
  #                          min.size = mingene,
  #                          alpha = alpha)
  #

  # sigall=resAll$sigPathways

  sigpos=res.positive$sigPathways
  signeg=res.negative$sigPathways


  # nonOverWrittenAll=vector(mode = "logical",
  #                          length = k)
  #

  nonOverWrittenPos=vector(mode = "logical",
                           length = k)

  nonOverWrittenNeg=vector(mode = "logical",
                           length = k)


  subMat2=MOFAobject@expectations$Z$group1[,1:k]
  # for(i in 1:k){
  #   if (colnames(subMat2)[i] %in% sigall[[i]])
  #     nonOverWrittenAll[i]=T
  # }

  for(i in 1:k){
    if (colnames(subMat2)[i] %in% sigpos[[i]])
      nonOverWrittenPos[i]=T
  }
  for(i in 1:k){
    if (colnames(subMat2)[i] %in% signeg[[i]])
      nonOverWrittenNeg[i]=T
  }

  nonOverWritten=nonOverWritten <- nonOverWrittenPos | nonOverWrittenNeg
  #nonOverWritten=rbind(nonOverWrittenAll,nonOverWrittenPos,nonOverWrittenNeg)
  #nonOverWritten=rbind(nonOverWrittenAll)
  names(nonOverWritten)=colnames(subMat2)
  #rownames(nonOverWritten)=c("all","pos","neg")
  return(nonOverWritten)
}
