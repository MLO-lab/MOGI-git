## R/project.R

#' Project a new cohort onto a trained MOGI model
#'
#' \code{project_mogi_all} applies a MOGI model fitted on a discovery cohort to
#' a new (validation) cohort. The learned loadings \code{W} are held fixed and
#' only the latent factor scores \code{X} are estimated for the new samples,
#' transferring the trained factor space to independent data without
#' re-training.
#'
#' @details
#' All modalities are concatenated into a single system, since the latent
#' scores \code{X} are shared across modalities. Given fixed loadings \code{W}
#' and noise precisions \eqn{\tau}, the factor scores are obtained as the
#' closed-form posterior mean
#' \deqn{X = Y \, \mathrm{diag}(\tau) \, W^\top
#'          (W \, \mathrm{diag}(\tau) \, W^\top + I)^{-1}.}
#'
#' Two modes are available:
#' \describe{
#'   \item{\code{"frozen"}}{Both \code{W} and \eqn{\tau} are held fixed at their
#'     trained values; \code{X} is computed in one step. Purest transfer of the
#'     trained model; recommended as the primary analysis.}
#'   \item{\code{"refit"}}{\code{W} is frozen but \eqn{\tau} is re-estimated from
#'     the new cohort's residuals, alternating updates of \code{X} and
#'     \eqn{\tau} until \eqn{\tau} converges. Useful when the validation cohort
#'     has different noise characteristics; best reported as a robustness check.}
#' }
#'
#' Features are matched between the trained model and the new data by name, so
#' both must use the same feature identifiers.
#'
#' @param Y_list_new Named list of data matrices for the new cohort, one per
#'   modality, with names matching \code{names(object$groups)}. Each matrix is
#'   samples \eqn{\times} features, with feature names as column names.
#' @param object A fitted MOGI result (must contain \code{groups}, \code{tau}, and
#'   the fitted MOFA object \code{sorted_rescored_MOFAobject} holding the
#'   loadings in \code{@expectations$W}).
#' @param mode Either \code{"frozen"} (freeze \code{W} and \eqn{\tau}) or
#'   \code{"refit"} (freeze \code{W}, re-estimate \eqn{\tau}).
#' @param alpha_0t,beta_0t Shape and rate of the Gamma prior on \eqn{\tau},
#'   used only in \code{"refit"} mode. Defaults match \code{getDefaultOpts()}.
#' @param n_iter Maximum number of alternating iterations in \code{"refit"}.
#' @param tol Relative convergence tolerance on \eqn{\tau} in \code{"refit"}.
#'
#' @return A list with:
#' \describe{
#'   \item{X}{Factor scores for the new samples (samples \eqn{\times} factors).}
#'   \item{tau}{Noise precisions used (frozen, or re-estimated in \code{"refit"}).}
#' }
#'
#' @seealso \code{\link{mogi}}
#'
#' @examples
#' \dontrun{
#'   ## Sanity check: project discovery data onto its own model.
#'   proj1 <- project_mogi_all(data_norm$train, resMogi, mode = "frozen")
#'
#'   ## Validation cohort:
#'   val <- project_mogi_all(Y_list_validation, resMogi, mode = "frozen")
#'   X_val <- val$X
#' }
#'
#' @importFrom stats setNames
#' @export
project_mogi_all <- function(Y_list_new, object,
                             mode = c("frozen", "refit"),
                             alpha_0t = 10, beta_0t = 10,
                             n_iter = 50, tol = 1e-6) {
  mode <- match.arg(mode, choices = c("frozen", "refit"))
  gr <- object$groups; mods <- names(gr)

  if(!is.null(object$sorted_rescored_MOFAobject)){
    MOFAobject=object$sorted_rescored_MOFAobject
  }
  else if(!is.null(object$sorted_MOFAobject)){
    MOFAobject=object$sorted_MOFAobject
  } else {
    MOFAobject=object$MOFAobject
  }
  ## --- align each modality by feature name, then concatenate ---
  Wl <- tl <- Yl <- list()
  for (m in mods) {
    #W_m    <- res$W_mean[gr[[m]], , drop = FALSE]           # rownames = features
    W_m    <- MOFAobject@expectations$W[[m]]
    tau_m  <- setNames(object$tau[gr[[m]]], rownames(W_m))
    common <- intersect(rownames(W_m), colnames(Y_list_new[[m]]))
    message(sprintf("%s: %d/%d features matched", m, length(common), nrow(W_m)))
    Wl[[m]] <- W_m[common, , drop = FALSE]
    tl[[m]] <- tau_m[common]
    Yl[[m]] <- Y_list_new[[m]][, common, drop = FALSE]
  }
  W   <- do.call(rbind, Wl)                  # D_total x K
  tau <- unlist(tl, use.names = FALSE)       # length D_total
  Y   <- do.call(cbind, Yl)                  # N x D_total  (columns aligned to W rows)

  N <- nrow(Y); na_mask <- is.na(Y); hasNA <- any(na_mask)
  update_X <- function(tau) {
    K=ncol(W)
    covX <- solve(diag(1, K) + crossprod(W * sqrt(tau)))
    Yz <- Y; if (hasNA) Yz[na_mask] <- 0
    Yz %*% (W * tau) %*% covX
  }

  if (mode == "frozen") {
    X <- update_X(tau)                        # ONE shot, all modalities
  } else {
    prev <- tau
    for (it in seq_len(n_iter)) {
      X <- update_X(tau)
      R <- Y - tcrossprod(X, W)
      if (hasNA) { ss <- colSums(R^2, na.rm = TRUE); nobs <- colSums(!na_mask)
      tau <- (alpha_0t + nobs/2) / (beta_0t + ss/2) }
      else       { ss <- colSums(R^2);              tau <- (alpha_0t + N/2)   / (beta_0t + ss/2) }
      if (max(abs(tau - prev) / (prev + 1e-8)) < tol) break
      prev <- tau
    }
  }
  rownames(X) <- rownames(Y); colnames(X) <- colnames(W)
  list(X = X, tau = tau)
}
