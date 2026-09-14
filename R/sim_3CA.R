#' Simulate Contrastive Cross Covariance Analysis Data
#'
#' Simulates data for a contrastive cross covariance analysis scenario. Computes clustering performance using standard CCA and
#' contrastive CCA approaches.
#'
#' @param nt Integer. Number of target samples (default 200).
#' @param na Integer. Number of ancillary samples (default 200).
#' @param p Integer. Number of X features (default 100).
#' @param q Integer. Number of Y features (default 100).
#' @param mu Numeric. Signal strength parameter (default 1.0).
#' @param theta Numeric. Noise variance parameter for the shared (cross-modal) nuisance factor (default 400).
#' @param eta_true Numeric. True signal-to-noise ratio for the shared nuisance factor (default 2.5).
#' @param theta2 Numeric. Variance of the additional modality-specific nuisance factor (default 0, i.e. off).
#'   This factor uses an independent score and an independent random direction in each of the four
#'   blocks (X-target, X-ancillary, Y-target, Y-ancillary), so it is uncorrelated across modalities
#'   (contributing nothing to \eqn{Cov(X,Y)} in expectation, leaving 3CA unaffected) and its
#'   target/ancillary covariance contributions are not proportional to one another (different random
#'   directions, not merely different scale), so no single \eqn{\eta} can cancel it from a single
#'   modality's own covariance. This is what makes single-modality cPCA fail here while 3CA succeeds;
#'   set to 0 to recover the original (single-shared-factor) simulation.
#' @param repetition Integer. Number of simulation repetitions (default 50).
#' @param eta Contrast parameter rule. A numeric vector of length > 1 is the candidate grid
#'   handed to \code{\link{eta_tuning_bimodal}} (bimodal) / \code{\link{eta_tuning_general}}
#'   (single-modality cPCA baselines), which is the default. A single number is used
#'   directly. \code{"ratio"} instead uses the spectral-scale estimator
#'   \eqn{\lambda_1(S_t)/\lambda_1(S_a)}, which is recorded in the \code{Eta_Ratio} column of
#'   the output either way.
#' @param km_cluster Integer. Number of reference (nuisance) clusters used by the tuning algorithm.
#' @param ckm_cluster Integer. Number of contrastive clusters used by the tuning algorithm.
#'
#' @return A data frame with columns: Iteration, ARI_Target, ARI_Contrastive, ARI_cPCA_X,
#'   ARI_cPCA_Y, Eta_Est, Eta_Ratio. \code{ARI_cPCA_X}/\code{ARI_cPCA_Y} are the single-modality
#'   contrastive PCA baselines run on X alone / Y alone, ignoring the other modality.
#'
#' @importFrom mclust adjustedRandIndex
#' @importFrom stats cov
#' @importFrom stats dist
#' @importFrom stats kmeans
#' @export
#' @examples
#' # See vignettes/ContrastiveSpectralClustering.Rmd for example usage.
sim_3CA <- function(nt = 200, na = 200, p = 100, q = 100, mu = 1.0,
                            theta = 400, eta_true = 2.5, theta2 = 0, repetition = 50,
                            eta = seq(0.1, 6, 0.1), km_cluster = 2, ckm_cluster = 2){
  res_df <- data.frame()

  # use the raw mu for every feature
  M <- matrix(rep(c(mu, -mu), each = p), nrow = 2, byrow = TRUE)
  N <- matrix(rep(c(mu, -mu), each = q), nrow = 2, byrow = TRUE)

  # Dense nuisance directions: shared cross-modal factor (wx, wy, same score in both
  # modalities and both groups up to the eta_true scaling)
  wx <- runif(p, -1, 1); wx <- wx / sqrt(sum(wx^2))
  wy <- runif(q, -1, 1); wy <- wy / sqrt(sum(wy^2))
  # modality-specific nuisance directions: independent draw per modality x group, so
  # they are NOT proportional to one another across groups (breaks single-eta
  # cancellation within one modality) and are independent across modalities (vanishes
  # from the cross-covariance in expectation)
  wx_t <- runif(p, -1, 1); wx_t <- wx_t / sqrt(sum(wx_t^2))
  wx_a <- runif(p, -1, 1); wx_a <- wx_a / sqrt(sum(wx_a^2))
  wy_t <- runif(q, -1, 1); wy_t <- wy_t / sqrt(sum(wy_t^2))
  wy_a <- runif(q, -1, 1); wy_a <- wy_a / sqrt(sum(wy_a^2))

  # explicit scalar coefficients, matching the manuscript's tau_{X,r}, tau_{Y,r} (shared
  # factor) and rho_{X,r}, rho_{Y,r} (modality-specific factor) notation literally --
  # z/xi below are standard normal, and each term is tau*z*delta^T or rho*xi*gamma^T
  tau_Xa <- sqrt(theta);          tau_Xt <- sqrt(eta_true * theta)
  tau_Ya <- sqrt(theta);          tau_Yt <- sqrt(eta_true * theta)
  rho_Xa <- sqrt(theta2); rho_Xt <- sqrt(theta2); rho_Ya <- sqrt(theta2); rho_Yt <- sqrt(theta2)

  for (repe in 1:repetition) {
    labels <- sample(1:2, nt, replace = TRUE)
    L <- unname(model.matrix(~ factor(labels) - 1))

    z_a <- rnorm(na, 0, 1); z_t <- rnorm(nt, 0, 1)
    # independent modality-specific nuisance scores (four independent standard normal draws)
    xi_Xa <- rnorm(na, 0, 1); xi_Xt <- rnorm(nt, 0, 1)
    xi_Ya <- rnorm(na, 0, 1); xi_Yt <- rnorm(nt, 0, 1)

    Xa <- tau_Xa * z_a %*% t(wx) + rho_Xa * xi_Xa %*% t(wx_a) + matrix(rnorm(na * p), na, p)
    Ya <- tau_Ya * z_a %*% t(wy) + rho_Ya * xi_Ya %*% t(wy_a) + matrix(rnorm(na * q), na, q)

    Xt <- L %*% M + tau_Xt * z_t %*% t(wx) + rho_Xt * xi_Xt %*% t(wx_t) + matrix(rnorm(nt * p), nt, p)
    Yt <- L %*% N + tau_Yt * z_t %*% t(wy) + rho_Yt * xi_Yt %*% t(wy_t) + matrix(rnorm(nt * q), nt, q)

    Xt <- scale(Xt, scale=FALSE); Yt <- scale(Yt, scale=FALSE)
    Xa <- scale(Xa, scale=FALSE); Ya <- scale(Ya, scale=FALSE)

    # spectral-scale estimator, recorded in every run for reference
    eta_ratio <- svd(cov(Xt, Yt))$d[1] / svd(cov(Xa, Ya))$d[1]

    # contrast parameter actually used
    if(identical(eta, "ratio")){eta_est <- eta_ratio}
    else if(length(eta) > 1){
      eta_est <- eta_tuning_bimodal(Xt = Xt, Yt = Yt, Xa = Xa, Ya = Ya,
                                    eta_range = eta, plot = FALSE,
                                    sparse_ctst = NULL, sparse_trt = NULL,
                                    reference = "target", num_comps = 1,
                                    km_cluster = km_cluster,
                                    ckm_cluster = ckm_cluster)$eta_opt
    }
    else{eta_est <- eta}

    CCA_trt <- svd(cov(Xt, Yt))
    score_trt <- cbind(Xt %*% CCA_trt$u[,1], Yt %*% CCA_trt$v[,1])
    ari_trt <- adjustedRandIndex(kmeans(score_trt, centers = 2, nstart = 10)$cluster, labels)

    C <- cov(Xt, Yt) - eta_est * cov(Xa, Ya)
    CCA_ctst <- svd(C)
    score_ctst <- cbind(Xt %*% CCA_ctst$u[,1], Yt %*% CCA_ctst$v[,1])
    ari_ctst <- adjustedRandIndex(kmeans(score_ctst, centers = 2, nstart = 10)$cluster, labels)

    # single-modality contrastive PCA baselines: X alone, and Y alone, each ignorant
    # of the other modality's data, to test whether pairing modalities is actually
    # necessary (it is not, for the original shared-factor-only DGP; theta2 > 0 is
    # designed to make it necessary). Only the TOP component is used for clustering
    # below (eigen()$vectors[,1]), matching the clust_comps=1 convention already
    # established in sim_CSC/sim_sCSC for Section 6.1 (ckm_cluster=2 there too, so
    # clust_comps = ckm_cluster-1 = 1) -- this is the same fixed analysis protocol
    # applied to every method, not a choice tuned after seeing which component
    # happens to recover the true labels.
    if(length(eta) > 1){
      eta_est_x <- eta_tuning_general(Xt = Xt, Xa = Xa, eta_range = eta, plot = FALSE,
                                       sparse_trt = NULL, sparse_ctst = NULL,
                                       km_cluster = km_cluster, ckm_cluster = ckm_cluster)$eta_opt
      eta_est_y <- eta_tuning_general(Xt = Yt, Xa = Ya, eta_range = eta, plot = FALSE,
                                       sparse_trt = NULL, sparse_ctst = NULL,
                                       km_cluster = km_cluster, ckm_cluster = ckm_cluster)$eta_opt
    } else if(identical(eta, "ratio")){
      eta_est_x <- eigen(cov(Xt))$values[1] / eigen(cov(Xa))$values[1]
      eta_est_y <- eigen(cov(Yt))$values[1] / eigen(cov(Ya))$values[1]
    } else{eta_est_x <- eta_est_y <- eta}

    cU_x <- eigen(cov(Xt) - eta_est_x * cov(Xa))$vectors[,1]
    score_cpca_x <- Xt %*% cU_x
    ari_cpca_x <- adjustedRandIndex(kmeans(matrix(score_cpca_x, ncol = 1), centers = 2, nstart = 10)$cluster, labels)

    cU_y <- eigen(cov(Yt) - eta_est_y * cov(Ya))$vectors[,1]
    score_cpca_y <- Yt %*% cU_y
    ari_cpca_y <- adjustedRandIndex(kmeans(matrix(score_cpca_y, ncol = 1), centers = 2, nstart = 10)$cluster, labels)

    res_df <- rbind(res_df, data.frame(
      Iteration = repe, ARI_Target = ari_trt, ARI_Contrastive = ari_ctst,
      ARI_cPCA_X = ari_cpca_x, ARI_cPCA_Y = ari_cpca_y,
      Eta_Est = eta_est, Eta_Ratio = eta_ratio
    ))
  }
  return(res_df)
}



# #' Simulate Contrastive Cross Covariance Analysis Data
# #'
# #' Simulates data for a contrastive cross covariance analysis scenario. Computes clustering performance using standard CCA and
# #' contrastive CCA approaches.
# #'
# #' @param nt Integer. Number of target samples (default 200).
# #' @param na Integer. Number of ancillary samples (default 200).
# #' @param p Integer. Number of X features (default 100).
# #' @param q Integer. Number of Y features (default 100).
# #' @param mu Numeric. Signal strength parameter (default 1.0).
# #' @param theta Numeric. Noise variance parameter (default 400).
# #' @param eta_true Numeric. True signal-to-noise ratio (default 2.5).
# #' @param repetition Integer. Number of simulation repetitions (default 50).
# #' @param eta Contrast parameter rule. A numeric vector of length > 1 is the candidate grid
# #'   handed to \code{\link{eta_tuning_bimodal}}, which is the default. A single number is used
# #'   directly. \code{"ratio"} instead uses the spectral-scale estimator
# #'   \eqn{\lambda_1(S_t)/\lambda_1(S_a)}, which is recorded in the \code{Eta_Ratio} column of
# #'   the output either way.
# #' @param km_cluster Integer. Number of reference (nuisance) clusters used by the tuning algorithm.
# #' @param ckm_cluster Integer. Number of contrastive clusters used by the tuning algorithm.
# #'
# #' @return A data frame with columns: Iteration, ARI_Target, ARI_Contrastive, Eta_Est, Eta_Ratio
# #'
# #' @importFrom mclust adjustedRandIndex
# #' @importFrom stats cov
# #' @importFrom stats dist
# #' @importFrom stats kmeans
# #' @export
# #' @examples
# #' # See vignettes/ContrastiveSpectralClustering.Rmd for example usage.
# sim_3CA <- function(nt = 200, na = 200, p = 100, q = 100, mu = 1.0,
#                             theta = 400, eta_true = 2.5, repetition = 50,
#                             eta = seq(0.1, 6, 0.1), km_cluster = 2, ckm_cluster = 2){
#   res_df <- data.frame()
  
#   # use the raw mu for every feature
#   M <- matrix(rep(c(mu, -mu), each = p), nrow = 2, byrow = TRUE)
#   N <- matrix(rep(c(mu, -mu), each = q), nrow = 2, byrow = TRUE)
  
#   # Dense nuisance directions
#   wx <- runif(p, -1, 1); wx <- wx / sqrt(sum(wx^2))
#   wy <- runif(q, -1, 1); wy <- wy / sqrt(sum(wy^2))
  
#   for (repe in 1:repetition) {
#     labels <- sample(1:2, nt, replace = TRUE)
#     L <- unname(model.matrix(~ factor(labels) - 1))
    
#     Za <- rnorm(na, 0, sqrt(theta))
#     Zt <- rnorm(nt, 0, sqrt(eta_true * theta))
    
#     Xa <- Za %*% t(wx) + matrix(rnorm(na * p), na, p)
#     Ya <- Za %*% t(wy) + matrix(rnorm(na * q), na, q)
    
#     Xt <- L %*% M + Zt %*% t(wx) + matrix(rnorm(nt * p), nt, p)
#     Yt <- L %*% N + Zt %*% t(wy) + matrix(rnorm(nt * q), nt, q)
    
#     Xt <- scale(Xt, scale=FALSE); Yt <- scale(Yt, scale=FALSE)
#     Xa <- scale(Xa, scale=FALSE); Ya <- scale(Ya, scale=FALSE)
    
#     # spectral-scale estimator, recorded in every run for reference
#     eta_ratio <- svd(cov(Xt, Yt))$d[1] / svd(cov(Xa, Ya))$d[1]

#     # contrast parameter actually used
#     if(identical(eta, "ratio")){eta_est <- eta_ratio}
#     else if(length(eta) > 1){
#       eta_est <- eta_tuning_bimodal(Xt = Xt, Yt = Yt, Xa = Xa, Ya = Ya,
#                                     eta_range = eta, plot = FALSE,
#                                     sparse_ctst = NULL, sparse_trt = NULL,
#                                     reference = "target", num_comps = 1,
#                                     km_cluster = km_cluster,
#                                     ckm_cluster = ckm_cluster)$eta_opt
#     }
#     else{eta_est <- eta}

#     CCA_trt <- svd(cov(Xt, Yt))
#     score_trt <- cbind(Xt %*% CCA_trt$u[,1], Yt %*% CCA_trt$v[,1])
#     ari_trt <- adjustedRandIndex(kmeans(score_trt, centers = 2, nstart = 10)$cluster, labels)

#     C <- cov(Xt, Yt) - eta_est * cov(Xa, Ya)
#     CCA_ctst <- svd(C)
#     score_ctst <- cbind(Xt %*% CCA_ctst$u[,1], Yt %*% CCA_ctst$v[,1])
#     ari_ctst <- adjustedRandIndex(kmeans(score_ctst, centers = 2, nstart = 10)$cluster, labels)

#     res_df <- rbind(res_df, data.frame(
#       Iteration = repe, ARI_Target = ari_trt, ARI_Contrastive = ari_ctst,
#       Eta_Est = eta_est, Eta_Ratio = eta_ratio
#     ))
#   }
#   return(res_df)
# }


