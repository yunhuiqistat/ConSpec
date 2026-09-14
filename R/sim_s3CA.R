#' Simulate Sparse Contrastive Cross Covariance Analysis Data
#'
#' Simulates high-dimensional data for a sparse contrastive cross covariance analysis (s3CA) 
#' scenario with target and ancillary groups. Evaluates 
#' both clustering performance and feature selection accuracy using standard sparse CCA 
#' and contrastive sparse CCA approaches. The continuous nuisance variation is also 
#' simulated as a sparse signal to adequately challenge the feature selection algorithm.
#'
#' @param nt Integer. Number of target samples (default 200).
#' @param na Integer. Number of ancillary samples (default 200).
#' @param p Integer. Total number of features in modality X (default 300).
#' @param q Integer. Total number of features in modality Y (default 300).
#' @param s Integer. Number of true active signal features in each modality (sparsity level, default 20).
#' @param mu Numeric. Signal strength parameter for the cluster means (default 1.0).
#' @param theta Numeric. Variance of the dominant continuous nuisance factor (default 80).
#' @param eta_true Numeric. True scaling parameter for the nuisance variation between target and ancillary groups (default 2.5).
#' @param theta2 Numeric. Variance of the additional modality-specific sparse nuisance factor
#'   (default 0, i.e. off), living on its own disjoint feature block \code{(2s+1):(3s)}. Like in
#'   \code{\link{sim_3CA}}, this factor uses an independent score and an independent random
#'   sparse direction in each of the four (modality x group) blocks, so it contributes nothing to
#'   \eqn{Cov(X,Y)} in expectation (s3CA unaffected) but cannot be cancelled by a single \eqn{\eta}
#'   from either modality's own covariance alone (breaks single-modality scPCA). Requires
#'   \code{p, q >= 3*s}.
#' @param repetition Integer. Number of simulation repetitions (default 50).
#' @param eta Contrast parameter rule. A numeric vector of length > 1 is the candidate grid
#'   handed to \code{\link{eta_tuning_bimodal}} (bimodal) / \code{\link{eta_tuning_general}}
#'   (single-modality scPCA baselines), which is the default. A single number is used
#'   directly. \code{"ratio"} instead uses the spectral-scale estimator
#'   \eqn{\lambda_1(S_t)/\lambda_1(S_a)}, which is recorded in the \code{Eta_Ratio} column of
#'   the output either way.
#' @param km_cluster Integer. Number of reference (nuisance) clusters used by the tuning algorithm.
#' @param ckm_cluster Integer. Number of contrastive clusters used by the tuning algorithm.
#'
#' @return A data frame with columns: Iteration, ARI_Target, ARI_Contrastive, ARI_scPCA_X,
#'   ARI_scPCA_Y, TPR_Target, FPR_Target, TPR_Contrastive, FPR_Contrastive, TPR_scPCA_X,
#'   FPR_scPCA_X, TPR_scPCA_Y, FPR_scPCA_Y, Eta_Est, Eta_Ratio. \code{*_scPCA_X}/\code{*_scPCA_Y}
#'   are the single-modality sparse contrastive PCA baselines run on X alone / Y alone.
#'
#' @importFrom mclust adjustedRandIndex
#' @importFrom stats cov rnorm model.matrix kmeans
#' @importFrom PMA PMD
#' @export
#' @examples
#' # See vignettes/ContrastiveSpectralClustering.Rmd for example usage.
sim_s3CA <- function(nt = 200, na = 200, p = 300, q = 300, s = 20, mu = 1.0,
                             theta = 80, eta_true = 2.5, theta2 = 0, repetition = 50,
                             eta = seq(0.1, 6, 0.1), km_cluster = 2, ckm_cluster = 2){

  res_df <- data.frame()

  # true sparsity handed to PMD. PMD's scalar `sumabs` maps to sumabsu = sumabs*sqrt(nrow)
  # and sumabsv = sumabs*sqrt(ncol); with p == q this reproduces sumabsu = sumabsv = sqrt(s),
  # i.e. exactly the true sparsity used for the analyses below.
  sumabs_true <- sqrt(s / p)

  M <- matrix(0, nrow = 2, ncol = p)
  N <- matrix(0, nrow = 2, ncol = q)
  M[1, 1:s] <- mu; M[2, 1:s] <- -mu
  N[1, 1:s] <- mu; N[2, 1:s] <- -mu

  # shared cross-modal sparse nuisance, features (s+1):(2s)
  wx <- rep(0, p); wy <- rep(0, q)
  wx[(s+1):(2*s)] <- runif(s, 0.5, 1)
  wy[(s+1):(2*s)] <- runif(s, 0.5, 1)
  wx <- wx / sqrt(sum(wx^2)); wy <- wy / sqrt(sum(wy^2))

  # modality-specific sparse nuisance, its OWN disjoint block (2s+1):(3s); independent
  # random direction per modality x group so no single eta cancels it within one
  # modality, and independent scores across modalities so it is invisible to Cov(X,Y)
  stopifnot(p >= 3*s, q >= 3*s)
  wx_t <- rep(0, p); wx_a <- rep(0, p); wy_t <- rep(0, q); wy_a <- rep(0, q)
  wx_t[(2*s+1):(3*s)] <- runif(s, 0.5, 1); wx_t <- wx_t / sqrt(sum(wx_t^2))
  wx_a[(2*s+1):(3*s)] <- runif(s, 0.5, 1); wx_a <- wx_a / sqrt(sum(wx_a^2))
  wy_t[(2*s+1):(3*s)] <- runif(s, 0.5, 1); wy_t <- wy_t / sqrt(sum(wy_t^2))
  wy_a[(2*s+1):(3*s)] <- runif(s, 0.5, 1); wy_a <- wy_a / sqrt(sum(wy_a^2))

  # explicit scalar coefficients, matching the manuscript's tau/rho notation literally
  tau_Xa <- sqrt(theta);          tau_Xt <- sqrt(eta_true * theta)
  tau_Ya <- sqrt(theta);          tau_Yt <- sqrt(eta_true * theta)
  rho_Xa <- sqrt(theta2); rho_Xt <- sqrt(theta2); rho_Ya <- sqrt(theta2); rho_Yt <- sqrt(theta2)

  for (repe in 1:repetition) {
    labels <- sample(1:2, nt, replace = TRUE)
    L <- unname(model.matrix(~ factor(labels) - 1))

    z_a <- rnorm(na, 0, 1); z_t <- rnorm(nt, 0, 1)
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
                                    sparse_ctst = sumabs_true, sparse_trt = sumabs_true,
                                    reference = "target", num_comps = 1,
                                    km_cluster = km_cluster,
                                    ckm_cluster = ckm_cluster)$eta_opt
    }
    else{eta_est <- eta}

    sCCA_trt <- PMD(cov(Xt, Yt), type = "standard", center = FALSE,
                    sumabsu=sqrt(s), sumabsv=sqrt(s), K=1, trace=FALSE)
    u_trt <- as.numeric(sCCA_trt$u); v_trt <- as.numeric(sCCA_trt$v)

    score_trt <- cbind(Xt %*% u_trt, Yt %*% v_trt)
    ari_trt <- adjustedRandIndex(kmeans(score_trt, centers = 2, nstart = 10)$cluster, labels)

    tpr_trt <- (sum(u_trt[1:s] != 0) + sum(v_trt[1:s] != 0)) / (2*s)
    fpr_trt <- (sum(u_trt[(s+1):p] != 0) + sum(v_trt[(s+1):q] != 0)) / (p + q - 2*s)

    C <- cov(Xt, Yt) - eta_est * cov(Xa, Ya)
    sCCA_ctst <- PMD(C, type = "standard", center = FALSE,
                     sumabsu=sqrt(s), sumabsv=sqrt(s), K=1, trace=FALSE)
    u_ctst <- as.numeric(sCCA_ctst$u); v_ctst <- as.numeric(sCCA_ctst$v)

    score_ctst <- cbind(Xt %*% u_ctst, Yt %*% v_ctst)
    ari_ctst <- adjustedRandIndex(kmeans(score_ctst, centers = 2, nstart = 10)$cluster, labels)

    tpr_ctst <- (sum(u_ctst[1:s] != 0) + sum(v_ctst[1:s] != 0)) / (2*s)
    fpr_ctst <- (sum(u_ctst[(s+1):p] != 0) + sum(v_ctst[(s+1):q] != 0)) / (p + q - 2*s)

    # single-modality sparse contrastive PCA (scPCA) baselines: X alone, Y alone.
    # K=1 below (only the top sparse component is fit/used for clustering), matching
    # the clust_comps=1 convention already established in sim_CSC/sim_sCSC for
    # Section 6.1 (ckm_cluster=2 there too, so clust_comps = ckm_cluster-1 = 1) --
    # the same fixed analysis protocol applied to every method, not a choice tuned
    # after seeing which component happens to recover the true labels.
    if(length(eta) > 1){
      eta_est_x <- eta_tuning_general(Xt = Xt, Xa = Xa, eta_range = eta, plot = FALSE,
                                       sparse_trt = sumabs_true, sparse_ctst = sumabs_true,
                                       km_cluster = km_cluster, ckm_cluster = ckm_cluster)$eta_opt
      eta_est_y <- eta_tuning_general(Xt = Yt, Xa = Ya, eta_range = eta, plot = FALSE,
                                       sparse_trt = sumabs_true, sparse_ctst = sumabs_true,
                                       km_cluster = km_cluster, ckm_cluster = ckm_cluster)$eta_opt
    } else if(identical(eta, "ratio")){
      eta_est_x <- eigen(cov(Xt))$values[1] / eigen(cov(Xa))$values[1]
      eta_est_y <- eigen(cov(Yt))$values[1] / eigen(cov(Ya))$values[1]
    } else{eta_est_x <- eta_est_y <- eta}

    sPCA_x <- PMD(cov(Xt) - eta_est_x * cov(Xa), type = "standard", center = FALSE,
                  sumabs = sumabs_true, K = 1, trace = FALSE)
    u_x <- as.numeric(sPCA_x$u)
    score_x <- Xt %*% u_x
    ari_x <- adjustedRandIndex(kmeans(matrix(score_x, ncol = 1), centers = 2, nstart = 10)$cluster, labels)
    tpr_x <- sum(u_x[1:s] != 0) / s
    fpr_x <- sum(u_x[(s+1):p] != 0) / (p - s)

    sPCA_y <- PMD(cov(Yt) - eta_est_y * cov(Ya), type = "standard", center = FALSE,
                  sumabs = sumabs_true, K = 1, trace = FALSE)
    u_y <- as.numeric(sPCA_y$u)
    score_y <- Yt %*% u_y
    ari_y <- adjustedRandIndex(kmeans(matrix(score_y, ncol = 1), centers = 2, nstart = 10)$cluster, labels)
    tpr_y <- sum(u_y[1:s] != 0) / s
    fpr_y <- sum(u_y[(s+1):q] != 0) / (q - s)

    res_df <- rbind(res_df, data.frame(
      Iteration = repe,
      ARI_Target = ari_trt, ARI_Contrastive = ari_ctst,
      ARI_scPCA_X = ari_x, ARI_scPCA_Y = ari_y,
      TPR_Target = tpr_trt, FPR_Target = fpr_trt,
      TPR_Contrastive = tpr_ctst, FPR_Contrastive = fpr_ctst,
      TPR_scPCA_X = tpr_x, FPR_scPCA_X = fpr_x,
      TPR_scPCA_Y = tpr_y, FPR_scPCA_Y = fpr_y,
      Eta_Est = eta_est, Eta_Ratio = eta_ratio
    ))
  }
  return(res_df)
}
# #' Simulate Sparse Contrastive Cross Covariance Analysis Data
# #'
# #' Simulates high-dimensional data for a sparse contrastive cross covariance analysis (s3CA) 
# #' scenario with target and ancillary groups. Evaluates 
# #' both clustering performance and feature selection accuracy using standard sparse CCA 
# #' and contrastive sparse CCA approaches. The continuous nuisance variation is also 
# #' simulated as a sparse signal to adequately challenge the feature selection algorithm.
# #'
# #' @param nt Integer. Number of target samples (default 200).
# #' @param na Integer. Number of ancillary samples (default 200).
# #' @param p Integer. Total number of features in modality X (default 300).
# #' @param q Integer. Total number of features in modality Y (default 300).
# #' @param s Integer. Number of true active signal features in each modality (sparsity level, default 20).
# #' @param mu Numeric. Signal strength parameter for the cluster means (default 1.0).
# #' @param theta Numeric. Variance of the dominant continuous nuisance factor (default 80).
# #' @param eta_true Numeric. True scaling parameter for the nuisance variation between target and ancillary groups (default 2.5).
# #' @param repetition Integer. Number of simulation repetitions (default 50).
# #' @param eta Contrast parameter rule. A numeric vector of length > 1 is the candidate grid
# #'   handed to \code{\link{eta_tuning_bimodal}}, which is the default. A single number is used
# #'   directly. \code{"ratio"} instead uses the spectral-scale estimator
# #'   \eqn{\lambda_1(S_t)/\lambda_1(S_a)}, which is recorded in the \code{Eta_Ratio} column of
# #'   the output either way.
# #' @param km_cluster Integer. Number of reference (nuisance) clusters used by the tuning algorithm.
# #' @param ckm_cluster Integer. Number of contrastive clusters used by the tuning algorithm.
# #'
# #' @return A data frame with columns: Iteration, ARI_Target, ARI_Contrastive, TPR_Target, FPR_Target, TPR_Contrastive, FPR_Contrastive, Eta_Est, Eta_Ratio.
# #'
# #' @importFrom mclust adjustedRandIndex
# #' @importFrom stats cov rnorm model.matrix kmeans
# #' @importFrom PMA PMD
# #' @export
# #' @examples
# #' # See vignettes/ContrastiveSpectralClustering.Rmd for example usage.
# sim_s3CA <- function(nt = 200, na = 200, p = 300, q = 300, s = 20, mu = 1.0,
#                              theta = 80, eta_true = 2.5, repetition = 50,
#                              eta = seq(0.1, 6, 0.1), km_cluster = 2, ckm_cluster = 2){

#   res_df <- data.frame()

#   # true sparsity handed to PMD. PMD's scalar `sumabs` maps to sumabsu = sumabs*sqrt(nrow)
#   # and sumabsv = sumabs*sqrt(ncol); with p == q this reproduces sumabsu = sumabsv = sqrt(s),
#   # i.e. exactly the true sparsity used for the analyses below.
#   sumabs_true <- sqrt(s / p)
  
#   M <- matrix(0, nrow = 2, ncol = p)
#   N <- matrix(0, nrow = 2, ncol = q)
#   M[1, 1:s] <- mu; M[2, 1:s] <- -mu
#   N[1, 1:s] <- mu; N[2, 1:s] <- -mu
  
#   wx <- rep(0, p); wy <- rep(0, q)
#   wx[(s+1):(2*s)] <- runif(s, 0.5, 1) 
#   wy[(s+1):(2*s)] <- runif(s, 0.5, 1)
#   wx <- wx / sqrt(sum(wx^2)); wy <- wy / sqrt(sum(wy^2))
  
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
#                                     sparse_ctst = sumabs_true, sparse_trt = sumabs_true,
#                                     reference = "target", num_comps = 1,
#                                     km_cluster = km_cluster,
#                                     ckm_cluster = ckm_cluster)$eta_opt
#     }
#     else{eta_est <- eta}

#     sCCA_trt <- PMD(cov(Xt, Yt), type = "standard", center = FALSE,
#                     sumabsu=sqrt(s), sumabsv=sqrt(s), K=1, trace=FALSE)
#     u_trt <- as.numeric(sCCA_trt$u); v_trt <- as.numeric(sCCA_trt$v)
    
#     score_trt <- cbind(Xt %*% u_trt, Yt %*% v_trt)
#     ari_trt <- adjustedRandIndex(kmeans(score_trt, centers = 2, nstart = 10)$cluster, labels)
    
#     tpr_trt <- (sum(u_trt[1:s] != 0) + sum(v_trt[1:s] != 0)) / (2*s)
#     fpr_trt <- (sum(u_trt[(s+1):p] != 0) + sum(v_trt[(s+1):q] != 0)) / (p + q - 2*s)
    
#     C <- cov(Xt, Yt) - eta_est * cov(Xa, Ya)
#     sCCA_ctst <- PMD(C, type = "standard", center = FALSE, 
#                      sumabsu=sqrt(s), sumabsv=sqrt(s), K=1, trace=FALSE)
#     u_ctst <- as.numeric(sCCA_ctst$u); v_ctst <- as.numeric(sCCA_ctst$v)
    
#     score_ctst <- cbind(Xt %*% u_ctst, Yt %*% v_ctst)
#     ari_ctst <- adjustedRandIndex(kmeans(score_ctst, centers = 2, nstart = 10)$cluster, labels)
    
#     tpr_ctst <- (sum(u_ctst[1:s] != 0) + sum(v_ctst[1:s] != 0)) / (2*s)
#     fpr_ctst <- (sum(u_ctst[(s+1):p] != 0) + sum(v_ctst[(s+1):q] != 0)) / (p + q - 2*s)
    
#     res_df <- rbind(res_df, data.frame(
#       Iteration = repe,
#       ARI_Target = ari_trt, ARI_Contrastive = ari_ctst,
#       TPR_Target = tpr_trt, FPR_Target = fpr_trt,
#       TPR_Contrastive = tpr_ctst, FPR_Contrastive = fpr_ctst,
#       Eta_Est = eta_est, Eta_Ratio = eta_ratio
#     ))
#   }
#   return(res_df)
# }