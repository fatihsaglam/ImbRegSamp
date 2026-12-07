#' @title Data Generation Algorithm of WERCS
#'
#' @description Generation of data in WERCS algorithm.
#'
#' @param data_rare rare data set.
#' @param perc_ov percentage of oversampling.
#'
#' @details
#' To be used inside WERCS to generate data when oversampling.
#'
#' @return oversampled data.
#'
#' @author Fatih Sağlam, saglamf89@gmail.com
#'
#' @noRd


generator_WERCS <- function(data_rare, perc_ov, phi) {
  n_rare <- nrow(data_rare)
  p_rare <- ncol(data_rare) - 1
  if (n_rare == 0) {
    return(matrix(NA, nrow = 0, ncol = p_rare + 1))
  }

  n_syn <- round((perc_ov - 1) * n_rare)
  if (n_syn == 0) {
    return(matrix(NA, nrow = 0, ncol = p_rare + 1))
  }

  i_selected <- sample(1:n_rare, n_syn, replace = TRUE, prob = pmax(phi, 1e-6))

  data_syn <- data_rare[i_selected,,drop = FALSE]
  return(data_syn)
}
