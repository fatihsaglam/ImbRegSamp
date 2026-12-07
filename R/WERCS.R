#' @title WERCS
#'
#' @description \code{WERCS} applies weighted undersampling and oversampling to
#' imbalanced regression data sets.
#'
#' @param x feature matrix or dataframe. Only numeric variables for now.
#' @param y target variable.
#' @param phi Relevance values for each sample. Default is NULL. If NULL,
#' inverse of kernel density estimation is used.
#' @param thresh_rel threshold to determine rare values. Default is NULL, which
#' means that no threshold is used, as in the paper. See details.
#' @param O number of replicated samples, as a proportion of the sample size.
#' Default is 0.5. Not used if \code{thresh_rel} is given.
#' @param U number of draws for removing samples, as a proportion of the sample
#' size. Default is 0.5. Not used if \code{thresh_rel} is given.
#' @param perc_ov_lower percentage of oversampling of lower rare samples. If
#' NULL, it is automatically determined by algorithm. Cannot be lower than 1.
#' Only used if \code{thresh_rel} is given.
#' @param perc_ov_upper percentage of oversampling of upper rare samples. If
#' NULL, it is automatically determined by algorithm. Cannot be lower than 1.
#' Only used if \code{thresh_rel} is given.
#' @param perc_un percentage of undersampling of non-rare samples. If NULL, it
#' is automatically determined by algorithm. Cannot be higher than 1. Only used
#' if \code{thresh_rel} is given.
#' @param rel_method method for relevance function. Default is "PCHIP". Choices
#' are "PCHIP" and "density". Ignored if phi is given.
#' @param verbose prints details.
#' @param ... relevance function settings.
#'
#' @details
#' WERCS (Branco et al., 2019) does not divide the data into rare and not rare
#' samples. All samples can be replicated or removed. Replicated samples are
#' drawn with weights \eqn{\phi} and removed samples with weights
#' \eqn{1 - \phi}. Both are drawn with replacement, as in the UBL package of the
#' authors, so the number of removed samples is lower than \eqn{U \times n}. The
#' groups in the output are only labels. They are based on a threshold of 0.5, and
#' replicated not rare samples are called "notRareSyn".
#'
#' If \code{thresh_rel} is given, lower rare, not rare and upper rare groups are
#' used as in \code{\link{SMOTER}}. Rare samples are replicated with weights
#' \eqn{\phi}, and not rare samples to keep are selected with weights \eqn{\phi}.
#'
#' @return an list object which includes:
#'  \item{x_new}{Balanced feature matrix}
#'  \item{y_new}{Balanced target variable}
#'  \item{groups_new}{categories of new data}
#'  \item{x_original}{original feature matrix}
#'  \item{y_original}{original target variable}
#'  \item{groups_original}{categories of original data}
#'  \item{x_syn}{Synthetic feature matrix}
#'  \item{y_syn}{Synthetic target variable}
#'  \item{phi}{relevance function values for y}
#'  \item{phi_original}{relevance function values in the order of y_original}
#'  \item{rel_model}{Details about relevance function. Can be used to calculate
#'  new relevance for test data.}
#'
#' @author Fatih Sağlam, saglamf89@gmail.com
#'
#' @references
#' Branco, Paula, Luis Torgo, and Rita P. Ribeiro. 2019. "Pre-Processing
#' Approaches for Imbalanced Distributions in Regression." Neurocomputing
#' 343: 76–99. https://doi.org/https://doi.org/10.1016/j.neucom.2018.11.100.
#'
#' @examples
#' x <- rnorm(100)
#' err <- rnorm(100)
#' y <- 2 + x^2 + err
#'
#' m_WERCS <- WERCS(x = x, y = y)
#'
#' plot(x, y)
#' plot(m_WERCS$x_new, m_WERCS$y_new)
#'
#' @importFrom stats median
#'
#' @rdname WERCS
#' @export

WERCS <- function(x,
                 y,
                 phi = NULL,
                 thresh_rel = NULL,
                 perc_ov_lower = NULL,
                 perc_ov_upper = NULL,
                 perc_un = NULL,
                 rel_method = "PCHIP",
                 verbose = FALSE,
                 O = 0.5,
                 U = 0.5,
                 ...) {

  data <- as.matrix(cbind(x, y))
  n <- nrow(data)
  p <- ncol(data) - 1

  ### without a threshold, groups are only labels
  use_groups <- !is.null(thresh_rel)
  if (!use_groups) {
    thresh_rel <- 0.5
    if (!isTRUE(O >= 0) || !isTRUE(U >= 0)) {
      stop("O and U must be non-negative numbers")
    }
  }

  if (is.null(phi)) {
    f_rel <- get(paste0("relevance_", rel_method))
    m_rel <- f_rel(y = y, ...)
    phi <- m_rel$rel
  } else {
    m_rel <- list()
    m_rel$rel_model <- list(
      method = "manual"
    )
    if (length(phi) != n) {
      stop("phi must be equal length to y")
    }
    if (!is.vector(phi)) {
      stop("phi must be vector of length y")
    }
    if (any(phi < 0)) {
      stop("phi cannot be negative")
    }
  }

  i_lowerRare <- (phi > thresh_rel & y < median(y))
  i_upperRare <- (phi > thresh_rel & y > median(y))
  i_notRare <- !(i_lowerRare | i_upperRare)

  data_notRare <- data[i_notRare, , drop = FALSE]
  n_notRare <- nrow(data_notRare)
  data_lowerRare <- data[i_lowerRare, , drop = FALSE]
  n_lowerRare <- nrow(data_lowerRare)
  data_upperRare <- data[i_upperRare, , drop = FALSE]
  n_upperRare <- nrow(data_upperRare)

  data_original <- rbind(
    data_lowerRare,
    data_notRare,
    data_upperRare
  )

  groups_original <- c(rep("lowerRare", nrow(data_lowerRare)),
                       rep("notRare", nrow(data_notRare)),
                       rep("upperRare", nrow(data_upperRare)))
  groups_original <- as.factor(groups_original)

  if (!use_groups) {
    if (any(phi > 1 + 1e-8)) {
      stop("phi must be between 0 and 1")
    }
    w <- pmin(pmax(phi, 0), 1)
    i_ov <- i_un <- integer(0)
    if (all(w == 0)) {
      warning("All relevance values are zero, the data are not changed.",
              call. = FALSE)
    } else {
      i_ov <- sample(1:n, floor(O * n), replace = TRUE, prob = w)
      if (any(w < 1)) {
        i_un <- sample(1:n, floor(U * n), replace = TRUE, prob = 1 - w)
      }
    }
    i_keep <- setdiff(c(which(i_lowerRare), which(i_notRare), which(i_upperRare)),
                      i_un)
    if (verbose) {
      cat("replicated:", length(i_ov), "| removed:", n - length(i_keep), "\n")
    }

    data_syn <- data[i_ov, , drop = FALSE]
    data_new <- rbind(data[i_keep, , drop = FALSE], data_syn)
    labels_keep <- ifelse(i_lowerRare, "lowerRare",
                          ifelse(i_upperRare, "upperRare", "notRare_undersampled"))
    labels_syn <- ifelse(i_lowerRare, "lowerSyn",
                         ifelse(i_upperRare, "upperSyn", "notRareSyn"))
    groups_new <- as.factor(unname(c(labels_keep[i_keep], labels_syn[i_ov])))

    return(list(
      x_new = data_new[, 1:p, drop = p == 1],
      y_new = data_new[, p + 1],
      groups_new = groups_new,
      x_original = data_original[, 1:p, drop = p == 1],
      y_original = data_original[, p + 1],
      groups_original = groups_original,
      x_syn = data_syn[, 1:p, drop = p == 1],
      y_syn = data_syn[, p + 1],
      phi = phi,
      phi_original = c(phi[i_lowerRare], phi[i_notRare], phi[i_upperRare]),
      rel_model = m_rel$rel_model
    ))
  }

  n_effbump <- sum(n_notRare > 0,
                   n_lowerRare > 0,
                   n_upperRare > 0)

  if (is.null(perc_ov_lower)) {
    perc_ov_lower <- n / n_effbump / n_lowerRare
    if (perc_ov_lower < 1) {
      perc_ov_lower <- 1
    }
  } else {
    if (perc_ov_lower < 1) {
      perc_ov_lower <- 1
    }
  }
  if (is.null(perc_ov_upper)) {
    perc_ov_upper <- n / n_effbump / n_upperRare
    if (perc_ov_upper < 1) {
      perc_ov_upper <- 1
    }
  } else {
    if (perc_ov_upper < 1) {
      perc_ov_upper <- 1
    }
  }
  if (is.null(perc_un)) {
    perc_un <- n / n_effbump / n_notRare
    if (perc_un > 1) {
      perc_un <- 1
    }
  } else {
    if (perc_un > 1) {
      perc_un <- 1
    }
  }


  if (verbose) {
    cat(
      "perc_ov_lower:",
      perc_ov_lower,
      "| perc_ov_upper:",
      perc_ov_upper,
      "| perc_un:",
      perc_un,
      "\n"
    )
    cat(
      "n_lowerRare:",
      n_lowerRare,
      "| n_upperRare:",
      n_upperRare,
      "| n_notRare:",
      n_notRare,
      "\n"
    )
  }

  ### undersampling ###
  i_notRare_undersampled <-
    sample(1:n_notRare, round(n_notRare * perc_un), prob = pmax(phi[i_notRare], 1e-6))
  data_notRare_undersampled <-
    data_notRare[i_notRare_undersampled, , drop = FALSE]
  ### undersampling finished ###

  data_lowerSyn <-
    generator_WERCS(data_rare = data_lowerRare,
                  perc_ov = perc_ov_lower, phi = phi[i_lowerRare])
  data_upperSyn <-
    generator_WERCS(data_rare = data_upperRare,
                  perc_ov = perc_ov_upper, phi = phi[i_upperRare])

  data_syn <- rbind(data_lowerSyn,
                    data_upperSyn)
  data_new <- rbind(data_notRare_undersampled,
                    data_lowerSyn,
                    data_upperSyn,
                    data_lowerRare,
                    data_upperRare)
  groups_new <- c(rep("notRare_undersampled", nrow(data_notRare_undersampled)),
                  rep("lowerSyn", nrow(data_lowerSyn)),
                  rep("upperSyn", nrow(data_upperSyn)),
                  rep("lowerRare", nrow(data_lowerRare)),
                  rep("upperRare", nrow(data_upperRare)))
  groups_new <- as.factor(groups_new)

  results <- list(
    x_new = data_new[, 1:p, drop = p == 1],
    y_new = data_new[, p + 1],
    groups_new = groups_new,
    x_original = data_original[, 1:p, drop = p == 1],
    y_original = data_original[, p + 1],
    groups_original = groups_original,
    x_syn = data_syn[, 1:p, drop = p == 1],
    y_syn = data_syn[, p + 1],
    phi = phi,
    phi_original = c(phi[i_lowerRare], phi[i_notRare], phi[i_upperRare]),
    rel_model = m_rel$rel_model
  )

  return(results)
}
