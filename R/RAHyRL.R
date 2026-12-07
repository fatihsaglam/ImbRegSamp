#' @title Robust Hybrid Resampling Method (RA-HyRL)
#'
#' @description \code{RA-HyRL} applies undersampling and oversampling to
#' imbalanced regression data sets.
#'
#' @param x feature matrix or dataframe. Only numeric variables for now.
#' @param y target variable.
#' @param phi Relevance values for each sample. Default is NULL. If NULL,
#' inverse of kernel density estimation is used.
#' @param thresh_rel threshold to determine rare values. Default is 0.5.
#' @param perc_ov_lower percentage of oversampling of lower rare samples. If
#' NULL, it is automatically determined by algorithm. Cannot be lower than 1.
#' @param perc_ov_upper percentage of oversampling of upper rare samples. If
#' NULL, it is automatically determined by algorithm. Cannot be lower than 1.
#' @param perc_un percentage of undersampling of non-rare samples. If NULL, it
#' is automatically determined by algorithm. Cannot be higher than 1.
#' @param k_max to increase maximum number of neighbors. Determined automatically.
#' @param n_weak_learner number of weak learners for boosting. Default is 50.
#' @param type type of boosting used in noise detection. 1 is regression boosting on y, 2 is
#' classification boosting on lower rare, not rare and upper rare groups. Default is 2.
#' @param regressor weak learner when type is 1. "lm" or "rpart". Default is "lm".
#' @param lr learning rate when type is 1. Default is 1.
#' @param loss loss function when type is 1. "linear", "square" or "exponential". Default
#' is "linear".
#' @param rel_method method for relevance function. Default is "PCHIP". Choices
#' are "PCHIP" and "density". Ignored if phi is given.
#' @param verbose prints details.
#' @param ... relevance function settings.
#'
#' @details
#' Despite its name, it can both undersample and oversample imbalanced data sets. It is
#' used to better estimate the rare values in regression. Algorithm is influenced from
#' Sağlam & Cengiz (2022). There are three classes: lower rare, not rare and upper
#' rare. Lower rare class is samples that satisfy \eqn{\phi > treshold} and
#' \eqn{y < \tilde{y}}. Upper rare class is samples that satisfy
#' \eqn{\phi > treshold} and \eqn{y > \tilde{y}}. Other samples are considered
#' as not rare. \eqn{\tilde{y}} is median of \eqn{y}. Undersampling is applied weighted by
#' \eqn{\phi} to noisy non-rare samples.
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
#' @references
#' Sağlam, F., & Cengiz, M. A. (2022). A novel SMOTE-based resampling technique
#' trough noise detection and the boosting procedure. Expert Systems with
#' Applications, 200, 117023.
#'
#' @author Fatih Sağlam, saglamf89@gmail.com
#'
#' @examples
#' x <- rnorm(100)
#' err <- rnorm(100)
#' y <- 2 + x^2 + err
#'
#' m_RAHyRL <- RAHyRL(x = x, y = y)
#'
#' plot(x, y)
#' plot(m_RAHyRL$x_new, m_RAHyRL$y_new)
#'
#' @importFrom ks kde
#' @importFrom stats bw.ucv
#' @importFrom stats median
#'
#' @rdname RAHyRL
#' @export

RAHyRL <-
  function(x,
           y,
           thresh_rel = 0.5,
           phi = NULL,
           type = 2,
           perc_ov_lower = NULL,
           perc_ov_upper = NULL,
           perc_un = NULL,
           k_max = NULL,
           n_weak_learner = 50,
           rel_method = "PCHIP",
           regressor = "lm",
           lr = 1,
           loss = "linear",
           verbose = FALSE,
           ...) {
    data <- as.matrix(cbind(x, y))
    n <- nrow(data)
    p <- ncol(data) - 1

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

    data_lowerRare <- data[i_lowerRare, , drop = FALSE]
    n_lowerRare <- nrow(data_lowerRare)
    data_notRare <- data[i_notRare, , drop = FALSE]
    n_notRare <- nrow(data_notRare)
    data_upperRare <- data[i_upperRare, , drop = FALSE]
    n_upperRare <- nrow(data_upperRare)

    phi_lowerRare <- phi[i_lowerRare]
    phi_notRare <- phi[i_notRare]
    phi_upperRare <- phi[i_upperRare]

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

    if (n_lowerRare == 0 & n_upperRare == 0) {
      results <- list(
        x_new = x,
        y_new = y,
        groups_new = NULL,
        x_original = x,
        y_original = y,
        groups_original = NULL,
        x_syn = NULL,
        y_syn = NULL,
        nl_original = NULL,
        w = NULL,
        noise_ratio = NULL,
        phi = phi,
        phi_original = phi,
        rel_model = m_rel$rel_model
      )

      return(results)
    }

    data_original <- rbind(
      data_lowerRare,
      data_notRare,
      data_upperRare
    )
    class_lowerRare <- "lowerRare"
    class_notRare <- "notRare"
    class_upperRare <- "upperRare"
    z <- c(rep(class_lowerRare, nrow(data_lowerRare)),
           rep(class_notRare, nrow(data_notRare)),
           rep(class_upperRare, nrow(data_upperRare)))
    z <- factor(z, levels = c(class_lowerRare, class_notRare, class_upperRare))
    phi <- c(phi_lowerRare, phi_notRare, phi_upperRare)

    # class_rare <- "rare"
    # class_notRare <- "notRare"
    # z <-
    #   as.factor(c(rep(class_rare, n_lowerRare), rep(class_notRare, n_notRare), rep(class_rare, n_upperRare)))
    x <- data_original[,1:p, drop = FALSE]
    y <- data_original[,p + 1]

    if (type == 1) {
      w <-
        boosted_weights_regression(
          x = x,
          y = y,
          n_iter = n_weak_learner,
          regressor = regressor,
          lr = lr,
          loss = loss
        )
    } else if (type == 2) {
      w <-
        boosted_weights(x = x, y = z, n_iter = n_weak_learner)
    }

    w <- w
    w <- w/sum(w)

    w_lowerRare <- w[z == class_lowerRare]
    w_notRare <- w[z == class_notRare]
    w_upperRare <- w[z == class_upperRare]

    T_lowerRare <- (1/(3*n_lowerRare))
    T_notRare <- (1/(3*n_notRare))
    T_upperRare <- (1/(3*n_upperRare))

    # T_lowerRare <- T_lowerRare/(n*sum(T_lowerRare, T_notRare, T_upperRare))
    # T_notRare <- T_notRare/(n*sum(T_lowerRare, T_notRare, T_upperRare))
    # T_upperRare <- T_upperRare/(n*sum(T_lowerRare, T_notRare, T_upperRare))

    nl_lowerRare <- ifelse(w_lowerRare > T_lowerRare, "noise", "notNoise")
    nl_notRare <- ifelse(w_notRare > T_notRare, "noise", "notNoise")
    nl_upperRare <- ifelse(w_upperRare > T_upperRare, "noise", "notNoise")

    n_lowerRare_noise <- sum(nl_lowerRare == "noise")
    n_notRare_noise <- sum(nl_notRare == "noise")
    n_upperRare_noise <- sum(nl_upperRare == "noise")

    n_lowerRare_notNoise <- sum(nl_lowerRare == "notNoise")
    n_notRare_notNoise <- sum(nl_notRare == "notNoise")
    n_upperRare_notNoise <- sum(nl_upperRare == "notNoise")

    data_lowerRare_noise <- data_lowerRare[nl_lowerRare == "noise", , drop = FALSE]
    data_notRare_noise <-
      data_notRare[nl_notRare == "noise", , drop = FALSE]
    data_upperRare_noise <- data_upperRare[nl_upperRare == "noise", , drop = FALSE]

    data_lowerRare_notNoise <-
      data_lowerRare[nl_lowerRare == "notNoise", , drop = FALSE]
    data_notRare_notNoise <-
      data_notRare[nl_notRare == "notNoise", , drop = FALSE]
    data_upperRare_notNoise <-
      data_upperRare[nl_upperRare == "notNoise", , drop = FALSE]

    ### undersampling ####
    nl_original <- as.factor(c(nl_lowerRare, nl_notRare, nl_upperRare))

    z_notNoise <- z[nl_original != "noise"]

    # z_notNoise <- as.factor(c(rep(class_rare, nrow(data_rare_notNoise)),
    #                           rep(class_notRare, nrow(data_notRare_notNoise))))

    data_notNoise <- rbind(
      data_lowerRare_notNoise,
      data_notRare_notNoise,
      data_upperRare_notNoise
    )

    k_max_notRare <- 1

    NN <-
      knnx.index(data = data_notNoise[, 1:p, drop = FALSE],
                 query = data_notRare[, 1:p, drop = FALSE],
                 k = k_max_notRare + 1)
    NN_temp <- matrix(data = NA,
                      nrow = n_notRare,
                      ncol = k_max_notRare)
    NN_temp[nl_notRare == "noise",] <-
      NN[nl_notRare == "noise", -(k_max_notRare + 1)]
    NN_temp[nl_notRare == "notNoise",] <- NN[nl_notRare == "notNoise", -1]
    NN <- NN_temp

    k <- c()
    fl <- c()

    for (i in 1:n_notRare) {
      cls <- z_notNoise[NN[i,]]

      if (all(cls == class_notRare)) {
        k[i] <- k_max_notRare
      } else {
        k[i] <- which(cls != class_notRare)[1] - 1
        if (is.na(k[i])) {
          k[i] <- sum(cls == class_notRare)
        }
      }

      if (k[i] == 0 & nl_notRare[i] == "noise") {
        fl[i] <- "bad"
      }
      if (k[i] == 0 & nl_notRare[i] == "notNoise") {
        fl[i] <- "lonely"
      }
      if (k[i] > 0) {
        fl[i] <- "good"
      }
    }

    prob_sampling <- phi_notRare

    prob_sampling[fl == "bad"] <- 0

    i_notRare_undersampled <-
      sample(1:n_notRare, round(n_notRare * perc_un), prob = pmax(prob_sampling, 1e-6))
    data_notRare_undersampled <-
      data_notRare[i_notRare_undersampled, , drop = FALSE]

    ### undersampling finished ###

    if (is.null(k_max)) {
      k_max_lowerRare <- ceiling(n_notRare/n_lowerRare)
      k_max_upperRare <- ceiling(n_notRare/n_upperRare)
    } else {
      if (length(k_max) == 1) {
        k_max_lowerRare <- k_max
        k_max_upperRare <- k_max
      } else if (length(k_max) == 2) {
        k_max_lowerRare <- k_max[1]
        k_max_upperRare <- k_max[2]
      }
    }

    k_max_lowerRare <- min(k_max_lowerRare, n_lowerRare - 1)
    k_max_upperRare <- min(k_max_upperRare, n_upperRare - 1)

    data_syn_lower <-
      generator_RAHyRL(
        data_rare = data_lowerRare,
        data_notRare = data_notRare,
        perc_ov = perc_ov_lower,
        k_max = k_max_lowerRare,
        n_weak_learner = n_weak_learner,
        nl_rare = nl_lowerRare,
        nl_notRare = nl_notRare,
        class_rare = class_lowerRare,
        class_notRare = class_notRare,
        phi = phi_lowerRare
      )


    # data_rare = data_upperRare
    # data_notRare = data_notRare
    # perc_ov = perc_ov_upper
    # k_max = k_max_upperRare
    # n_weak_learner = n_weak_learner
    # nl_rare = nl_upperRare
    # nl_notRare = nl_notRare
    # class_rare = class_upperRare
    # class_notRare = class_notRare
    # phi = phi_upperRare

    data_syn_upper <-
      generator_RAHyRL(
        data_rare = data_upperRare,
        data_notRare = data_notRare,
        perc_ov = perc_ov_upper,
        k_max = k_max_upperRare,
        n_weak_learner = n_weak_learner,
        nl_rare = nl_upperRare,
        nl_notRare = nl_notRare,
        class_rare = class_upperRare,
        class_notRare = class_notRare,
        phi = phi_upperRare
      )

    data_syn <- rbind(data_syn_lower,
                      data_syn_upper)
    data_new <- rbind(data_notRare_undersampled,
                      data_syn_lower,
                      data_syn_upper,
                      data_lowerRare,
                      data_upperRare)
    groups_new <- c(rep("notRare_undersampled", nrow(data_notRare_undersampled)),
                    rep("lowerSyn", nrow(data_syn_lower)),
                    rep("upperSyn", nrow(data_syn_upper)),
                    rep("lowerRare", nrow(data_lowerRare)),
                    rep("upperRare", nrow(data_upperRare)))
    groups_new <- as.factor(groups_new)



    results <- list(
      x_new = data_new[, 1:p, drop = p == 1],
      y_new = data_new[, p + 1],
      groups_new = groups_new,
      x_original = data_original[, 1:p, drop = p == 1],
      y_original = data_original[, p + 1],
      groups_original = z,
      x_syn = data_syn[, 1:p, drop = p == 1],
      y_syn = data_syn[, p + 1],
      nl_original = nl_original,
      w = w,
      noise_ratio = sum(nl_original == "noise")/n,
      phi = phi,
      phi_original = phi,
      rel_model = m_rel$rel_model
    )

    return(results)
  }

