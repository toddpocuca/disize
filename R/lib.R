#' Split design formula into fixed and random effects.
#'
#' @param design_formula The design formula
#'
#' @noRd
split_formula <- function(design_formula) {
    # Extract terms
    terms <- attr(stats::terms(design_formula), "term.labels")

    # Identify fixed/random effects
    effect_type <- ifelse(
        grepl("\\|", terms),
        "random",
        "fixed"
    )

    # Separate fixed- and random-effects terms
    fixed <- if ("fixed" %in% effect_type) {
        terms[effect_type == "fixed"] |>
            paste(collapse = " + ") |>
            paste0("~ ", x = _) |>
            stats::formula()
    } else {
        NULL
    }

    random <- if ("random" %in% effect_type) {
        paste0("(", terms[effect_type == "random"], ")") |>
            paste(collapse = " + ") |>
            paste0("~ 0 + ", x = _) |>
            stats::formula()
    } else {
        NULL
    }

    list(
        formula = design_formula,
        fixed = fixed,
        random = random
    )
}


#' Starting values for the optimizer.
#'
#' Size factors start at the library sizes, and the effects at a
#' least squares fit of the log counts to the design.
#'
#' @param counts A (observation x feature) count matrix.
#' @param batch_id The batch of each observation, as an integer.
#' @param fe_design The fixed-effects model matrix, without an intercept.
#' @param re_design The random-effects model matrix.
#' @param offset An optional offset for each observation.
#'
#' @noRd
initial_values <- function(
    counts,
    batch_id,
    fe_design,
    re_design,
    offset = NULL
) {
    if (is.null(offset)) {
        offset <- rep(0, nrow(counts))
    }

    # Initialize size factors to batch-level library size adjusted by offset
    sf <- as.vector(
        rowsum(rowSums(counts), batch_id) /
            rowsum(exp(offset - max(offset)), batch_id)
    )
    sf <- sf / sum(sf)

    # Compute log counts, adjusted for size factors and offsets
    log_counts <- log(counts + 0.5) - log(sf[batch_id] * length(sf)) - offset

    # Quick least squares fit for the effect
    design <- cbind(fe_design, as.matrix(re_design))
    effects <- if (ncol(design) == 0L) {
        matrix(0, nrow = 0, ncol = ncol(counts))
    } else {
        # generalized inverse to identify random-effects
        MASS::ginv(scale(design, scale = FALSE)) %*% log_counts
    }
    intercept <- colMeans(log_counts - design %*% effects)

    # Insert initial parameters
    init <- list(
        intercept = unname(intercept),
        raw_sf = log(sf) * sqrt(ncol(counts)),
        iodisp = 10
    )

    # Stan does not accept starting values for empty matrices
    n_fe <- ncol(fe_design)
    n_re <- ncol(re_design)
    if (0L < n_fe) {
        init$fe_coefs <- unname(effects[seq_len(n_fe), , drop = FALSE])
    }
    if (0L < n_re) {
        init$re_coefs <- unname(
            effects[n_fe + seq_len(n_re), , drop = FALSE]
        )
    }

    init
}


#' @title Design-informed size factor estimation
#'
#' @param design_formula The formula describing the experimental design.
#' @param counts A (observation x feature) count matrix.
#' @param metadata A dataframe containing observation-level metadata.
#' @param batch_name The identifier for the batch column in 'metadata'.
#' @param offset An optional offset used to adjust expression estimates for each observation.
#' @param obs_name The identifier for the observation column in 'metadata' (useful if count matrix and metadata do not share ordering).
#' @param n_feats The number of features used during estimation.
#' @param tau The global scale of the horseshoe prior on the effects (natural log
#'  scale), smaller values shrink small effects more strongly.
#' @param n_iters The maximum number of iterations used for estimation.
#' @param rel_tol The relative tolerance used for convergence. Loosened
#'  automatically if the optimizer cannot reach it.
#' @param init_alpha The initial step-size for the optimizer, lower values
#'  can sometimes make it easier to estimate size factors for more complex
#'  designs.
#' @param history_size The number of past gradient vectors stored to approximate the Hessian.
#' @param n_threads The number of threads to use for parallel processing.
#' @param verbose The verbosity level (`1`: only errors, `2`: also allows
#'  warnings,`3`: also allows messages, `4`: also prints additional
#' output useful for debugging).
#'
#' @returns A named numeric vector containing the size factor estimates.
#'
#' @export
disize <- function(
    design_formula,
    counts,
    metadata,
    batch_name,
    offset = NULL,
    obs_name = "obs_id",
    n_feats = min(10000L, ncol(counts)),
    tau = 0.3,
    n_iters = 10000L,
    rel_tol = 1e6,
    init_alpha = 1e-8,
    history_size = 10L,
    n_threads = 1L,
    verbose = 3L
) {
    # Argument Checks ----
    # Check design formula is correct
    if (!methods::is(design_formula, "formula")) {
        stop("'design_formula' should be an R formula")
    } else if (2 < length(design_formula)) {
        stop("'design_formula' should be of the form '~ x + ...'")
    }

    # Check for the same number of samples
    if (nrow(metadata) != nrow(counts)) {
        stop(
            "'counts' and 'metadata' should have the same # of ",
            "observations (rows)."
        )
    }

    # Check offset has the same number of elements
    if (!is.null(offset) && length(offset) != nrow(counts)) {
        stop(
            "'offset' and 'counts' must have the same # of observations."
        )
    }

    # Formatting Data ----
    if (3L <= verbose) {
        message("Formatting data...")
    }

    # Include explicit observation names if not present
    if (is.null(rownames(counts)) && is.null(metadata[[obs_name]])) {
        rownames(counts) <- seq_len(nrow(counts))
        metadata[[obs_name]] <- seq_len(nrow(counts))
    } else if (!is.null(rownames(counts)) && is.null(metadata[[obs_name]])) {
        metadata[[obs_name]] <- rownames(counts)
    } else if (is.null(rownames(counts)) && !is.null(metadata[[obs_name]])) {
        rownames(counts) <- metadata[[obs_name]]
    }

    # Include explicit feature names if not present
    if (is.null(colnames(counts))) {
        colnames(counts) <- seq_len(ncol(counts))
    }

    # Re-order counts to match metadata (if needed)
    counts <- counts[metadata[[obs_name]], ]

    # Filter out features with no counts
    subset <- Matrix::colSums(counts) != 0
    counts <- counts[, subset]

    # Ensure valid number of features selected
    if (3L <= verbose && ncol(counts) < n_feats) {
        message(
            "Insufficient number of features (",
            ncol(counts),
            ") after ",
            "subsetting observations to satisfy n_feats = ",
            n_feats,
            ". "
        )
    }
    n_feats <- min(n_feats, ncol(counts))

    # Preferentially subset features with sufficient counts
    ordering <- order(Matrix::colMeans(counts), decreasing = TRUE)
    counts <- counts[, ordering[1:n_feats]]

    # Cast to dense matrix if needed
    counts <- base::as.matrix(counts)

    # Ensure batch identifier is a factor variable
    metadata[[batch_name]] <- as.factor(metadata[[batch_name]])

    # Allocate data for Stan ----
    stan_data <- list(n_obs = nrow(counts), n_feats = ncol(counts))
    stan_data[["tau"]] <- tau
    stan_data[["n_batches"]] <- nlevels(metadata[[batch_name]])
    stan_data[["batch_id"]] <- as.integer(metadata[[batch_name]])

    # Include offsets if necessary
    if (!is.null(offset)) {
        stan_data[["n_of"]] <- stan_data$n_obs
        stan_data[["offsets"]] <- offset
    } else {
        stan_data[["n_of"]] <- 0L
        stan_data[["offsets"]] <- array(0, dim = c(0))
    }

    # Split the design formula into fixed- and random-effects
    design <- split_formula(design_formula)

    # Construct fixed-effects model matrix
    if (!base::is.null(design$fixed)) {
        fe_design <- stats::model.matrix(design$fixed, metadata)

        # Drop the intercept, every gene already has its own
        fe_design <- fe_design[,
            colnames(fe_design) != "(Intercept)",
            drop = FALSE
        ]

        stan_data[["n_fe"]] <- ncol(fe_design)
        stan_data[["fe_design"]] <- fe_design
    } else {
        fe_design <- matrix(0, nrow = stan_data$n_obs, ncol = 0)

        stan_data[["n_fe"]] <- 0L
        stan_data[["fe_design"]] <- fe_design
    }

    # Construct random-effects model matrix
    if (!is.null(design$random)) {
        remm <- reformulas::mkReTrms(
            bars = reformulas::findbars(design$random),
            fr = metadata,
            calc.lambdat = FALSE,
            sparse = TRUE
        )
        re_design <- Matrix::t(remm$Zt) |> methods::as("RsparseMatrix")

        # Check if all random-effects terms are scalar
        all_scalar <- lapply(remm$cnms, function(b) {
            length(b) == 1
        }) |>
            unlist() |>
            all()
        if (!all_scalar) {
            stop(
                "Only include one predictor on the LHS of a random-effects bar."
            )
        }

        stan_data[["n_re"]] <- ncol(re_design)
        stan_data[["n_nz_re"]] <- length(re_design@x)
        stan_data[["re_design_x"]] <- re_design@x
        stan_data[["re_design_j"]] <- re_design@j + 1L
        stan_data[["re_design_p"]] <- re_design@p + 1L
        stan_data[["n_re_terms"]] <- length(remm$cnms)
        stan_data[["re_id"]] <- rep(seq_along(remm$cnms), times = diff(remm$Gp))
    } else {
        re_design <- matrix(0, nrow = stan_data$n_obs, ncol = 0)

        stan_data[["n_re"]] <- 0L
        stan_data[["n_nz_re"]] <- 0L
        stan_data[["re_design_x"]] <- numeric(0)
        stan_data[["re_design_j"]] <- integer(0)
        stan_data[["re_design_p"]] <- integer(stan_data[["n_obs"]] + 1)
        stan_data[["n_re_terms"]] <- 0L
        stan_data[["re_id"]] <- integer(0)
    }

    # Include counts and grainsize for Stan
    stan_data[["counts"]] <- base::t(counts)
    stan_data[["grainsize"]] <- ceiling(
        stan_data[["n_feats"]] / n_threads
    )

    # Construct Stan model
    model <- instantiate::stan_package_model(
        name = "disize",
        package = "disize"
    )

    # Estimate model parameters ----
    options(cmdstanr_warn_inits = FALSE)
    if (3L <= verbose) {
        message("Estimating size factors...")
    }

    init <- list(initial_values(
        counts,
        stan_data$batch_id,
        fe_design,
        re_design,
        offset
    ))

    # The line search fails when a fit is as good as rounding error allows but
    # 'rel_tol' asks for more, so loosen the tolerance if that happens
    for (tol in rel_tol * 10^(0:3)) {
        fit <- model$optimize(
            data = stan_data,
            init = init,
            iter = n_iters,
            threads = n_threads,
            algorithm = "lbfgs",
            init_alpha = init_alpha,
            history_size = history_size,
            tol_rel_obj = tol,
            tol_rel_grad = tol,
            sig_figs = 16L,
            show_messages = (4L <= verbose),
            refresh = ceiling(n_iters / 10)
        )
        fitted <- all(fit$return_codes() == 0)
        if (fitted) {
            break
        }
    }
    if (!fitted) {
        stop("Error during estimation.")
    }

    # Check for convergence
    output <- utils::capture.output(fit$output())
    converged <- any(grepl("Convergence detected", output))
    if (converged && 3L <= verbose) {
        message("Finished!")
    } else if (!converged) {
        warning("Model did not converge, try increasing 'n_iters'.")
    }

    # Extract size factors
    sf <- fit$mle("sf")
    names(sf) <- levels(metadata[[batch_name]])

    if (4L <= verbose) {
        attr(sf, "fit") <- fit
    }

    sf
}
