#' Propagate doublet calls to nearest neighbors
#'
#' Flags droplets whose nearest neighbors are enriched for known (allogenic)
#' doublets, thereby identifying isogenic doublets that are invisible to
#' genetic demultiplexing.
#'
#' For every singlet, a one-sided binomial test assesses whether its neighborhood
#' is significantly enriched for known doublets relative to the library-wide
#' doublet rate.  When \code{p = "auto"}, the p-value threshold is chosen so
#' that the number of singlets flagged matches the estimated number of isogenic
#' doublets, derived from donor label frequencies among singlets.  When \code{p}
#' is numeric, that value is used directly as the threshold.
#'
#' @param object A preprocessed Seurat object with a neighbor graph and a
#'   doublet-call metadata column.
#' @param p P-value threshold for the binomial enrichment test, or \code{"auto"}
#'   (default) to estimate the threshold from donor label frequencies.
#' @param doublet_col Metadata column of existing doublet calls.
#'   Default: \code{"DROPLET.TYPE"}.
#' @param singlet_value Value in \code{doublet_col} indicating a singlet.
#'   Default: \code{"SNG"}.
#' @param doublet_value Value in \code{doublet_col} indicating a known doublet.
#'   Default: \code{"DBL"}.
#' @param donor_col Metadata column of donor IDs used to estimate isogenic
#'   doublet frequency when \code{p = "auto"}.
#'   Default: \code{"SNG.BEST.GUESS"}.
#' @param graph.name Name of the neighbor graph stored in the Seurat object.
#'   Default: \code{"RNA_snn"}.
#'
#' @return The Seurat \code{object} with two new metadata columns:
#' \describe{
#'   \item{\code{nn_doublet_proportion}}{Fraction of each cell's nearest
#'     neighbors that are known doublets.}
#'   \item{\code{doublet_prop_prediction}}{Updated doublet calls; newly
#'     identified isogenic doublets are labeled \code{"isoDBL"}. All other
#'     cells retain their original value from \code{doublet_col}.}
#' }
#'
#' @examples
#' \dontrun{
#' # Threshold automatically inferred from donor frequencies
#' obj <- doublet_prop(
#'   object      = seurat_obj,
#'   p           = "auto",
#'   doublet_col = "DROPLET.TYPE",
#'   donor_col   = "SNG.BEST.GUESS"
#' )
#' table(obj$doublet_prop_prediction)
#'
#' # Explicit p-value threshold (no donor column required)
#' obj <- doublet_prop(
#'   object      = seurat_obj,
#'   p           = 0.01,
#'   doublet_col = "DROPLET.TYPE"
#' )
#' }
#'
#' @export
doublet_prop <- function(
    object,
    p             = "auto",
    doublet_col   = "DROPLET.TYPE",
    singlet_value = "SNG",
    doublet_value = "DBL",
    donor_col     = "SNG.BEST.GUESS",
    graph.name    = "RNA_snn"
) {
  # --- Input validation -------------------------------------------------------
  if (!doublet_col %in% colnames(object@meta.data)) {
    stop(sprintf("Column '%s' not found in object metadata.", doublet_col))
  }
  if (!graph.name %in% names(object@graphs)) {
    stop(sprintf(
      "Graph '%s' not found in object. Available graphs: %s",
      graph.name, paste(names(object@graphs), collapse = ", ")
    ))
  }
  if (!identical(p, "auto") &&
      (!is.numeric(p) || length(p) != 1 || p <= 0 || p >= 1)) {
    stop("'p' must be \"auto\" or a single numeric value in (0, 1).")
  }

  # --- Doublet status vector --------------------------------------------------
  droplet_type     <- object@meta.data[[doublet_col]]
  # Guard against NA values: treat NA entries as neither singlet nor doublet
  is_singlet       <- !is.na(droplet_type) & droplet_type == singlet_value
  is_known_doublet <- !is.na(droplet_type) & droplet_type == doublet_value

  # --- NN doublet proportions -------------------------------------------------
  # Use the neighbor graph as a binary adjacency matrix so the calculation
  # works with both NN graphs (binary weights) and SNN graphs (fractional weights).
  graph_mat        <- object@graphs[[graph.name]]
  adj              <- (graph_mat != 0)          # lgCMatrix: TRUE where neighbors
  doublet_indicator <- as.integer(is_known_doublet)
  nn_doublet_count  <- as.numeric(adj %*% doublet_indicator)
  nn_total          <- as.numeric(adj %*% rep(1L, ncol(adj)))
  nn_doublet_prop   <- nn_doublet_count / nn_total

  object$nn_doublet_proportion <- nn_doublet_prop

  # --- Binomial test for all singlets -----------------------------------------
  bg_p        <- sum(is_known_doublet) / length(droplet_type)
  singlet_idx <- which(is_singlet)

  pvals <- vapply(singlet_idx, function(i) {
    if (nn_total[i] == 0 || bg_p == 0) return(1)
    stats::binom.test(
      x           = nn_doublet_count[i],
      n           = nn_total[i],
      p           = bg_p,
      alternative = "greater"
    )$p.value
  }, numeric(1))

  # --- Determine p-value threshold --------------------------------------------
  if (identical(p, "auto")) {
    if (!donor_col %in% colnames(object@meta.data)) {
      stop(sprintf(
        "Column '%s' not found in object metadata. 'donor_col' is required when p = \"auto\".",
        donor_col
      ))
    }

    donors      <- object@meta.data[is_singlet, donor_col]
    num_het_dbl <- sum(is_known_doublet)
    iso_prop    <- .modelIsogenic(donors)
    num_iso_dbl <- round(num_het_dbl * iso_prop / (1 - iso_prop))

    message(sprintf(
      "Estimated isogenic doublets: %d  (iso_prop = %.4f)",
      num_iso_dbl, iso_prop
    ))

    # Use the num_iso_dbl-th smallest p-value as the threshold
    thr_p <- sort(pvals)[min(num_iso_dbl, length(pvals))]
    message(sprintf("Auto p-value threshold: %.4e", thr_p))

    p <- thr_p
  }

  # --- Classify cells ---------------------------------------------------------
  is_iso_dbl <- logical(length(droplet_type))
  is_iso_dbl[singlet_idx] <- pvals <= p

  # --- Build prediction column ------------------------------------------------
  prediction             <- as.character(droplet_type)
  prediction[is_iso_dbl] <- "isoDBL"
  object$doublet_prop_prediction <- prediction

  return(object)
}

# ------------------------------------------------------------------------------
# Internal helpers
# ------------------------------------------------------------------------------

#' Estimate the proportion of isogenic doublets
#'
#' Estimates what fraction of all doublets are isogenic (same donor), given
#' the observed donor label frequencies among singlets.
#' Adapted from DoubletFinder.
#'
#' @param donor_ids Character vector of donor for singlets.
#' @return Numeric scalar: estimated isogenic doublet proportion.
#' @keywords internal
.modelIsogenic <- function(donor_ids) {
  freq <- table(donor_ids) / length(donor_ids)
  sum(freq^2)
}
