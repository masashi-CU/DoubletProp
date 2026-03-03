library(Seurat)
library(Matrix)

# Build a minimal two-cluster Seurat object with fake doublet calls.
# Cluster 1 (cells 1-50):  70% DBL, 30% SNG  — doublet-enriched
# Cluster 2 (cells 51-100): 10% DBL, 90% SNG — singlet-enriched
make_test_obj <- function(seed = 42) {
  set.seed(seed)
  n1 <- 50; n2 <- 50; n <- n1 + n2; g <- 50

  counts <- matrix(rpois(g * n, lambda = 1), nrow = g)
  counts[1:25,      1:n1]   <- counts[1:25,    1:n1]   + rpois(25 * n1, lambda = 2)
  counts[26:50, (n1+1):n]   <- counts[26:50, (n1+1):n] + rpois(25 * n2, lambda = 2)
  rownames(counts) <- paste0("g", 1:g)
  colnames(counts) <- paste0("c", 1:n)

  obj <- CreateSeuratObject(Matrix(counts, sparse = TRUE))
  obj <- NormalizeData(obj, verbose = FALSE)
  VariableFeatures(obj) <- rownames(obj)
  obj <- ScaleData(obj, verbose = FALSE) |>
    RunPCA(npcs = 10, verbose = FALSE) |>
    FindNeighbors(dims = 1:10, verbose = FALSE)

  obj$DROPLET.TYPE <- c(
    sample(c("DBL", "SNG"), n1, replace = TRUE, prob = c(0.7, 0.3)),
    sample(c("DBL", "SNG"), n2, replace = TRUE, prob = c(0.1, 0.9))
  )
  obj$SNG.BEST.GUESS <- ifelse(
    obj$DROPLET.TYPE == "SNG",
    sample(c("donor1", "donor2", "donor3"), n, replace = TRUE),
    NA
  )
  obj
}

# ---------------------------------------------------------------------------

test_that("output columns are added", {
  result <- doublet_prop(make_test_obj())
  expect_true("nn_doublet_proportion"  %in% colnames(result@meta.data))
  expect_true("doublet_prop_prediction" %in% colnames(result@meta.data))
})

test_that("nn_doublet_proportion is in [0, 1]", {
  result <- doublet_prop(make_test_obj())
  prop <- result$nn_doublet_proportion
  expect_true(all(prop >= 0 & prop <= 1))
})

test_that("doublet_prop_prediction contains only valid labels", {
  result <- doublet_prop(make_test_obj())
  expect_true(all(result$doublet_prop_prediction %in% c("SNG", "DBL", "isoDBL")))
})

test_that("known DBL cells retain their label", {
  obj    <- make_test_obj()
  result <- doublet_prop(obj)
  dbl_idx <- obj$DROPLET.TYPE == "DBL"
  expect_true(all(result$doublet_prop_prediction[dbl_idx] == "DBL"))
})

test_that("isoDBL calls are enriched in the doublet-rich cluster", {
  result <- doublet_prop(make_test_obj())
  pred   <- result$doublet_prop_prediction
  expect_gt(sum(pred[1:50]  == "isoDBL"),
            sum(pred[51:100] == "isoDBL"))
})

test_that("numeric p mode produces valid predictions", {
  result <- doublet_prop(make_test_obj(), p = 0.05)
  expect_true(all(result$doublet_prop_prediction %in% c("SNG", "DBL", "isoDBL")))
})

test_that("errors on missing doublet_col", {
  expect_error(doublet_prop(make_test_obj(), doublet_col = "MISSING"),
               "'MISSING' not found")
})

test_that("errors on missing graph.name", {
  expect_error(doublet_prop(make_test_obj(), graph.name = "bad_graph"),
               "'bad_graph' not found")
})

test_that("errors when donor_col missing in auto mode", {
  expect_error(doublet_prop(make_test_obj(), p = "auto", donor_col = "MISSING"),
               "'MISSING' not found")
})

test_that("errors on invalid p value", {
  expect_error(doublet_prop(make_test_obj(), p =  1.5), "'p' must be")
  expect_error(doublet_prop(make_test_obj(), p = -0.1), "'p' must be")
})
