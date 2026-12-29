context("estimateDispersionsGeneEst weights subsetting")

test_that("estimateDispersionsGeneEst(niter > 1) preserves row independence with weights", {
  set.seed(123)
  dds <- makeExampleDESeqDataSet(n = 50L, m = 10L, betaSD = 1)
  dds <- estimateSizeFactors(dds, quiet = TRUE)

  w <- matrix(runif(50L * 10L, 0.2, 1.0), nrow = 50L, ncol = 10L)
  w[1:10, 1L] <- 0.001
  w[11:50, 1L] <- 1.0
  counts(dds)[40L, 1L] <- 10000L
  assays(dds, withDimnames = FALSE)[["weights"]] <- w

  dds_full <- estimateDispersionsGeneEst(dds, niter = 2L, quiet = TRUE)
  dds_one <- estimateDispersionsGeneEst(dds[40L, ], niter = 2L, quiet = TRUE)
  expect_equal(mcols(dds_full)$dispGeneEst[40L], mcols(dds_one)$dispGeneEst[1L], tolerance = 1e-10)

  # Unweighted niter = 2 continues to succeed
  dds_unw <- makeExampleDESeqDataSet(n = 20L, m = 6L, betaSD = 1)
  dds_unw <- estimateSizeFactors(dds_unw, quiet = TRUE)
  dds_unw <- estimateDispersionsGeneEst(dds_unw, niter = 2L, quiet = TRUE)
  nz <- !mcols(dds_unw)$allZero
  expect_true(any(nz))
  expect_true(all(is.finite(mcols(dds_unw)$dispGeneEst[nz])))
})
