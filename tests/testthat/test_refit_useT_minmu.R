context("refit_useT_minmu")

test_that("refitWithoutOutliers preserves useT for Wald tests (serial, parallel, and weighted)", {
  set.seed(42)
  dds0 <- makeExampleDESeqDataSet(n = 200, m = 14, betaSD = 1)
  counts(dds0)[1, 1] <- 50000L

  # 1) Unweighted useT = TRUE
  dds <- DESeq(dds0, useT = TRUE, quiet = TRUE)
  expect_true(isTRUE(mcols(dds)$replace[1]))
  res_name <- results(dds, name = "condition_B_vs_A")
  res_num  <- results(dds, contrast = c(0, 1))
  df1 <- mcols(dds)$tDegreesFreedom[1]
  expected_p1 <- 2 * pt(abs(res_name$stat[1]), df = df1, lower.tail = FALSE)

  expect_equal(res_name$pvalue[1], expected_p1, tolerance = 1e-12)
  expect_equal(res_name$pvalue[1], res_num$pvalue[1], tolerance = 1e-12)
  # Ensure Normal p-value is NOT used on the refitted gene
  normal_p1 <- 2 * pnorm(abs(res_name$stat[1]), lower.tail = FALSE)
  expect_gt(res_name$pvalue[1] / normal_p1, 10)

  # 2) Parallel execution matches serial execution identically (cross-platform BPPARAM)
  bpp <- if (.Platform$OS.type == "windows") {
    BiocParallel::SnowParam(workers = 2)
  } else {
    BiocParallel::MulticoreParam(workers = 2)
  }
  dds_par <- DESeq(dds0, useT = TRUE, parallel = TRUE, BPPARAM = bpp, quiet = TRUE)
  res_par <- results(dds_par, name = "condition_B_vs_A")
  expect_equal(res_par$pvalue, res_name$pvalue, tolerance = 1e-12)
  expect_equal(res_par$log2FoldChange, res_name$log2FoldChange, tolerance = 1e-12)

  # 3) Observation weights + useT = TRUE (e.g. zinbwave workflow)
  set.seed(7)
  dds_w <- dds0
  w <- matrix(runif(nrow(dds_w) * ncol(dds_w), 0.3, 1.0), nrow = nrow(dds_w), ncol = ncol(dds_w))
  w <- w / apply(w, 1, max)
  assays(dds_w, withDimnames = FALSE)[["weights"]] <- w
  dds_w <- DESeq(dds_w, useT = TRUE, minmu = 1e-6, quiet = TRUE)
  expect_true(isTRUE(mcols(dds_w)$replace[1]))
  rw_name <- results(dds_w, name = "condition_B_vs_A")
  rw_num  <- results(dds_w, contrast = c(0, 1))
  expect_equal(rw_name$pvalue[1], rw_num$pvalue[1], tolerance = 1e-12)
  expect_equal(
    rw_name$pvalue[1],
    2 * pt(abs(rw_name$stat[1]), df = mcols(dds_w)$tDegreesFreedom[1], lower.tail = FALSE),
    tolerance = 1e-12
  )
})

test_that("refitWithoutOutliers preserves minmu for both Wald and LRT, and keeps defaults backward-compatible", {
  set.seed(42)
  dds0 <- makeExampleDESeqDataSet(n = 200, m = 14, betaSD = 1)
  # Sparse low-count gene with a single high outlier so minmu=1e-6 vs 0.5 diverges strongly
  counts(dds0)[1, ] <- c(50000L, rep(0L, 6), 0L, 1L, 0L, 2L, 0L, 1L, 0L)

  # Helper reproducing exact refit on replaceCounts using the parent dispersionFunction
  manual_refit <- function(dds, idx, test, minmu) {
    sub <- dds[idx, ]
    counts(sub) <- assays(dds)[["replaceCounts"]][idx, , drop = FALSE]
    inter <- which(mcols(mcols(sub))$type %in% c("intermediate", "results"))
    mcols(sub) <- mcols(sub)[, -inter, drop = FALSE]
    sub <- estimateDispersionsGeneEst(sub, quiet = TRUE, minmu = minmu)
    mcols(sub)$dispFit <- dispersionFunction(dds)(mcols(sub)$baseMean)
    mcols(mcols(sub), use.names = TRUE)["dispFit", ] <- DataFrame(
      type = "intermediate", description = "fitted values of dispersion"
    )
    dispPriorVar <- attr(dispersionFunction(dds), "dispPriorVar")
    sub <- estimateDispersionsMAP(sub, quiet = TRUE, dispPriorVar = dispPriorVar)
    if (test == "Wald") {
      sub <- nbinomWaldTest(sub, betaPrior = FALSE, quiet = TRUE, minmu = minmu)
    } else {
      sub <- nbinomLRT(sub, full = ~ condition, reduced = ~ 1, quiet = TRUE, minmu = minmu)
    }
    sub
  }

  # 1) Wald with minmu = 1e-6
  dds_wald <- DESeq(dds0, test = "Wald", minmu = 1e-6, quiet = TRUE)
  expect_true(isTRUE(mcols(dds_wald)$replace[1]))
  ref_wald_1e6 <- manual_refit(dds_wald, 1L, "Wald", minmu = 1e-6)
  ref_wald_05  <- manual_refit(dds_wald, 1L, "Wald", minmu = 0.5)

  expect_equal(mcols(dds_wald)$dispGeneEst[1], mcols(ref_wald_1e6)$dispGeneEst[1], tolerance = 1e-8)
  expect_equal(results(dds_wald)$log2FoldChange[1], results(ref_wald_1e6)$log2FoldChange[1], tolerance = 1e-8)
  expect_equal(results(dds_wald)$lfcSE[1], results(ref_wald_1e6)$lfcSE[1], tolerance = 1e-8)
  expect_equal(results(dds_wald)$pvalue[1], results(ref_wald_1e6)$pvalue[1], tolerance = 1e-8)
  expect_gt(abs(results(dds_wald)$log2FoldChange[1] - results(ref_wald_05)$log2FoldChange[1]), 0.5)

  # 2) LRT with minmu = 1e-6
  dds_lrt <- DESeq(dds0, test = "LRT", reduced = ~ 1, minmu = 1e-6, quiet = TRUE)
  expect_true(isTRUE(mcols(dds_lrt)$replace[1]))
  ref_lrt_1e6 <- manual_refit(dds_lrt, 1L, "LRT", minmu = 1e-6)
  ref_lrt_05  <- manual_refit(dds_lrt, 1L, "LRT", minmu = 0.5)

  expect_equal(mcols(dds_lrt)$dispGeneEst[1], mcols(ref_lrt_1e6)$dispGeneEst[1], tolerance = 1e-8)
  expect_equal(results(dds_lrt)$stat[1], results(ref_lrt_1e6)$stat[1], tolerance = 1e-8)
  expect_equal(results(dds_lrt)$pvalue[1], results(ref_lrt_1e6)$pvalue[1], tolerance = 1e-8)
  expect_gt(abs(results(dds_lrt)$stat[1] - results(ref_lrt_05)$stat[1]), 0.1)

  # 3) Default useT = FALSE, minmu = 0.5 parity
  dds_def <- DESeq(dds0, quiet = TRUE)
  expect_true(isTRUE(mcols(dds_def)$replace[1]))
  expect_false("tDegreesFreedom" %in% names(mcols(dds_def)))
  ref_def_05 <- manual_refit(dds_def, 1L, "Wald", minmu = 0.5)
  expect_equal(results(dds_def)$log2FoldChange[1], results(ref_def_05)$log2FoldChange[1], tolerance = 1e-8)
  expect_equal(results(dds_def)$pvalue[1], results(ref_def_05)$pvalue[1], tolerance = 1e-8)
})
