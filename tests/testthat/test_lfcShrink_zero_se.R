context("lfcShrink zero lfcSE guard")

test_that("lfcShrink(type='apeglm') excludes non-positive lfcSE rows from prior estimation", {
  skip_if_not_installed("apeglm")

  set.seed(42)
  n_per_grp <- 8L
  n_genes <- 200L
  n_de <- 80L

  group <- factor(rep(c("ctrl", "trt"), each = n_per_grp), levels = c("ctrl", "trt"))
  colData <- data.frame(group = group, row.names = paste0("S", seq_len(2L * n_per_grp)))

  lfc_true <- c(rep(3.0, n_de / 2L), rep(-3.0, n_de / 2L), rep(0.0, n_genes - n_de))
  cts <- matrix(0L, nrow = n_genes, ncol = 2L * n_per_grp,
                dimnames = list(paste0("gene_", seq_len(n_genes)), rownames(colData)))
  for (i in seq_len(n_genes)) {
    cts[i, seq_len(n_per_grp)] <- as.integer(rnbinom(n_per_grp, mu = 200, size = 1 / 0.45))
    cts[i, n_per_grp + seq_len(n_per_grp)] <- as.integer(rnbinom(n_per_grp, mu = 200 * (2 ^ lfc_true[i]), size = 1 / 0.45))
  }
  storage.mode(cts) <- "integer"

  # Single sparse outlier zeroed by Cook's replacement -> lfcSE == 0 row in results()
  cts[n_genes, ] <- 0L
  cts[n_genes, 1L] <- 10000L

  dds <- DESeqDataSetFromMatrix(countData = cts, colData = colData, design = ~ group)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res_mle <- results(dds, name = "group_trt_vs_ctrl")

  se0 <- !is.na(res_mle$lfcSE) & (res_mle$lfcSE == 0)
  expect_true(any(se0))

  res_masked_in <- res_mle
  res_masked_in$log2FoldChange[se0] <- NA_real_
  res_masked_in$lfcSE[se0] <- NA_real_

  res_shr <- suppressMessages(suppressWarnings(
    lfcShrink(dds, coef = "group_trt_vs_ctrl", res = res_mle,
              type = "apeglm", useReplaced = TRUE, quiet = TRUE)
  ))
  res_ref <- suppressMessages(suppressWarnings(
    lfcShrink(dds, coef = "group_trt_vs_ctrl", res = res_masked_in,
              type = "apeglm", useReplaced = TRUE, quiet = TRUE)
  ))

  scale_shr <- unname(priorInfo(res_shr)$prior.control$prior.scale)
  scale_ref <- unname(priorInfo(res_ref)$prior.control$prior.scale)
  expect_equal(scale_shr, scale_ref, tolerance = 1e-8)
  expect_gt(scale_shr, 0.5)

  # Manually supplied non-positive / non-finite lfcSE rows are also ignored
  res_manual <- res_masked_in
  res_manual$log2FoldChange[1L] <- 0
  res_manual$lfcSE[1L] <- -0.5
  res_manual$log2FoldChange[2L] <- 0
  res_manual$lfcSE[2L] <- Inf
  res_man_shr <- suppressMessages(suppressWarnings(
    lfcShrink(dds, coef = "group_trt_vs_ctrl", res = res_manual,
              type = "apeglm", useReplaced = TRUE, quiet = TRUE)
  ))
  scale_man <- unname(priorInfo(res_man_shr)$prior.control$prior.scale)
  expect_true(is.finite(scale_man))
  expect_gt(scale_man, 0.5)
})
