root <- Sys.getenv("PROJECT_ROOT", "../..")
read_result <- function(name) read.csv(file.path(root, "results", name))

genes <- read_result("discovery_genes.csv")
replication <- read_result("replication_summary.csv")
core <- read_result("core_signature.csv")
refits <- read_result("robustness_refits.csv")

test_that("result tables are consistent", {
  expect_false(anyDuplicated(genes$gene) > 0)
  expect_true(all(abs(genes$lfc[genes$signature]) > 1))
  expect_true(all(core$ensembl %in% genes$gene[genes$signature]))
  expect_equal(sign(core$lfc), sign(core$lfc_GSE130715))
  expect_equal(sign(core$lfc), sign(core$lfc_GSE94335))
})

test_that("known glucocorticoid targets go up", {
  targets <- c("FKBP5", "TSC22D3", "PER1", "DUSP1", "KLF9", "ZBTB16")
  expect_true(all(targets %in% core$symbol[core$lfc > 0]))
})

test_that("README numbers match the results", {
  readme <- paste(readLines(file.path(root, "README.md"), encoding = "UTF-8"), collapse = " ")
  expected <- c(
    format(sum(genes$padj < 0.05, na.rm = TRUE), big.mark = ","),
    paste(sum(genes$signature), "genes"),
    paste(nrow(core), "genes"),
    paste("at most", max(refits$n_fdr[refits$type == "label swap"])),
    sprintf(
      "%d of %d (%.0f%%)",
      replication$replicated_n, replication$testable, 100 * replication$replicated
    ),
    sprintf("%.0f%%", 100 * replication$background_replicated)
  )
  for (text in expected) {
    expect_true(grepl(text, readme, fixed = TRUE), info = text)
  }
})
