source(file.path(Sys.getenv("PROJECT_ROOT", "../.."), "R/functions.R"))

test_that("low-count genes are removed", {
  m <- rbind(
    high = c(50, 60, 70, 80),
    half = c(50, 60, 0, 0),
    low = c(1, 2, 3, 4),
    edge = c(10, 10, 10, 9)
  )
  expect_equal(rownames(filter_low_counts(m, 10, 3)), c("high", "edge"))
  expect_equal(rownames(filter_low_counts(m, 10, 2)), c("high", "half", "edge"))
  expect_error(filter_low_counts(m, 10, 5))
})

test_that("samples in the wrong order give an error", {
  m <- matrix(1, 1, 2, dimnames = list("g", c("s1", "s2")))
  expect_true(check_alignment(m, data.frame(sample = c("s1", "s2"))))
  expect_error(check_alignment(m, data.frame(sample = c("s2", "s1"))), "same order")
})

test_that("label swaps keep the pairing and skip the real labels", {
  donor <- rep(c("a", "b", "c", "d"), each = 2)
  treated <- rep(c(FALSE, TRUE), 4)
  swaps <- lapply(within_donor_swaps(donor, treated), unname)

  expect_length(swaps, 7)
  for (s in swaps) {
    expect_true(all(tapply(s, donor, sum) == 1))
    expect_false(identical(s, treated))
    expect_false(identical(s, !treated))
  }
  # a swap and its mirror image are the same comparison
  key <- vapply(swaps, function(s) paste(xor(s, s[1]), collapse = ""), "")
  expect_equal(anyDuplicated(key), 0)
})

test_that("ambiguous identifiers are dropped", {
  map <- one_to_one(
    from = c("A", "B", "B", "C", "D", "E", "A"),
    to = c("1", "2", "3", "4", "4", NA, "1")
  )
  expect_equal(map$from, "A")
  expect_equal(map$to, "1")
})

test_that("replication needs the same direction and a low p-value", {
  discovery <- data.frame(gene = letters[1:5], lfc = c(2, 2, -2, 2, 9))
  cohort <- data.frame(
    gene = letters[1:5],
    lfc = c(1, -1, -1, 1, 9),
    pvalue = c(1e-6, 1e-6, 1e-6, 0.9, 1e-6)
  )
  out <- replicate_signature(discovery, cohort, signature = letters[1:4])
  expect_equal(out$gene, letters[1:4])
  expect_equal(out$replicated, c(TRUE, FALSE, TRUE, FALSE))
  expect_equal(out$padj, p.adjust(cohort$pvalue[1:4], "BH"))
})
