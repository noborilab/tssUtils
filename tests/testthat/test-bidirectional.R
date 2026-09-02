test_that("findDivergent flags pcTSS/ncTSS pairs within maxDist", {
  pcTSS <- GRanges("1", IRanges(1000, 1010), strand = "+", name = "pc1")
  ncTSS <- GRanges("1", IRanges(900, 910), strand = "-", name = "nc1")
  div <- findDivergent(pcTSS, ncTSS, maxDist = 200, returnMerged = FALSE)
  expect_equal(length(div$pcTSS), 1)
  expect_equal(length(div$ncTSS), 1)
  expect_equal(div$pcTSS$DivTSS, "nc1")
  expect_equal(div$ncTSS$DivTSS, "pc1")
})

test_that("findDivergent drops pairs further than maxDist", {
  pcTSS <- GRanges("1", IRanges(1000, 1010), strand = "+", name = "pc1")
  ncTSS <- GRanges("1", IRanges(100, 110), strand = "-", name = "nc1")
  div <- findDivergent(pcTSS, ncTSS, maxDist = 200, returnMerged = FALSE)
  expect_equal(length(div$pcTSS), 0)
  expect_equal(length(div$ncTSS), 0)
})

test_that("findBidirectional collapses opposite-strand TSS pairs", {
  TSS <- GRanges("1", IRanges(c(1000, 900), c(1010, 910)),
    strand = c("+", "-"), name = c("a", "b"))
  out <- findBidirectional(TSS, maxDist = 200)
  expect_s4_class(out, "GRanges")
  expect_true(length(out) >= 1)
  expect_true(all(as.character(strand(out)) == "*"))
})

test_that("bidirectionalNarrow applies exprFilt to the right TSSs when some lack a peak", {
  # Four TSSs make two bidirectional regions. The first region's minus-strand TSS
  # has no peak position, so it drops out and every later TSS shifts by one
  # relative to a vector indexed by the non-NA positions. Only the second region
  # should survive, and it should span its own two peaks.
  TSS <- mkTSS(starts = c(1000, 1200, 5000, 5200),
    strands = c("-", "+", "-", "+"),
    names = c("m1", "p1", "m2", "p2"))
  bdGR <- GRanges("1", IRanges(c(1000, 5000), c(1200, 5200)),
    name = c("BD1", "BD2"))
  maxPos <- cbind(s1 = c(NA, 1200, 5000, 5200), s2 = c(NA, 1200, 5000, 5200))
  quant  <- matrix(10, nrow = 4, ncol = 2,
    dimnames = list(c("m1", "p1", "m2", "p2"), c("s1", "s2")))
  exprFilt <- c(TRUE, TRUE, TRUE, TRUE)

  out <- bidirectionalNarrow(bdGR, TSS, exprFilt, maxPos, quant)
  expect_equal(out$name, "BD2")
  expect_equal(start(out), 5000)
  expect_equal(end(out), 5200)
})

test_that("bidirectionalNarrow drops a region whose partner fails exprFilt", {
  # m1 has no peak position, so indexing exprFilt by the non-NA positions and
  # letting it recycle shifts the filter one TSS to the left from there on. That
  # moves m2's FALSE onto p2 and lets BD2 through with a minus-strand TSS that
  # should have been filtered out.
  TSS <- mkTSS(starts = c(1000, 1200, 5000, 5200),
    strands = c("-", "+", "-", "+"),
    names = c("m1", "p1", "m2", "p2"))
  bdGR <- GRanges("1", IRanges(c(1000, 5000), c(1200, 5200)),
    name = c("BD1", "BD2"))
  maxPos <- cbind(s1 = c(NA, 1200, 5000, 5200), s2 = c(NA, 1200, 5000, 5200))
  quant  <- matrix(10, nrow = 4, ncol = 2,
    dimnames = list(c("m1", "p1", "m2", "p2"), c("s1", "s2")))
  exprFilt <- c(TRUE, TRUE, FALSE, TRUE)

  out <- bidirectionalNarrow(bdGR, TSS, exprFilt, maxPos, quant)
  expect_equal(length(out), 0)
})
