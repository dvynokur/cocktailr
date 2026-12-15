
test_that("long-format presence codes trigger binary fallback", {

  dat <- data.frame(
    plot = c("p1", "p1", "p1", "p2", "p2", "p3", "p3"),
    species = c("sp1", "sp1", "sp2", "sp1", "sp2", "sp1", "sp2"),
    value = c("+", "2a", "5", "r", "0", "0", "2b")
  )

  expect_warning(
    expect_warning(
      res <- cocktail_cluster(
        vegmatrix = dat,
        input_format = "long",
        plot_values = "rel_cover",
        progress = FALSE
      ),
      "Non-numeric cover codes detected"
    ),
    "duplicate plot-species row"
  )

  expected <- matrix(
    c(1, 1, 0,
      1, 0, 1),
    nrow = 3,
    dimnames = list(
      c("p1", "p2", "p3"),
      c("sp1", "sp2")
    )
  )

  expect_equal(
    as.matrix(res$vegmatrix)[rownames(expected), colnames(expected)],
    expected
  )

  expect_true(
    all(as.matrix(res$Plot.cluster) %in% c(0, 1))
  )
})
