
test_that("wide-format presence codes are converted to binary", {

  vm <- matrix(
    c(
      "+",  "0",  "5",
      "r",  "2a", "0",
      "0",  "2b", "10",
      "1",  NA,   "0",
      "0",  "3",  "+"
    ),
    nrow = 5,
    byrow = TRUE,
    dimnames = list(
      paste0("p", 1:5),
      paste0("sp", 1:3)
    )
  )

  expected <- matrix(
    c(
      1, 0, 1,
      1, 1, 0,
      0, 1, 1,
      1, 0, 0,
      0, 1, 1
    ),
    nrow = 5,
    byrow = TRUE,
    dimnames = dimnames(vm)
  )

  # Supported codes should trigger binary conversion
  expect_warning(
    res <- cocktail_cluster(
      vegmatrix = vm,
      input_format = "wide",
      plot_values = "rel_cover",
      progress = FALSE
    ),
    "Non-numeric cover codes detected"
  )

  # All input values must be converted to 0/1
  expect_equal(
    as.matrix(res$vegmatrix),
    expected
  )

  # Plot.cluster must contain binary memberships
  expect_true(
    all(as.matrix(res$Plot.cluster) %in% c(0, 1))
  )

  # Clustering must match an explicitly binary matrix
  res_binary <- cocktail_cluster(
    vegmatrix = expected,
    input_format = "wide",
    plot_values = "binary",
    progress = FALSE
  )

  expect_equal(
    as.matrix(res$Plot.cluster),
    as.matrix(res_binary$Plot.cluster)
  )

  expect_equal(
    res$Cluster.species,
    res_binary$Cluster.species
  )

  expect_equal(
    res$Cluster.info,
    res_binary$Cluster.info
  )

  expect_equal(
    res$Cluster.height,
    res_binary$Cluster.height
  )

  expect_equal(
    res$Species.cluster.phi,
    res_binary$Species.cluster.phi
  )
})


test_that("unsupported wide-format cover codes cause an error", {

  vm <- matrix(
    c(
      "+", "2a",
      "r", "unknown",
      "0", "2b"
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(
      paste0("p", 1:3),
      paste0("sp", 1:2)
    )
  )

  expect_error(
    cocktail_cluster(
      vegmatrix = vm,
      input_format = "wide",
      progress = FALSE
    ),
    "Unsupported non-numeric vegetation codes"
  )
})
