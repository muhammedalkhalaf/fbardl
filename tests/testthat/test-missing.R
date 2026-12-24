test_that("missing values stop for every type and name the rows", {
  data(fbardl_data, package = "fbardl")
  d <- fbardl_data
  d$x1[20] <- NA
  for (ty in c("fardl", "fbardl_bvz", "fbardl_mcnown")) {
    expect_error(suppressMessages(fbardl(y ~ x1 + x2, d, type = ty, reps = 19, maxlag = 2)),
                 "row\\(s\\) 20")
  }
  expect_error(suppressMessages(fbardl(y ~ x1 + x2, d, type = "fardl", fourier = FALSE)),
               "missing or infinite")
  d <- fbardl_data
  d$y[3] <- Inf
  expect_error(suppressMessages(fbardl(y ~ x1, d, type = "fardl")), "row\\(s\\) 3")
})

test_that("a sample too short for 'maxlag' stops instead of dropping the Fourier terms", {
  data(fbardl_data, package = "fbardl")
  expect_error(suppressMessages(fbardl(y ~ x1, fbardl_data[1:21, ], type = "fardl", maxlag = 12)),
               "reduce 'maxlag'")
})
