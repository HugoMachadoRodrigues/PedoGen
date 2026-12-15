test_that("USGS Bulletin 1590 datasets are consistent", {
  p <- usgs1590_profiles
  h <- usgs1590_horizons
  expect_equal(length(unique(p$chronosequence)), 9L)
  expect_false(anyDuplicated(p$profile_id) > 0)
  expect_true(all(h$profile_id %in% p$profile_id))
  expect_true(all(p$profile_id %in% h$profile_id))
  expect_true(all(h$bottom > h$top))
  expect_true(all(p$age > 0))
  # no overlapping horizons within a profile
  ok <- vapply(split(h, h$profile_id), function(d) {
    d <- d[order(d$top), ]
    all(utils::head(d$bottom, -1) <= utils::tail(d$top, -1) + 1e-9)
  }, logical(1))
  expect_true(all(ok))
})

test_that("coarse fragments reduce concentrations per soil volume", {
  h <- data.frame(id = "a", oc = 1, cl = 20, bd = 1.5, cf = c(0, 50, NA))
  out <- pg_harmonize(h, profile = "id", oc = "oc", clay = "cl", bd = "bd", coarse = "cf")
  expect_equal(out$clay, c(300, 150, 300))
})
