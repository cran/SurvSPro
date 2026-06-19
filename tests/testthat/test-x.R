# Load and process the data to run SurvSPro
data("cells_example_df")
data("surv_example_df")

features_df = gam_features(cells_df   = cells_example_df,
                           pid        = "patient_id",
                           coord_u    = "u",
                           coord_v    = "v",
                           intensity  = "intensity",
                           grid_side  = 60,
                           k          = 20)
fit = fit_spatial_cox(surv_df     = surv_example_df,
                      features_df = features_df,
                      pid         = "patient_id",
                      time        = "time",
                      status      = "status",
                      clin_cols   = c("z1", "z2", "z3"))

coeff = summary(fit)$coefficients[, 1] ## coefficients in coxph object
pval = summary(fit)$coefficients[, 5] ## p-values in coxph object.

# Create a function to check the sign of p-values
sign_check <- function(pval) {
  if (sum(pval < 0) > 0) {
    return("ERROR: Negative p-values")
  } else {
    return("No negative p-values")
  }
}


# A function to check if results have any negative p-values (should not be!):
test_that("Check any negative p-values", {
  expect_equal(sign_check(pval), "No negative p-values")
})



# Use testthat to check if results return any missing or NA:
# Note: coefficient estimates and p-values should not have any missing or NA
#     after fitting final spatially adjusted Cox model.
test_that("Check the missingness", {
  expect_false(any(is.na(pval)))
  expect_false(any(is.na(coeff)))
})
