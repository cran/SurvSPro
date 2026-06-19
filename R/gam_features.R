#' @title gam_features
#'
#' @description Captures spatial trends in cell-level protein expression and
#'   extracts spatially adjusted protein summaries, including spatially
#'   adjusted mean expression and residual variance reflecting cell-to-cell
#'   variability unexplained by spatial effects.
#'
#' @param cells_df data frame containing cell-level data
#' @param pid variable name of the patient ID
#' @param coord_u variable name of the u-axis coordinate
#' @param coord_v variable name of the v-axis coordinate
#' @param intensity variable name of the intensity for a given protein
#' @param grid_side number of grid points along each of the u and v axes
#' @param k basis dimension for the GAM smooth term
#'
#' @return A data frame with one row per patient and columns:
#'   \code{patient_id}, \code{mu_sp}, and \code{tau_sp}. Here,
#'   \code{mu_sp} is the spatially adjusted mean expression and
#'   \code{tau_sp} is the residual variance from the fitted spatial model.
#'
#' @examples
#' \donttest{
#' #  cells_example_df: contains pid, coordinates (u, v), and intensity of a given protein
#' data(cells_example_df)
#'
#' features_df = gam_features(cells_df   = cells_example_df,
#'                            pid        = "patient_id",
#'                            coord_u    = "u",
#'                            coord_v    = "v",
#'                            intensity  = "intensity",
#'                            grid_side  = 60,
#'                            k          = 20)
#' }
#' @export
#' @import dplyr
#' @import mgcv
#' @import sp
#' @importFrom stats as.formula predict residuals sd

gam_features = function(cells_df,                           # data frame containing cell-level data
                        pid        = "patient_id",          # variable name of the patient id
                        coord_u    = "u",                   # variable name of the u-axis coordinate
                        coord_v    = "v",                   # variable name of the v-axis coordinate
                        intensity  = "intensity",           # variable name of the intensity for a given protein
                        grid_side  = 60,                    # number of grid points along each of the u and v axes
                        k          = 20) {                  # basis dimension for the GAM smooth term

  pids = unique(cells_df[[pid]])
  rows = vector("list", length(pids))

  for (ii in seq_along(pids)) {
    pid_i = pids[ii]

    # filter valid cells for this patient
    d = cells_df %>% filter(.data[[pid]]          == pid_i,
                            is.finite(.data[[intensity]]),
                            is.finite(.data[[coord_u]]),
                            is.finite(.data[[coord_v]]))

    u = d[[coord_u]]; v = d[[coord_v]]

    # create convex hull and grid
    h   = grDevices::chull(u, v); hx = u[h]; hy = v[h]
    G   = expand.grid(u = seq(min(hx), max(hx), length.out = grid_side),
                      v = seq(min(hy), max(hy), length.out = grid_side))
    Gin = G[sp::point.in.polygon(G$u, G$v, hx, hy) > 0, , drop = FALSE]

    # fit GAM model
    fml = as.formula(paste0("`", intensity, "` ~ s(u, v, bs = 'tp', k = ", k, ")"))
    fit = mgcv::gam(fml, data = d %>% rename(u = all_of(coord_u),
                                             v = all_of(coord_v)), select = TRUE)

    # compute mean prediction on grid
    mu_sp = mean(predict(fit, newdata = Gin, type = "response"))

    # compute residual variance
    res = residuals(fit, type = "response")
    rv  = sum(res^2) / fit$df.residual

    # store results
    row_df           = tibble(pid_i, mu_sp, rv)
    colnames(row_df) = c(pid, "mu_sp", "tau_sp")
    rows[[ii]]       = row_df
  }

  return(dplyr::bind_rows(rows))
}

