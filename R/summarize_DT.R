#' Summarize Data Table
#'
#' This function summarizes the specified columns of a data.table by calculating
#' the mean, median, and standard error (SE) for each group, and also provides
#' the count of observations per group. Optionally, it can rank-transform the
#' summary columns prior to computing statistics.
#'
#' @param DT A `data.table` object. The data to summarize.
#' @param SDcols A character vector of column names. These are the columns on
#'   which to compute summary statistics (mean, median, SE).
#' @param BYcols A character vector of column names. These columns will be used
#'   for grouping the data.
#' @param rank Logical. If `TRUE`, each column in `SDcols` is replaced by its
#'   rank (using `data.table::frank`) before computing mean/median/SE. NAs are
#'   dropped from ranking and remain NA in the ranked output.
#'
#' @return A `data.table` containing the mean, median, SE, and count (`N`) for
#'   each group defined by `BYcols`.
#'
#' @details
#' The function computes the following statistics for each group:
#' - Mean (`_mean`)
#' - Median (`_median`)
#' - Standard Error (SE, `_se`), calculated as `sd / sqrt(n_nonNA)`.
#' - Count of rows in each group (`N`, includes rows with NA in `SDcols`).
#'
#' If `rank = TRUE`, ranks are computed within each group on non-missing values
#' only; original missing values remain `NA`.
#'
#' @examples
#' library(data.table)
#' DT <- data.table(id = c(1, 1, 2, 2, 3, 3),
#'                  value1 = c(5, 6, 7, 8, 9, NA),
#'                  value2 = c(50, 60, 70, 80, 90, 100))
#'
#' summarize_DT(DT, SDcols = c("value1", "value2"), BYcols = "id")
#' summarize_DT(DT, SDcols = c("value1", "value2"), BYcols = "id", rank = TRUE)
#'
#' @export
#'
summarize_DT <- function(DT, SDcols, BYcols, rank = FALSE) {
  DT <- data.table::as.data.table(DT)
  DT_work <- data.table::copy(DT)

  if (isTRUE(rank)) {
    # global ranks (across ALL rows), NAs stay NA
    for (j in SDcols) {
      x <- DT_work[[j]]
      r <- rep(NA_real_, length(x))
      ok <- !is.na(x)
      r[ok] <- data.table::frank(x[ok])
      data.table::set(DT_work, j = j, value = r)
    }
  }

  DT_work[, c(
    setNames(lapply(.SD, function(x) as.numeric(mean(x, na.rm = TRUE))),
             paste0(names(.SD), "_mean")),
    setNames(lapply(.SD, function(x) as.numeric(median(x, na.rm = TRUE))),
             paste0(names(.SD), "_median")),
    setNames(lapply(.SD, function(x) as.numeric(sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))))),
             paste0(names(.SD), "_se")),
    .(N = .N)
  ), by = BYcols, .SDcols = SDcols]
}
