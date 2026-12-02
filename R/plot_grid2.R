#' Plot Grid with Adjustable Layout
#'
#' This function arranges a list of ggplot objects in a grid, either in columns or rows,
#' with adjustable relative sizes for each plot.
#'
#' @param plotlist A list of ggplot objects to be arranged.
#' @param type A character string specifying the layout type. Options are "cols" (side-by-side)
#'             or "rows" (stacked). Default is "cols".
#' @param relsize A numeric vector of the same length as \code{plotlist}, specifying the relative
#'                sizes of the plots. Default is equal sizing (\code{rep(1, length(plotlist))}).
#'
#' @return No explicit return value. The function directly draws the combined plot grid.
#'
#' @examples
#' library(ggplot2)
#'
#' # Example plots
#' p1 <- ggplot(mtcars, aes(mpg, wt)) + geom_point()
#' p2 <- ggplot(mtcars, aes(gear, carb)) + geom_bar(stat = "identity")
#'
#' # Side-by-side with relative widths
#' plot_grid2(plotlist = list(p1, p2), type = "cols", relsize = c(5, 1))
#'
#' # Stacked with relative heights
#' plot_grid2(plotlist = list(p1, p2), type = "rows", relsize = c(2, 1))
#'
#' @export
#'
library(ggplot2)
library(grid)
library(gtable)
plot_grid2 <- function(plotlist,
                       type    = "cols",
                       relsize = rep(1, length(plotlist)),
                       newpage = FALSE) {
  if (!type %in% c("cols", "rows")) {
    stop("Invalid 'type'. Must be 'cols' or 'rows'.")
  }
  if (length(plotlist) != length(relsize)) {
    stop("Length of 'relsize' must match the number of plots in 'plotlist'.")
  }

  grobs <- lapply(plotlist, ggplotGrob)

  if (type == "rows") {
    # align widths
    base_widths <- grobs[[1]]$widths
    for (i in seq_along(grobs)) {
      grobs[[i]]$widths <- base_widths
    }
    # new container gtable with relative row heights
    gt <- gtable(
      widths  = base_widths,
      heights = unit(relsize, "null")
    )
    # add each grob in its own row
    for (i in seq_along(grobs)) {
      gt <- gtable_add_grob(gt, grobs[[i]], t = i, l = 1, r = ncol(gt))
    }
  } else {  # type == "cols"
    # align heights
    base_heights <- grobs[[1]]$heights
    for (i in seq_along(grobs)) {
      grobs[[i]]$heights <- base_heights
    }
    # new container gtable with relative column widths
    gt <- gtable(
      widths  = unit(relsize, "null"),
      heights = base_heights
    )
    # add each grob in its own column
    for (i in seq_along(grobs)) {
      gt <- gtable_add_grob(gt, grobs[[i]], t = 1, b = nrow(gt), l = i)
    }
  }

  if (newpage) grid.newpage()
  grid.draw(gt)
  invisible(gt)
}
