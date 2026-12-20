ggplot <- function(data = NULL, mapping = NULL, ...) {
  structure(list(data = data, mapping = mapping), class = "stub_ggplot")
}

aes <- function(...) {
  as.list(substitute(list(...)))[-1L]
}

`+.stub_ggplot` <- function(e1, e2) {
  e1
}

print.stub_ggplot <- function(x, ...) {
  graphics::plot.new()
  graphics::title(main = "stub ggplot")
  invisible(x)
}

geom_point <- function(...) list(...)
geom_text <- function(...) list(...)
xlab <- function(...) list(...)
ylab <- function(...) list(...)
labs <- function(...) list(...)
theme <- function(...) list(...)
element_blank <- function() list()
element_rect <- function(...) list(...)
stat_summary <- function(...) list(...)
facet_grid <- function(...) list(...)
scale_x_discrete <- function(...) list(...)
guide_axis <- function(...) list(...)
