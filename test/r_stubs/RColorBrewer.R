brewer.pal <- function(n, name) {
  grDevices::rainbow(max(1L, as.integer(n)))
}
