metadata <- function(x) {
  value <- attr(x, "metadata", exact = TRUE)
  if (is.null(value)) list() else value
}

`metadata<-` <- function(x, value) {
  attr(x, "metadata") <- value
  x
}
