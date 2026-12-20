make_option <- function(flags, type = "character", default = NULL, metavar = NULL, help = "") {
  if (!is.character(flags) || length(flags) < 1L) {
    stop("make_option: flags must be a non-empty character vector")
  }
  list(flags = flags, type = type, default = default)
}

OptionParser <- function(option_list = list()) {
  list(options = option_list)
}

print_help <- function(parser, ...) {
  cat("usage: deseq2_qc.r [options]\n")
  invisible(NULL)
}

parse_args <- function(parser, args = commandArgs(trailingOnly = TRUE)) {
  options <- parser$options
  option_names <- vapply(options, function(opt) {
    long <- opt$flags[grepl("^--", opt$flags)]
    flag <- if (length(long) > 0L) long[[length(long)]] else opt$flags[[1L]]
    sub("^-+", "", flag)
  }, character(1))
  result <- list()
  for (idx in seq_along(options)) {
    result[[option_names[[idx]]]] <- options[[idx]]$default
  }
  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (!grepl("^-", arg)) {
      i <- i + 1L
      next
    }
    inline_value <- NULL
    flag <- arg
    eq <- regexpr("=", arg, fixed = TRUE)
    if (eq > 0L) {
      flag <- substr(arg, 1L, eq - 1L)
      inline_value <- substr(arg, eq + 1L, nchar(arg))
    }
    matched <- which(vapply(options, function(opt) flag %in% opt$flags, logical(1)))
    if (length(matched) == 0L) {
      stop("unknown option: ", flag)
    }
    opt <- options[[matched[[1L]]]]
    name <- option_names[[matched[[1L]]]]
    if (identical(opt$type, "logical")) {
      if (!is.null(inline_value)) {
        value <- inline_value
        i <- i + 1L
      } else if (i + 1L <= length(args) && !grepl("^-", args[[i + 1L]])) {
        value <- args[[i + 1L]]
        i <- i + 2L
      } else {
        value <- "TRUE"
        i <- i + 1L
      }
      lowered <- tolower(value)
      if (lowered %in% c("true", "t", "1")) {
        result[[name]] <- TRUE
      } else if (lowered %in% c("false", "f", "0")) {
        result[[name]] <- FALSE
      } else {
        stop("invalid logical value for ", flag, ": ", value)
      }
    } else {
      if (!is.null(inline_value)) {
        value <- inline_value
        i <- i + 1L
      } else {
        if (i + 1L > length(args)) {
          stop("missing value for ", flag)
        }
        value <- args[[i + 1L]]
        i <- i + 2L
      }
      if (identical(opt$type, "integer")) {
        result[[name]] <- as.integer(value)
      } else if (identical(opt$type, "numeric")) {
        result[[name]] <- as.numeric(value)
      } else {
        result[[name]] <- as.character(value)
      }
    }
  }
  result
}
