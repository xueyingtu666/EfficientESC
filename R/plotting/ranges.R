.expanded_range <- function(x, fraction = 0.04) {
    limits <- range(x, finite = TRUE)
    if (!all(is.finite(limits))) {
        stop("Plot values must contain finite observations.", call. = FALSE)
    }
    if (diff(limits) == 0) {
        width <- max(abs(limits[1L]) * fraction, 1)
        limits + c(-width, width)
    }
    else {
        limits + c(-1, 1) * diff(limits) * fraction
    }
}

.linear_n_positions <- function(n) {
    if (!is.numeric(n) || anyNA(n) || any(!is.finite(n)) || any(n <= 0)) {
        stop("Observational sample sizes must be positive finite numbers.", call. = FALSE)
    }
    n
}

.n_axis_ticks <- function(n) {
    n <- .linear_n_positions(n)
    lower <- max(1000, ceiling(min(n)/1000) * 1000)
    upper <- floor(max(n)/1000) * 1000
    if (lower <= upper) {
        return(seq(lower, upper, by = 1000))
    }
    pretty(range(n), n = 8L)
}
