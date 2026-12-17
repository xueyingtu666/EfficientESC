write_design_recovery_figure <- function(design, path) {
    required <- c("n_obs", "design_recovery_probability", "assignment_rule_rmse")
    if (length(setdiff(required, names(design)))) {
        stop("Design summary is missing convergence plotting columns.")
    }
    design <- design[order(design$n_obs), ]
    x <- design$n_obs
    x_plot <- x
    x_range <- range(x)
    x_span <- diff(x_range)
    if (!is.finite(x_span) || x_span <= 0) 
        x_span <- max(1, abs(x_range[1L]))
    x_limits <- x_range + c(-0.025, 0.025) * x_span
    x_ticks <- .n_axis_ticks(x)
    if (!isTRUE(l10n_info()[["UTF-8"]])) {
        old_ctype <- Sys.getlocale("LC_CTYPE")
        utf8_ctype <- if (.Platform$OS.type == "windows") 
            ".UTF-8"
        else "C.UTF-8"
        new_ctype <- suppressWarnings(Sys.setlocale("LC_CTYPE", utf8_ctype))
        if (is.na(new_ctype) || !nzchar(new_ctype)) {
            stop("A UTF-8 LC_CTYPE locale is required to render the varrho label.")
        }
        on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", old_ctype)), add = TRUE)
    }
    grDevices::cairo_pdf(path, width = 1500/140, height = 700/140, family = "Times New Roman")
    on.exit(grDevices::dev.off(), add = TRUE)
    graphics::par(mfrow = c(1, 2), mar = c(5, 5, 2, 1), las = 1)
    graphics::plot(x_plot, design$design_recovery_probability, type = "o", pch = 16, lwd = 3, col = "#000000", xlim = x_limits, 
        xaxt = "n", bty = "l", xlab = "Observational sample size (n)", ylab = expression(P(hat(A) == A^"*")), main = "(a) Outcome-set recovery")
    graphics::axis(1, at = x, labels = FALSE, tcl = -0.2)
    graphics::axis(1, at = x_ticks, labels = format(x_ticks, big.mark = ",", scientific = FALSE), cex.axis = 0.65, gap.axis = -1)
    graphics::abline(h = 1, lty = 2, col = "#B8E5FA")
    graphics::plot(x_plot, design$assignment_rule_rmse, type = "o", pch = 16, lwd = 3, col = "#000000", xlim = x_limits, 
        xaxt = "n", bty = "l", xlab = "Observational sample size (n)", ylab = expression(RMSE(hat("\317\261")[hat(A)], "\317\261"[A^"*"]^"*")), 
        main = "(b) Assignment-rule recovery")
    graphics::axis(1, at = x, labels = FALSE, tcl = -0.2)
    graphics::axis(1, at = x_ticks, labels = format(x_ticks, big.mark = ",", scientific = FALSE), cex.axis = 0.65, gap.axis = -1)
    invisible(path)
}
