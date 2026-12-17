write_budget_ratio_figure <- function(summary, path) {
    required <- c("n_obs", "budget_ratio", "normalized_variance", "n_failed")
    if (!is.data.frame(summary) || !nrow(summary) || !all(required %in% names(summary)) || anyNA(summary[c("n_obs", "budget_ratio", 
        "n_failed")]) || any(!summary$budget_ratio %in% c(0.6, 0.7, 0.8, 0.9, 1)) || anyDuplicated(paste(summary$n_obs, summary$budget_ratio, 
        sep = ":"))) {
        stop("Malformed budget-ratio plot data.")
    }
    plot_values <- summary$normalized_variance
    plot_values <- plot_values[is.finite(plot_values)]
    if (!length(plot_values)) {
        stop("No empirical variance is estimable; retain failure counts.")
    }
    if (any(summary$n_failed > 0)) {
        warning("Variances condition on successful fits; report failures.", call. = FALSE)
    }
    ratios <- sort(unique(summary$budget_ratio))
    keys <- as.character(ratios)
    colors <- c(`0.6` = "#5299B3", `0.7` = "#679D79", `0.8` = "#F7B2C7", `0.9` = "#CD9470", `1` = "#C7748B")
    symbols <- c(`0.6` = 15L, `0.7` = 18L, `0.8` = 16L, `0.9` = 17L, `1` = 8L)
    lines <- c(`0.6` = 2L, `0.7` = 3L, `0.8` = 1L, `0.9` = 4L, `1` = 5L)
    x <- sort(unique(summary$n_obs))
    xlim <- range(x)
    if (diff(xlim) == 0) 
        xlim <- xlim + c(-1, 1) * max(50, x/10)
    y_limits <- .expanded_range(plot_values)
    grDevices::cairo_pdf(path, width = 10.7, height = 6.4, family = "Times New Roman", pointsize = 14)
    on.exit(grDevices::dev.off(), add = TRUE)
    graphics::layout(matrix(c(2, 1), nrow = 2L), heights = c(1, 5.4))
    graphics::par(mar = c(4.3, 4.8, 0.5, 1), las = 1, cex.axis = 1, cex.lab = 1.12, mgp = c(2.8, 0.8, 0))
    graphics::plot(NA, xlim = xlim, ylim = y_limits, xlab = "Observational sample size (n)", ylab = expression(n %.% Var(hat(tau))), 
        xaxt = "n", bty = "l")
    ticks <- if (length(x) <= 10L) 
        x
    else pretty(range(x), n = 8L)
    graphics::axis(1, at = ticks, labels = format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE))
    for (r in ratios) {
        key <- as.character(r)
        v <- summary[summary$budget_ratio == r, , drop = FALSE]
        v <- v[order(v$n_obs), , drop = FALSE]
        graphics::lines(v$n_obs, v$normalized_variance, type = "o", pch = symbols[key], col = colors[key], lty = lines[key], 
            lwd = if (r == 0.8) 
                2.5
            else 1.7, cex = 0.8)
    }
    if (any(summary$n_failed > 0)) {
        graphics::mtext("Variance among successful replications; failures reported separately", side = 3, line = 0.1, cex = 0.75)
    }
    graphics::par(mar = c(0, 0, 0, 0))
    graphics::plot.new()
    legend_labels <- ifelse(ratios == 0.8, "n/b = 0.8", sprintf("n/b = %.1f", ratios))
    graphics::legend("center", bty = "n", ncol = 3, cex = 0.95, x.intersp = 0.25, y.intersp = 1.1, text.width = max(graphics::strwidth(legend_labels, 
        cex = 0.95)) + graphics::strwidth("   ", cex = 0.95), legend = legend_labels, col = colors[keys], pch = symbols[keys], 
        lty = lines[keys], lwd = ifelse(ratios == 0.8, 2.5, 1.7))
    invisible(path)
}
