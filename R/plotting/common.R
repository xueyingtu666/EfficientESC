rbf_core_methods <- function() c("learned_EfficientESC", "EfficientESC+", "Regret-optimal", "Oracle", "Oracle+")

rbf_budget_methods <- function() c("learned_EfficientESC", "EfficientESC+", "Oracle", "Oracle+")

rbf_require <- function(ok, message) {
    if (length(ok) != 1L || is.na(ok) || !ok) 
        stop(message, call. = FALSE)
}

rbf_pdf <- function(path, width, height, pointsize = 12) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    if (isTRUE(capabilities("cairo"))) 
        grDevices::cairo_pdf(path, width = width, height = height, family = "Times New Roman", pointsize = pointsize)
    else grDevices::pdf(path, width = width, height = height, family = "Times", useDingbats = FALSE, pointsize = pointsize)
}

rbf_expanded_range <- function(x, fraction = 0.04) {
    limits <- range(x, finite = TRUE)
    rbf_require(all(is.finite(limits)), "Plot values must contain finite observations.")
    if (diff(limits) == 0) {
        width <- max(abs(limits[1L]) * fraction, 1)
        limits + c(-width, width)
    }
    else limits + c(-1, 1) * diff(limits) * fraction
}

rbf_n_ticks <- function(x) {
    lower <- max(1000, ceiling(min(x)/1000) * 1000)
    upper <- floor(max(x)/1000) * 1000
    if (lower <= upper) 
        seq(lower, upper, by = 1000)
    else pretty(range(x), n = 8L)
}

rbf_n_axis <- function(x, cex = 1.1) {
    ticks <- rbf_n_ticks(x)
    axis(1, at = ticks, labels = format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE), cex.axis = cex, gap.axis = -1)
}

rbf_recovery_x_axis <- function(x, budget = FALSE) {
    axis(1, at = x, labels = FALSE, tcl = -0.2)
    ticks <- if (budget) 
        sort(unique(x))
    else {
        t <- rbf_n_ticks(x)
        t[t >= min(x) & t <= max(x)]
    }
    axis(1, at = ticks, labels = format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE), cex.axis = 0.65, gap.axis = -1)
}

rbf_budget_x_axis <- function(b, cex = 0.85) {
    b <- sort(unique(b))
    axis(1, at = b, labels = FALSE, tcl = -0.2)
    axis(1, at = b, labels = format(b, big.mark = ",", scientific = FALSE, trim = TRUE), cex.axis = cex, gap.axis = -1)
}

rbf_legend_frame <- function(methods, references = NULL, legend_cex = 1, labels = NULL) {
    st <- method_style(methods)
    if (!is.null(labels)) 
        st$label <- labels
    groups <- list(st[grepl("_adaptive$", st$method), , drop = FALSE], st[grepl("_balanced$", st$method), , drop = FALSE], 
        st[!grepl("_(adaptive|balanced)$", st$method), , drop = FALSE])
    groups <- Filter(function(g) nrow(g) > 0L, groups)
    for (i in seq_along(groups)) {
        core <- groups[[i]]$method %in% rbf_core_methods()
        groups[[i]]$lwd <- ifelse(core, 2.6, 2)
        groups[[i]]$pt_cex <- ifelse(core, 1, 0.8)
    }
    if (!is.null(references) && nrow(references)) {
        refs <- references[!duplicated(references$id), , drop = FALSE]
        groups[[length(groups) + 1L]] <- data.frame(method = paste0("reference_", refs$id), label = refs$label, color = refs$color, 
            lty = refs$lty, pch = NA_integer_, lwd = 2.2, pt_cex = 1, stringsAsFactors = FALSE)
    }
    rows <- max(vapply(groups, nrow, integer(1)))
    cols <- lapply(groups, function(g) {
        if (nrow(g) < rows) {
            blank <- g[rep(NA_integer_, rows - nrow(g)), , drop = FALSE]
            blank$label <- ""
            g <- rbind(g, blank)
        }
        g
    })
    pick <- function(f) unlist(lapply(cols, f), use.names = FALSE)
    list(ncol = length(cols), cex = legend_cex, label = pick(function(g) as.character(g$label)), color = pick(function(g) as.character(g$color)), 
        lty = as.integer(pick(function(g) as.integer(g$lty))), pch = as.integer(pick(function(g) as.integer(g$pch))), lwd = as.numeric(pick(function(g) as.numeric(g$lwd))), 
        pt.cex = as.numeric(pick(function(g) as.numeric(g$pt_cex))))
}

rbf_core_legend <- function(methods, legend_cex = 1, labels = NULL) {
    st <- method_style(methods)
    if (!is.null(labels)) 
        st$label <- labels
    list(ncol = length(st$label), cex = legend_cex, label = st$label, color = st$color, lty = rep(1L, length(st$label)), 
        pch = rep(16L, length(st$label)), lwd = rep(2.6, length(st$label)), pt.cex = rep(1, length(st$label)))
}

rbf_draw_legend <- function(L) {
    par(mar = c(0, 0, 0, 0))
    plot.new()
    text_width <- NULL
    if (isTRUE(L$fit_columns)) {
        rows <- length(L$label)/L$ncol
        text_width <- vapply(seq_len(L$ncol), function(k) {
            i <- seq.int((k - 1L) * rows + 1L, k * rows)
            max(strwidth(L$label[i], cex = L$cex)) + strwidth("   ", cex = L$cex)
        }, numeric(1))
    }
    legend("center", legend = L$label, col = L$color, lty = L$lty, lwd = L$lwd, pch = L$pch, pt.cex = L$pt.cex, ncol = L$ncol, 
        cex = L$cex, bty = "n", x.intersp = 0.7, y.intersp = 1.05, text.width = text_width)
}

rbf_variance_figure <- function(z, path, references = NULL, width = 11.2, band = 1.8, plot_height = 5.4, legend_cex = 1, 
    xlab = "Observational sample size (n)", labels = NULL, legend_frame = NULL) {
    z <- z[is.finite(z$normalized_variance), , drop = FALSE]
    rbf_require(nrow(z) > 0, "No valid normalized-variance estimates to plot.")
    methods <- ordered_methods(unique(z$method))
    if (!is.null(labels)) {
        rbf_require(!anyNA(labels[match(methods, names(labels))]) && setequal(names(labels), methods), "Custom legend labels must name every plotted method.")
        labels <- unname(labels[match(methods, names(labels))])
    }
    L <- if (!is.null(legend_frame)) 
        legend_frame
    else rbf_legend_frame(methods, references, legend_cex, labels)
    ylim <- rbf_expanded_range(c(z$normalized_variance, if (!is.null(references)) references$value else numeric()))
    xlim <- rbf_expanded_range(sort(unique(z$n_obs)))
    rbf_pdf(path, width = width, height = band + plot_height)
    on.exit(dev.off(), add = TRUE)
    layout(matrix(1:2, ncol = 1), heights = c(band, plot_height))
    rbf_draw_legend(L)
    par(mar = c(4.6, 4.8, 0.5, 1), las = 1, cex.axis = 1.1, cex.lab = 1.25, mgp = c(2.8, 0.8, 0))
    plot(NA_real_, NA_real_, xlim = xlim, ylim = ylim, xaxt = "n", bty = "l", xlab = xlab, ylab = expression(n %.% Var(hat(tau))))
    rbf_n_axis(sort(unique(z$n_obs)))
    if (!is.null(references)) 
        for (id in unique(references$id)) {
            a <- references[references$id == id, , drop = FALSE]
            a <- a[order(a$n_obs), , drop = FALSE]
            lines(a$n_obs, a$value, col = a$color[1], lty = a$lty[1], lwd = 2.2)
        }
    st <- method_style(methods)
    for (k in seq_len(nrow(st))) {
        a <- z[z$method == st$method[k], , drop = FALSE]
        a <- a[order(a$n_obs), , drop = FALSE]
        core <- st$method[k] %in% rbf_core_methods()
        lines(a$n_obs, a$normalized_variance, type = "o", col = st$color[k], lty = st$lty[k], pch = st$pch[k], lwd = if (core) 
            2.6
        else 2, cex = if (core) 
            1
        else 0.8)
    }
    invisible(path)
}

rbf_recovery_figure <- function(path, x, probability, rmse, xlab, budget = FALSE) {
    ord <- order(x)
    x <- as.numeric(x)[ord]
    probability <- as.numeric(probability)[ord]
    rmse <- as.numeric(rmse)[ord]
    rbf_require(all(is.finite(x)) & all(is.finite(probability)) & all(is.finite(rmse)), "Recovery summary has missing probabilities or RMSE.")
    span <- diff(range(x))
    if (span <= 0) 
        span <- max(1, abs(x[1]))
    limits <- range(x) + c(-0.025, 0.025) * span
    if (!isTRUE(l10n_info()[["UTF-8"]])) {
        old_ctype <- Sys.getlocale("LC_CTYPE")
        utf8_ctype <- if (.Platform$OS.type == "windows") 
            ".UTF-8"
        else "C.UTF-8"
        new_ctype <- suppressWarnings(Sys.setlocale("LC_CTYPE", utf8_ctype))
        if (is.na(new_ctype) || !nzchar(new_ctype)) 
            stop("A UTF-8 LC_CTYPE locale is required to render the varrho label.", call. = FALSE)
        on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", old_ctype)), add = TRUE)
    }
    rbf_pdf(path, width = 1500/140, height = 700/140)
    on.exit(dev.off(), add = TRUE)
    par(mfrow = c(1, 2), mar = c(5, 5, 2, 1), las = 1)
    plot(x, probability, type = "o", pch = 16, lwd = 3, col = "#000000", xlim = limits, xaxt = "n", bty = "l", xlab = xlab, 
        ylab = expression(P(hat(A) == A^"*")), main = "(a) Outcome-set recovery")
    rbf_recovery_x_axis(x, budget)
    abline(h = 1, lty = 2, col = "#B8E5FA")
    plot(x, rmse, type = "o", pch = 16, lwd = 3, col = "#000000", xlim = limits, xaxt = "n", bty = "l", xlab = xlab, ylab = expression(RMSE(hat("\u03F1")[hat(A)], 
        "\u03F1"[A^"*"]^"*")), main = "(b) Assignment-rule recovery")
    rbf_recovery_x_axis(x, budget)
    invisible(path)
}

rbf_budget_mse_figure <- function(z, path) {
    st <- method_style(rbf_budget_methods())
    ylim <- rbf_expanded_range(z$mse)
    ylim[1] <- max(0, ylim[1])
    rbf_pdf(path, width = 1500/140, height = 6.4)
    on.exit(dev.off(), add = TRUE)
    layout(matrix(1:2, ncol = 1), heights = c(1, 5.4))
    rbf_draw_legend(rbf_core_legend(st$method))
    par(mar = c(4.6, 4.8, 0.5, 1), las = 1, cex.axis = 1.1, cex.lab = 1.25, mgp = c(2.8, 0.8, 0))
    plot(NA_real_, NA_real_, xlim = rbf_expanded_range(sort(unique(z$b))), ylim = ylim, xaxt = "n", bty = "l", xlab = "Total budget (b)", 
        ylab = expression(MSE(hat(tau))))
    rbf_budget_x_axis(z$b)
    for (k in seq_len(nrow(st))) {
        a <- z[z$method == st$method[k], , drop = FALSE]
        a <- a[order(a$b), , drop = FALSE]
        lines(a$b, a$mse, type = "o", col = st$color[k], lty = 1, pch = 16, lwd = 2.6, cex = 1)
    }
    invisible(path)
}

rbf_budget_testing_figure <- function(z, path) {
    st <- method_style(rbf_budget_methods())
    rbf_pdf(path, width = 12, height = 6.2)
    on.exit(dev.off(), add = TRUE)
    layout(matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE), heights = c(1, 5.2))
    rbf_draw_legend(rbf_core_legend(st$method))
    par(mar = c(4.6, 4.8, 2, 1), las = 1, cex.axis = 1, cex.lab = 1.15, mgp = c(2.8, 0.8, 0))
    xlim <- rbf_expanded_range(sort(unique(z$b)))
    for (y in c("size", "coverage")) {
        plot(NA_real_, NA_real_, xlim = xlim, ylim = c(0, 1), xaxt = "n", bty = "l", xlab = "Total budget (b)", ylab = if (y == 
            "size") 
            "Size"
        else "95% confidence interval coverage", main = if (y == "size") 
            "(a) Size"
        else "(b) Coverage")
        rbf_budget_x_axis(z$b)
        abline(h = if (y == "size") 
            0.05
        else 0.95, col = "#888888", lty = 2)
        for (k in seq_len(nrow(st))) {
            a <- z[z$method == st$method[k], , drop = FALSE]
            a <- a[order(a$b), , drop = FALSE]
            lines(a$b, a[[y]], type = "o", col = st$color[k], lty = 1, pch = 16, lwd = 2.6, cex = 1)
        }
    }
    invisible(path)
}

rbf_pilot_figure <- function(summary, path, highlight_color = NULL) {
    required <- c("n_obs", "pilot_multiplier", "normalized_variance", "n_failed")
    rbf_require(is.data.frame(summary) && nrow(summary) > 0 && all(required %in% names(summary)), "Malformed pilot sensitivity summary.")
    rbf_require(!anyDuplicated(paste(summary$n_obs, summary$pilot_multiplier, sep = ":")), "Pilot sensitivity summary has duplicate n/multiplier rows.")
    values <- summary$normalized_variance
    values <- values[is.finite(values)]
    rbf_require(length(values) > 0, "No empirical variance is estimable in the pilot summary.")
    if (any(summary$n_failed > 0)) 
        warning("Some pilot-sensitivity replications failed: plotted variances condition on success; counts stay in the CSV.", 
            call. = FALSE)
    multipliers <- sort(unique(summary$pilot_multiplier))
    colors <- c(`1` = "#4D4D4D", `2` = "#CD9470", `3` = "#F7B2C7", `4` = "#679D79", `5` = "#5299B3")
    if (!is.null(highlight_color)) 
        colors["3"] <- highlight_color
    symbols <- c(`1` = 0L, `2` = 17L, `3` = 16L, `4` = 18L, `5` = 8L)
    line_types <- c(`1` = 6L, `2` = 2L, `3` = 1L, `4` = 4L, `5` = 5L)
    x <- sort(unique(summary$n_obs))
    xlim <- range(x)
    if (diff(xlim) == 0) 
        xlim <- xlim + c(-1, 1) * max(50, x/10)
    ylim <- rbf_expanded_range(values)
    rbf_pdf(path, width = 10.7, height = 6.4, pointsize = 14)
    on.exit(dev.off(), add = TRUE)
    layout(matrix(c(2, 1), nrow = 2L), heights = c(0.9, 5.5))
    par(mar = c(4.3, 4.8, 0.5, 1), las = 1, cex.axis = 1, cex.lab = 1.12, mgp = c(2.8, 0.8, 0))
    plot(NA, xlim = xlim, ylim = ylim, xlab = "Observational sample size (n)", ylab = expression(n %.% Var(hat(tau))), xaxt = "n", 
        bty = "l")
    ticks <- if (length(x) <= 10L) 
        x
    else pretty(range(x), n = 8L)
    axis(1, at = ticks, labels = format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE))
    for (m in multipliers) {
        a <- summary[summary$pilot_multiplier == m, , drop = FALSE]
        a <- a[order(a$n_obs), , drop = FALSE]
        lines(a$n_obs, a$normalized_variance, type = "o", pch = symbols[as.character(m)], col = colors[as.character(m)], 
            lty = line_types[as.character(m)], lwd = if (m == 3L) 
                2.5
            else 1.7, cex = 0.8)
    }
    par(mar = c(0, 0, 0, 0))
    plot.new()
    labels <- as.expression(lapply(multipliers, function(m) bquote(a[P] == .(m))))
    legend("center", bty = "n", ncol = if (length(multipliers) > 4L) 
        length(multipliers)
    else 4L, cex = 1.2, x.intersp = 0.25, seg.len = 1.6, text.width = max(strwidth(labels, cex = 1.2)) + strwidth("   ", 
        cex = 1.2), legend = labels, col = colors[as.character(multipliers)], lty = line_types[as.character(multipliers)], 
        pch = symbols[as.character(multipliers)], lwd = ifelse(multipliers == 3L, 2.5, 1.7))
    invisible(path)
}

rbf_e2_full_budget_figure <- function(z, path, references) {
    methods <- c(paste0("full_budget_A", c("1", "12", "123"), "_balanced"), "learned_EfficientESC", "EfficientESC+", "Oracle", 
        "Oracle+")
    rbf_require(setequal(unique(z$method), methods), "E2 full-budget figure requires its seven saved methods.")
    labels <- setNames(method_label(methods), methods)
    L <- rbf_legend_frame(methods, references, legend_cex = 1.05, labels = unname(labels[methods]))
    L$fit_columns <- TRUE
    rbf_variance_figure(z, path, references, width = 10.8, band = 1.65, plot_height = 5.4, labels = labels, legend_frame = L)
}
