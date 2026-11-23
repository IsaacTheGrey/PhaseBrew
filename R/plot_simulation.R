plot.phaseweave_simulation <- function(x, y = NULL,
                                      metric = c("power", "wrong_clock_rate", "fdp"),
                                      ...) {
    metric <- match.arg(metric)
    tab <- x$summary
    value <- tab[[metric]]
    error <- tab[[paste0(metric, "_mcse")]]
    if (!any(is.finite(value))) {
        stop("This metric is undefined for every schedule. Check the period and truth settings.")
    }
    labels <- paste0(tab$schedule, "  (n=", tab$n_planned, ")")
    pos <- rev(seq_len(nrow(tab)))
    xlabel <- switch(metric, power = "Power", wrong_clock_rate = "Wrong-clock rate",
                     fdp = "Mean false discovery proportion")
    old <- graphics::par(mar = c(4.5, max(5, min(16, max(nchar(labels)) * 0.6)), 2, 1.2))
    on.exit(graphics::par(old))
    args <- utils::modifyList(list(x = NA_real_, y = NA_real_, type = "n",
                                   xlim = c(0, 1), ylim = c(0.5, nrow(tab) + 0.5),
                                   yaxt = "n", bty = "n", xlab = xlabel, ylab = ""), list(...))
    do.call(graphics::plot, args)
    graphics::axis(2, at = pos, labels = labels, las = 1, lwd = 0, lwd.ticks = 0)
    graphics::abline(v = seq(0, 1, 0.2), col = "grey90")
    has_error <- is.finite(value) & is.finite(error)
    graphics::segments(pmax(0, value[has_error] - error[has_error]), pos[has_error],
                       pmin(1, value[has_error] + error[has_error]), pos[has_error],
                       col = "#17756D", lwd = 2.5)
    graphics::points(value, pos, pch = 21, bg = "#17756D", col = "white", cex = 1.6)
    if (any(!is.finite(value))) {
        graphics::text(0.02, pos[!is.finite(value)], "undefined", pos = 4,
                       col = "grey40", cex = 0.8)
    }
    graphics::mtext("Means across simulations with one Monte Carlo SE",
                    side = 1, line = 3.1, cex = 0.75, col = "grey35")
    invisible(x)
}
