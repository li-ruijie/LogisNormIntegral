#!/usr/bin/env Rscript
## Frontier.R: the certified K-vs-Delta frontier for every order K = 1, ..., 50,
## the table of certified minimax constants of the paper. Every order is a
## strict certificate, with all weights positive, distinct scales, and an error
## that equioscillates at exactly 2K points. The package evaluates the orders
## 1 to 30, and the bounds of the orders 31 to 50 are deposited as data in
## certs_31_50/deltas.csv beside those of the lower orders in certs/deltas.csv.
##
## Run from the package root or from inst/reproduction/:
##   Rscript inst/reproduction/Frontier.R
## Or after installing the package:
##   Rscript -e 'source(system.file("reproduction/Frontier.R", package = "LogisNormIntegral"))'

if (!requireNamespace("LogisNormIntegral", quietly = TRUE)) {
    ## Allow running directly from a clone (without installing the package).
    if (!requireNamespace("devtools", quietly = TRUE)) {
        stop("Install LogisNormIntegral first or run from a clone with devtools.")
    }
    pkg_root <- normalizePath(file.path(getwd(), "..", ".."), mustWork = FALSE)
    if (!dir.exists(pkg_root) || !file.exists(file.path(pkg_root, "DESCRIPTION"))) {
        pkg_root <- normalizePath(getwd(), mustWork = TRUE)
    }
    devtools::load_all(pkg_root)
}

## Keep the printed table in one block regardless of the console defaults.
old_options <- options(width = 120L, max.print = 10000L)

## The bounds as the decimal text of the two files. as.numeric() does not round
## a string of 100 digits correctly, so the displayed figures are rounded from
## the text itself.
read_deltas <- function(dir) {
    system.file(dir, "deltas.csv", package = "LogisNormIntegral") |>
        read.csv(colClasses = "character")
}
deltas_text <- rbind(read_deltas("certs"), read_deltas("certs_31_50"))
deltas_text <- deltas_text[order(as.integer(deltas_text[["K"]])), ]
Ks <- as.integer(deltas_text[["K"]])
stopifnot(identical(Ks, 1:50))

## A decimal string rounded to `sig` significant figures, to nearest. A digit
## of 5 at position sig + 1 rounds up, which is the nearest value except at an
## exact tie, and no bound ends in an exact tie.
round_text <- function(s, sig = 10L) {
    parts <- strsplit(s, ".", fixed = TRUE)[[1L]]
    int <- parts[[1L]]
    digits <- paste0(int, if (length(parts) > 1L) parts[[2L]] else "")
    lead <- attr(regexpr("^0*", digits), "match.length")
    exponent <- nchar(int) - lead - 1L
    significant <- paste0(substring(digits, lead + 1L), strrep("0", sig + 1L))
    head <- as.numeric(substr(significant, 1L, sig)) +
        (as.integer(substr(significant, sig + 1L, sig + 1L)) >= 5L)
    carry <- head >= 10^sig
    mantissa <- sprintf("%0*.0f", sig, if (carry) head / 10 else head)
    sprintf("%s.%se%+03d", substr(mantissa, 1L, 1L), substring(mantissa, 2L),
            exponent + as.integer(carry))
}

deltas <- as.numeric(deltas_text[["Delta"]])

df <- data.frame(
    K        = Ks,
    Delta    = unlist(Map(round_text, deltas_text[["Delta"]])),
    Ratio    = c("", sprintf("%.4f", deltas[-1L] / deltas[-length(deltas)])),
    stringsAsFactors = FALSE
)
df <- `names<-`(df, c("K", "Delta_K^star", "Delta_K / Delta_(K-1)"))

cat("Certified minimax constants Delta_K^star for K = 1, ..., 50 (all strict)\n")
cat(strrep("=", 72), "\n", sep = "")
print(df, row.names = FALSE, right = FALSE)
cat(strrep("=", 72), "\n", sep = "")
cat("Delta_K^star is rounded to ten significant figures, to nearest, and is not a bound.\n")
cat("The whole-line upper bounds, to 100 digits, are in certs/deltas.csv (K <= 30) and in\n")
cat("certs_31_50/deltas.csv (K >= 31).\n")
cat(sprintf("The bounds decrease strictly in K: %s\n", all(diff(deltas) < 0)))

## Grid check at every order the package evaluates. The returned double of the
## mixture is within minimax_error(K, rounding = TRUE) = 2^-54 + 1.74e-18 + Delta_K
## of Lambda(z), a proved bound. plogis() carries a rounding error of its own, for
## which R documents no bound, and the allowance of 2 u for it, with u = 2^-53,
## rests on measurement alone. The allowed distance is the sum of the two. From
## K = 13 on the grid maximum exceeds Delta_K by the rounding of the two doubles
## compared, and from K = 19 on it is set by that rounding alone, so there the
## grid measures the rounding of two doubles and not the error of the mixture.
## A bound rounded up at the fourth significant figure, so that the printed
## value is itself a bound.
ceiling_e <- function(x, sig = 4L) {
    e <- floor(log10(x))
    m <- ceiling(x / 10^e * 10^(sig - 1L)) / 10^(sig - 1L)
    sprintf("%.*fe%+03d", sig - 1L, m, as.integer(e))
}
z <- seq(-60, 60, length.out = 120001)
check_order <- function(K) {
    err <- max(abs(plogis(z) - LogisNormIntegral::phi_minimax_mixture(z, K = K)))
    allowed <- LogisNormIntegral::minimax_error(K, rounding = TRUE) + 2 * 2^-53
    sprintf("%5d  %22s  %25.3e  %s", K, ceiling_e(allowed), err,
            if (err <= allowed) "within" else "exceeds")
}
cat("\nGrid check on z = -60, -59.999, ..., 60 for the orders the package evaluates\n")
cat(sprintf("%5s  %22s  %25s\n", "K", "allowed distance", "max |plogis - mixture|"))
cat(paste(unlist(Map(check_order, 1:30)), collapse = "\n"), "\n", sep = "")
cat("The allowed distance, rounded up, is minimax_error(K, rounding = TRUE) + 2 * 2^-53, the\n")
cat("proved bound on the returned double and an allowance of two units of 2^-53 for the rounding\n")
cat("of plogis(). From K = 13 on the grid maximum exceeds Delta_K by the rounding of the two\n")
cat("doubles compared, and from K = 19 on it measures that rounding alone.\n")

options(old_options)
