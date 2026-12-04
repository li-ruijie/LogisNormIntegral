## Frontier.R: the certified K-vs-Delta frontier shipped with the package, for
## every order K = 1, ..., 30. Every order is a strict certificate, with all
## weights positive, distinct scales, and an error that equioscillates at
## exactly 2K points.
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
options(width = 120L, max.print = 10000L)

Ks <- 1:30

## A bound is displayed rounded up at the fifth significant figure, so that every
## printed value is itself an upper bound.
ceiling_e <- function(x, sig = 5L) {
    e <- floor(log10(x))
    m <- ceiling(x / 10^e * 10^(sig - 1L)) / 10^(sig - 1L)
    sprintf("%.*fe%+03d", sig - 1L, m, as.integer(e))
}

deltas <- Ks |> Map(f = LogisNormIntegral::minimax_error) |> unlist()

df <- data.frame(
    K        = Ks,
    Delta    = unlist(Map(ceiling_e, deltas)),
    Ratio    = c(NA, sprintf("%.4f", deltas[-1L] / deltas[-length(deltas)])),
    Atoms    = Ks,
    stringsAsFactors = FALSE
)
df <- `names<-`(df, c("K", "Certified Delta_K^star <=", "Delta_K / Delta_(K-1)", "Atoms"))

cat("Certified frontier: Delta_K^star for K = 1, ..., 30 (all strict)\n")
cat(strrep("=", 72), "\n", sep = "")
print(df, row.names = FALSE, right = FALSE)
cat(strrep("=", 72), "\n", sep = "")
cat(sprintf("The bounds decrease strictly in K: %s\n", all(diff(deltas) < 0)))

## Empirical check at every order. The returned double of the mixture is within
## minimax_error(K, rounding = TRUE) = 2^-54 + 1.74e-18 + Delta_K of Lambda(z), a proved
## bound. plogis() carries a rounding error of its own, for which R documents no bound,
## and the allowance of 2 u for it, with u = 2^-53, rests on measurement alone. From
## K = 20 on Delta_K lies below the rounding term, and the grid maximum there is set by
## the roundings of the two doubles compared.
z <- seq(-60, 60, length.out = 120001)
check_order <- function(K) {
    err <- max(abs(plogis(z) - LogisNormIntegral::phi_minimax_mixture(z, K = K)))
    delta <- LogisNormIntegral::minimax_error(K)
    allowed <- LogisNormIntegral::minimax_error(K, rounding = TRUE) + 2 * 2^-53
    sprintf("K = %2d   empirical max-|err| (fp64) = %.3e   certified bound <= %s   %s",
            K, err, ceiling_e(delta, 4L), if (err <= allowed) "within" else "exceeds")
}
cat("\n", paste(unlist(Map(check_order, Ks)), collapse = "\n"), "\n", sep = "")
