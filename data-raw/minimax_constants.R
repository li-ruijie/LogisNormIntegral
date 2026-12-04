## Prepare the certified minimax weights, scales, and error bounds for K = 1 to 30 from the
## shipped inst/certs/ CSVs.
##
## Run: Rscript data-raw/minimax_constants.R          (needs the Rmpfr package)
## Output: data/minimax_constants.rda
##
## The decimals are converted through 512-bit MPFR values. as.numeric() on a string of 100
## digits is not correctly rounded and was one unit in the last place off at some constants.
## Each weight and scale is the double nearest to its decimal, and each bound is the smallest
## double not below its decimal, so that the stored double is itself an upper bound.
##
## Every order is a strict certificate, with all weights positive, distinct scales, and an
## error that equioscillates at exactly 2K points. The bound of order K is row K of
## inst/certs/deltas.csv, the supremum over the real line of the error of the stored decimal
## constants, rounded up at the last stored digit, proved in Arb ball arithmetic by
## inst/solver/rigorous_bound_arb.py, and recomputed at mp.dps = 140 (Python mpmath) as a check.
## minimax_delta holds that row rounded up to a double.

suppressPackageStartupMessages(library(Rmpfr))

PREC_BITS <- 512L
nearest_double <- function(decimals) asNumeric(mpfr(decimals, PREC_BITS))
double_above <- function(decimals) toNum(mpfr(decimals, PREC_BITS), rnd.mode = "U")

certs_dir <- file.path("inst", "certs")
if (!dir.exists(certs_dir)) {
    certs_dir <- file.path("..", "inst", "certs")
}
if (!dir.exists(certs_dir)) {
    stop("Cannot locate inst/certs/. Run from the package root.")
}

K_max <- 30L
orders <- seq_len(K_max)

deltas_csv <- file.path(certs_dir, "deltas.csv")
if (!file.exists(deltas_csv)) {
    stop(sprintf("Missing audited-bound file: %s", deltas_csv))
}
audited <- read.csv(deltas_csv, colClasses = "character", stringsAsFactors = FALSE)
stopifnot(all(c("K", "Delta") %in% names(audited)))
stopifnot(identical(as.integer(audited[["K"]]), orders))

read_certificate <- function(K) {
    csv_path <- file.path(certs_dir, sprintf("minimax_k%02d.csv", K))
    if (!file.exists(csv_path)) {
        stop(sprintf("Missing certified file: %s", csv_path))
    }
    df <- read.csv(csv_path, colClasses = "character")
    stopifnot(all(c("i", "weight", "scale") %in% names(df)))
    df <- df[order(as.integer(df[["i"]])), ]
    stopifnot(nrow(df) == K)
    weights <- nearest_double(df[["weight"]])
    scales <- nearest_double(df[["scale"]])
    stopifnot(all(weights > 0))
    stopifnot(abs(sum(weights) - 1) < 1e-12)
    stopifnot(all(scales > 0))
    stopifnot(length(unique(scales)) == K)
    list(K = K, weights = weights, scales = scales)
}

minimax_constants <- orders |>
    Map(f = read_certificate) |>
    `names<-`(paste0("K", orders))
minimax_delta <- audited[["Delta"]] |>
    double_above() |>
    `names<-`(paste0("K", orders))
stopifnot(all(mpfr(minimax_delta, PREC_BITS) >= mpfr(audited[["Delta"]], PREC_BITS)))
stopifnot(all(diff(minimax_delta) < 0))

save(minimax_constants, minimax_delta,
     file = file.path("data", "minimax_constants.rda"),
     version = 3, compress = "xz")

message(sprintf(
    "Wrote %d certified constants (K = 1..%d, all strict) with the bounds of %s to %s",
    length(minimax_constants), K_max, deltas_csv, file.path("data", "minimax_constants.rda")))
