/* The pair evaluation of the mixture sum_i w_i Phi(s_i eta / sqrt(1 + s_i^2 v)), compiled.
 *
 * This file performs the operations of R/mixture_dd.R, one for one and in the same order, on
 * doubles. The bound on the rounding error is proved for that sequence of operations, each of
 * them rounded to the nearest double on its own. Two things would break the sequence, and both
 * are excluded here.
 *
 *   1. A compiler may contract a multiplication and an addition into one fused operation with
 *      a single rounding. The pragmas below forbid it for this file.
 *   2. Intermediate results may be kept in a format wider than double, or the arithmetic may
 *      be relaxed by a fast-math option. C_dd_strict() reports whether the compiler declares
 *      neither.
 *
 * A compiler option can override the pragmas (clang ignores its pragma under
 * -ffp-contract=fast), so C_dd_strict() also tests at run time whether a product and a
 * subtraction in this file are rounded separately.
 *
 * The package calls this kernel only when C_dd_strict() is true and the kernel reproduces
 * stored reference values within the proved bound when the package is loaded. Otherwise it
 * uses the R kernel, which is slower and carries the same bound. */

#include <float.h>
#include <math.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif

#if defined(__FAST_MATH__) || !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0 || \
    FLT_RADIX != 2 || DBL_MANT_DIG != 53
#define DD_STRICT 0
#else
#define DD_STRICT 1
#endif

#define DD_SPLITTER 134217729.0 /* 2^27 + 1, Veltkamp's constant for a 53-bit significand */
#define DD_STEP 64.0            /* the table holds Phi at the multiples of 1 / 64 in [-9, 0] */
#define DD_LAST 576.0           /* 9 * 64, the last index of the table */
#define DD_TAIL_CAP 1.2e-19     /* above Phi(-9) = 1.1286e-19 */
#define DD_SERIES 8             /* the series is cut after the term in d^9 */

typedef struct {
    double hi, lo;
} dd_pair;

/* The sum a + b and its exact rounding error. */
static inline dd_pair two_sum(double a, double b) {
    dd_pair r;
    double s = a + b;
    double bb = s - a;
    r.hi = s;
    r.lo = (a - (s - bb)) + (b - bb);
    return r;
}

static inline dd_pair split_double(double a) {
    dd_pair r;
    double t = DD_SPLITTER * a;
    r.hi = t - (t - a);
    r.lo = a - r.hi;
    return r;
}

/* The product a * b and its exact rounding error. */
static inline dd_pair two_prod(double a, double b) {
    dd_pair r, sa = split_double(a), sb = split_double(b);
    double p = a * b;
    r.hi = p;
    r.lo = (((sa.hi * sb.hi - p) + sa.hi * sb.lo) + sa.lo * sb.hi) + sa.lo * sb.lo;
    return r;
}

/* A stored pair times a double. */
static inline dd_pair pair_times_double(double c_hi, double c_lo, double x) {
    dd_pair p = two_prod(c_hi, x);
    p.lo = p.lo + c_lo * x;
    return p;
}

/* The series sum_{n = 0}^{8} (-1)^n He_n(x) d^(n + 1) / (n + 1)!. The terms from n = 1 on are
 * added from the smallest, and the leading term d is added last. */
static inline double phi_increment(double x, double d) {
    double he_prev = 0.0, he = 1.0, power = d, sign = 1.0, terms[DD_SERIES], sum;
    for (int n = 1; n <= DD_SERIES; n++) {
        double he_next = x * he - (n - 1) * he_prev;
        power = power * d / (n + 1);
        he_prev = he;
        he = he_next;
        sign = -sign;
        terms[n - 1] = sign * he * power;
    }
    sum = terms[DD_SERIES - 1];
    for (int n = DD_SERIES - 2; n >= 0; n--) {
        sum = sum + terms[n];
    }
    return d + sum;
}

/* The mixture at (eta, v) for eta <= 0, and one minus it where `positive` is true. Each of
 * eta and v is zero or of magnitude between 2^-500 and 2^500, which the caller ensures by
 * reducing the arguments first (.mixture_pairs() in R/mixture_dd.R). */
SEXP C_mixture_dd(SEXP eta_, SEXP v_, SEXP positive_, SEXP weight_hi_, SEXP weight_lo_,
                  SEXP scale_hi_, SEXP scale_lo_, SEXP square_hi_, SEXP square_lo_, SEXP cdf_hi_,
                  SEXP cdf_lo_, SEXP density_) {
    const R_xlen_t n = XLENGTH(eta_);
    const int order = LENGTH(weight_hi_);
    const double *eta = REAL(eta_), *v = REAL(v_), *weight_hi = REAL(weight_hi_),
                 *weight_lo = REAL(weight_lo_), *scale_hi = REAL(scale_hi_),
                 *scale_lo = REAL(scale_lo_), *square_hi = REAL(square_hi_),
                 *square_lo = REAL(square_lo_), *cdf_hi = REAL(cdf_hi_), *cdf_lo = REAL(cdf_lo_),
                 *density = REAL(density_);
    const int *positive = LOGICAL(positive_);
    SEXP value_ = PROTECT(allocVector(REALSXP, n));
    double *value = REAL(value_);

    for (R_xlen_t j = 0; j < n; j++) {
        double total_hi = 0.0, total_lo = 0.0;
        if ((j & 0xFFFF) == 0) {
            R_CheckUserInterrupt();
        }
        for (int i = 0; i < order; i++) {
            /* The argument a_i as a pair. */
            dd_pair part = pair_times_double(square_hi[i], square_lo[i], v[j]);
            dd_pair radicand = two_sum(1.0, part.hi);
            double radicand_lo = radicand.lo + part.lo;
            double root_hi = sqrt(radicand.hi);
            dd_pair root_sq = two_prod(root_hi, root_hi);
            double root_lo = (((radicand.hi - root_sq.hi) - root_sq.lo) + radicand_lo) /
                             (2 * root_hi);
            dd_pair numerator = pair_times_double(scale_hi[i], scale_lo[i], eta[j]);
            double arg_hi = numerator.hi / root_hi;
            dd_pair back = two_prod(arg_hi, root_hi);
            double arg_lo = ((((numerator.hi - back.hi) - back.lo) + numerator.lo) -
                             arg_hi * root_lo) / root_hi;

            /* The distribution function, from the table and the series, or from pnorm()
             * confined to [0, 1.2e-19] below the table, whatever pnorm() returns. */
            double index = nearbyint(-arg_hi * DD_STEP), term_hi, term_lo;
            if (index <= DD_LAST) {
                int row = (int) index;
                double x = -index / DD_STEP;
                double d = (arg_hi - x) + arg_lo;
                double increment = density[row] * phi_increment(x, d);
                dd_pair cdf = two_sum(cdf_hi[row], increment);
                double rest = cdf.lo + cdf_lo[row];
                dd_pair product = two_prod(weight_hi[i], cdf.hi);
                term_hi = product.hi;
                term_lo = (product.lo + weight_hi[i] * rest) + weight_lo[i] * cdf.hi;
            } else {
                double tail = pnorm5(arg_hi, 0.0, 1.0, 1, 0);
                if (!(tail >= 0.0)) {
                    tail = 0.0;
                }
                if (tail > DD_TAIL_CAP) {
                    tail = DD_TAIL_CAP;
                }
                term_hi = weight_hi[i] * tail;
                term_lo = 0.0;
            }

            /* The sum of the terms as a pair. */
            dd_pair s = two_sum(total_hi, term_hi);
            total_lo = (total_lo + s.lo) + term_lo;
            total_hi = s.hi;
        }
        if (positive[j]) {
            dd_pair upper = two_sum(1.0, -total_hi);
            value[j] = upper.hi + (upper.lo - total_lo);
        } else {
            value[j] = total_hi + total_lo;
        }
    }
    UNPROTECT(1);
    return value_;
}

/* Zero when a product and a subtraction are rounded separately. The exact square of
 * 1 + 2^-30 is 1 + 2^-29 + 2^-60, which rounds to 1 + 2^-29, so the difference below is zero
 * under separate rounding and 2^-60 when the two operations are fused into one. The operands
 * are volatile, so the expression is evaluated when the package is loaded and not folded by
 * the compiler. */
static double contraction_probe(void) {
    volatile double base = 1.0 + ldexp(1.0, -30), square = 1.0 + ldexp(1.0, -29);
    double x = base, z = square;
    return x * x - z;
}

/* Whether the square root is rounded once. The exact root of 1 + 3 * 2^-52 lies just below the
 * midpoint of 1 + 2^-52 and 1 + 2^-51, so a single rounding returns 1 + 2^-52. A library routine
 * that rounds to an extended format first and to double second returns 1 + 2^-51, as the
 * routine of MinGW does when the call is not compiled to the hardware instruction. */
static int sqrt_rounds_once(void) {
    volatile double radicand = 1.0 + 3.0 * ldexp(1.0, -52);
    double root = sqrt(radicand);
    return root == 1.0 + ldexp(1.0, -52);
}

/* Whether the compiler declares double evaluation of double expressions and no fast-math, and
 * whether this file is in fact compiled without fused operations and with a square root that is
 * rounded once. */
SEXP C_dd_strict(void) {
    return ScalarLogical(DD_STRICT && contraction_probe() == 0.0 && sqrt_rounds_once());
}

static const R_CallMethodDef call_methods[] = {
    {"C_mixture_dd", (DL_FUNC) &C_mixture_dd, 12},
    {"C_dd_strict", (DL_FUNC) &C_dd_strict, 0},
    {NULL, NULL, 0}
};

void R_init_LogisNormIntegral(DllInfo *dll) {
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
