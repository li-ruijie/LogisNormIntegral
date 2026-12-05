# Certified minimax mixture data for orders 31 to 50

This directory holds the certified $K$-atom minimax mixtures of orders 31 to 50, in the format
of `inst/certs/`. They are deposited as data. The functions of the package evaluate with orders
1 to 30, whose bounds already lie far below the rounding of double precision, and read nothing
from this directory. The orders here serve work in higher precision, in which the mixture

$$
\hat{\Lambda}_K(z) \;=\; \sum_{i = 1}^K w_i^\star \, \Phi(s_i^\star z)
$$

is evaluated from the stored decimals with a multiple-precision normal distribution function.

## Files

| File                                    | Content                                         |
|-----------------------------------------|-------------------------------------------------|
| `minimax_k31.csv` ... `minimax_k50.csv` | Weights and scales of order $K$, 100 digits     |
| `deltas.csv`                            | Whole-line error bound of each order, 31 to 50  |

The schemas are those of `inst/certs/`, namely `i,weight,scale` for a mixture file and
`K,Delta,digits,cert_form,source` for `deltas.csv`, in which `cert_form` is `STRICT` on every
row. At every order the weights are positive and the scales are positive and distinct. The
decimal weights as stored sum to 1 up to a defect $d = 1 - \sum_i w_i$ of magnitude at most
$1.09 \times 10^{-100}$.

## The bounds

Each `Delta` is the supremum over the real line of the absolute error of the mixture for the
exact decimal constants of the paired file, rounded up at the last stored digit, of which
there are 100 at every order, or 99 where the hundredth digit is a zero. The bounds shown here
are rounded up at the fourth significant figure.

| $K$ | $\Delta_K^\star \le$    | $K$ | $\Delta_K^\star \le$    |
|-----|-------------------------|-----|-------------------------|
| 31  | $3.886 \times 10^{-24}$ | 41  | $1.128 \times 10^{-29}$ |
| 32  | $1.051 \times 10^{-24}$ | 42  | $3.266 \times 10^{-30}$ |
| 33  | $2.863 \times 10^{-25}$ | 43  | $9.514 \times 10^{-31}$ |
| 34  | $7.862 \times 10^{-26}$ | 44  | $2.787 \times 10^{-31}$ |
| 35  | $2.176 \times 10^{-26}$ | 45  | $8.205 \times 10^{-32}$ |
| 36  | $6.065 \times 10^{-27}$ | 46  | $2.429 \times 10^{-32}$ |
| 37  | $1.703 \times 10^{-27}$ | 47  | $7.225 \times 10^{-33}$ |
| 38  | $4.811 \times 10^{-28}$ | 48  | $2.160 \times 10^{-33}$ |
| 39  | $1.369 \times 10^{-28}$ | 49  | $6.487 \times 10^{-34}$ |
| 40  | $3.916 \times 10^{-29}$ | 50  | $1.958 \times 10^{-34}$ |

The bounds decrease strictly in $K$ and continue the sequence of `inst/certs/deltas.csv`,
whose last value is $\Delta_{30}^\star \le 1.450 \times 10^{-23}$. Each stored bound is proved
to be an upper bound for its mixture in Arb ball arithmetic by
`inst/solver/rigorous_bound_arb.py`, with the count of critical points complete by a proved
bound. As a floating-point check, each supremum was also recomputed at `mp.dps = 140` (Python
mpmath) by the critical-point search described in `inst/certs/README.md`, which finds exactly
$2K$ critical points with strictly alternating signs at every order.

A bound is a statement about the mixture in exact arithmetic. An evaluation in floating-point
arithmetic adds its own rounding error, which at these orders exceeds the bound in double
precision by many orders of magnitude. The least weight is $1.3 \times 10^{-17}$ at $K = 50$.

## Provenance and accuracy

Each order was extrapolated from the three orders below it and solved by Remez exchange with an
exact-Jacobian Newton step, at 350 working digits for $K = 31$ and 10 more for each order above,
to 540 at $K = 50$ (Python mpmath). The solve was repeated at 60 further digits as a check, and
the two solutions agree to at least 329 digits. The stored constants come from the same Newton
equioscillation solve as those of `inst/certs/` (`mp.dps = 160`), seeded with the exchange
solution, with residuals at most $6.0 \times 10^{-161}$. Every stored weight and scale equals
the exchange solution rounded to 100 significant digits, at every order.

The equioscillation system becomes worse conditioned as the order grows, and the Newton solve
loses 16 digits at $K = 31$ and 26 at $K = 50$. Its 60 guard digits cover that loss, where 15
would leave the last eleven digits wrong at $K = 50$. The $2K$ extrema of the stored decimals
agree in magnitude to a relative spread of $1.2 \times 10^{-77}$ at $K = 31$ and
$3.3 \times 10^{-68}$ at $K = 50$, which is the rounding of the hundredth digit measured
against the bound. The bounds do not depend on that rounding, since each bound is the supremum
for the decimals as stored.

## Verification

From the root of a checkout of the package source:

```bash
python inst/solver/verify_deltas_csv.py inst/certs_31_50
python inst/solver/rigorous_bound_arb.py inst/certs_31_50 31 50 --deltas inst/certs_31_50/deltas.csv
```

The first command recomputes every bound of `deltas.csv` at `mp.dps = 140`, as a floating-point
check. The second proves every bound in ball arithmetic and ends with `ALL PROVED`. A third
command,

```bash
python inst/solver/prove_parameters_arb.py inst/certs_31_50 31 50
```

proves in ball arithmetic that every weight and scale of this directory is the corresponding
parameter of the minimax mixture rounded to 100 significant digits. The requirements of all three
are listed in `inst/solver/README.md`.
