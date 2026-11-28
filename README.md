# Which quadratic form exceeds its one-sixth share more often?

[日本語版](README.ja.md) · [Verification guide](VERIFICATION.md)

Each of the forms $u^2+uv+6v^2$ and $u^2+uv+21v^2$ represents one sixth of all primes in the limit. The second form first exceeds that share at 2,539, when it represents 62 of the first 371 primes. The first form takes until 1,959,241, when it represents 24,356 of the first 146,133. Does the second form also spend more time ahead in the long run?

**Assuming the generalized Riemann hypothesis (GRH) for four specified $L$-functions, the answer is yes on a logarithmic time scale.** For all sufficiently large $X$, the second form has spent more of the interval from 2 to $X$ above one sixth, by over **0.45 percentage points**. The comparison requires no assumption of linear independence among the imaginary parts of the zeros.

## How the project began

Could tools from a Lean proof of GRH for Dirichlet $L$-functions help answer a question about primes represented by quadratic forms? We started with the compact edition of `lsernau/grh-lean`. In an exploratory Lean file, we specialized its zero-location theorem to the quadratic characters modulo 23 and 83. We also explored a Landau lemma that, under suitable hypotheses, shows that a deviation can exceed a given bound at arbitrarily late times. [Upstream zero-location theorem](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Main.lean#L10) · [Landau lemma](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Lib/Analytic/Landau/PolarLandau.lean#L88)

The question here is how *often* each form leads. To compare those frequencies, we assume GRH for all four $L$-functions, check the finite relations among zeros needed in the calculation, and bound the remaining oscillations in mean square. [Derivation of the density bounds](VERIFICATION.md)

## The comparison

For $D=-23,-83$, let $A_D(x)$ count the primes at most $x$ represented by the corresponding form in the table, with $u,v\in\mathbb Z$. Count a prime once even if it has several representations. A form leads when $6A_D(x)>\pi(x)$, with ties excluded. Its cumulative lead proportion on a logarithmic scale is

$$
d_D(X)=\frac{1}{\log X}\int_2^X \mathbf{1}_{\{6A_D(x)>\pi(x)\}}\,\frac{dx}{x}.
$$

This weighting gives each interval from $x$ to $2x$ the same weight.

| Discriminant | Form | Bound assuming GRH |
|---|---|---|
| $-23$ | $u^2+uv+6v^2$ | Upper logarithmic density at most **3.804748297350487884022329%** |
| $-83$ | $u^2+uv+21v^2$ | Lower logarithmic density at least **4.259078236292462337%** |

The upper and lower densities are the limsup and liminf of $d_D(X)$. Their separation is at least **0.454329938941974452977671 percentage points**. The use of limsup and liminf leaves open whether each proportion converges.

![Upper bound for −23 points left from 3.805%. Lower bound for −83 points right from 4.259%. The intervals are disjoint.](figures/density-bounds.png)

## Where the bounds come from

For each $D$, the Hilbert class field of $\mathbb Q(\sqrt D)$ has Galois group $S_3$ over $\mathbb Q$. An unramified prime is represented by the principal form precisely when it splits completely. The identity class has one element out of six. The deviation from one sixth involves two nontrivial characters of $S_3$, the sign character and the two-dimensional standard character. We assume GRH for the corresponding **quadratic Dirichlet $L$-function and weight-one dihedral $L$-function for each $D$**.

For the error $(\log x)(A_D(x)-\pi(x)/6)/\sqrt{x}$, the explicit formula gives a constant drift of $-1/2$ from prime squares and oscillations indexed by zeros. To bound the frequency of a lead, the calculation constructs polynomial inequalities valid at each time, including times when the counts tie. It checks the finite set of frequency relations needed to average these polynomials, then uses mean-square bounds for the contribution of the remaining zeros. This last step carries the bounds back to the original, unsmoothed prime counts. A weak limiting distribution alone would leave open the possibility of mass at the threshold. [Lucile Devin, *Chebyshev’s bias for analytic L-functions*, §§4–5](https://arxiv.org/html/1706.06394)

Nathan Ng's thesis already treats the comparison between a single Frobenius class and all primes. Taking the identity class in Lemma 5.1.1 gives the normalization $6\pi_{\{1\}}(x)-\pi(x)$ for the unramified class count. Section 5.3.1 studies the same two discriminants among its $S_3$ examples and tabulates comparisons *between* conjugacy classes under RH and linear independence. The question addressed here is whether the strict class-versus-all lead occurs more often for one of these two fixed discriminants under GRH alone. [Nathan Ng, *Limiting distributions and zeros of Artin L-functions*, §§5.1 and 5.3.1](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf)

## What you can check

From the repository root, run the following command with Python 3.11 or later. It counts represented primes through both first crossings, then checks input ranges and the final rational arithmetic for three comparisons.

```sh
python verify.py
```

With the Lean toolchain specified in the verification guide, the following commands check the rational bounds in the Lean kernel.

```sh
cd lean
lean FinalOrder26.lean
lean SelectedOrder.lean
```

The first file checks, in the kernel, the direction of each rational endpoint and the exact positive gap in the table. The second checks a smaller certificate whose bounds lie on opposite sides of 4.09%. The analytic passage from prime counts to these endpoints uses the explicit formula, zero data and interval computations outside Lean. The separate mathlib proof verifies the first strict lead for $-83$ at 2,539 by finite arithmetic, including every earlier integer. [Finite Lean proof](lean/finite/First83.lean) · [Verification instructions and scope](VERIFICATION.md)

Independent checks of the analytic argument and the numerical inputs are welcome. Two places where a second calculation matters are the treatment of repeated zero ordinates in the infinite tail and the polynomial inequality at a tie. An issue identifying the equation, input interval or command you checked would make a discrepancy reproducible.
