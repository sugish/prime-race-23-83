# Which quadratic form exceeds its one-sixth share more often?

The forms $u^2+uv+6v^2$ (discriminant $-23$) and $u^2+uv+21v^2$ ($-83$) each represent one sixth of the primes in the limit. **Assuming GRH for four $L$-functions, the lower logarithmic density of times when the second form exceeds that share is strictly greater than the upper logarithmic density for the first.** For each discriminant the hypothesis applies to the quadratic Dirichlet and weight-one dihedral $L$-functions. The comparison requires neither linear independence of zero ordinates nor the existence of either limiting lead density.

**Research paper.** Hiroki Sugishita, *Logarithmic lead densities for the principal forms of discriminants −23 and −83* (1 December 2026). Theorem 1.1 separates the two densities by **more than 0.285363485965 percentage points** using publicly reproducible endpoints. Sections 2–4 give the arithmetic reduction, the transfer to strict lead events and the numerical certificate. [Read or cite the fixed PDF](https://github.com/sugish/prime-race-23-83/blob/183cf3d4cb0bafd6ed4c79008a9eb1a61757626a/paper/lead-densities.pdf) · [Zenodo DOI 10.5281/zenodo.24745936](https://doi.org/10.5281/zenodo.24745936) · [LaTeX sources](paper/) · [Reproduce both endpoints](VERIFICATION.md#reproducing-the-two-rows)

## The comparison

The gap is the lower logarithmic lead density for $-83$ minus the upper logarithmic lead density for $-23$, in percentage points. Both bounds below assume the four GRH hypotheses above. Run the commands from the repository root with Python 3.11 or later. The two `uv` commands install their declared interval-arithmetic dependency.

| Calculation and commands | Upper bound for $-23$ (%) | Lower bound for $-83$ (%) | Gap (percentage points) |
|---|---:|---:|---:|
| [Check four archived witnesses](records/release26.json)<br>`python verify.py` | $\le 3.804748297350487884022329$ | $\ge 4.259078236292462337$ | $\ge 0.454329938941974452977671$ |
| [Recompute the two endpoints](replay/strong23.md#compare-with-the-recomputed-lower-bound)<br>`uv run replay/strong23.py`<br>`uv run replay/selected_full.py` | $<3.801577671195$ | $\ge 4.086941157160$ | $>0.285363485965$ |

![Both comparisons on one percentage scale. The archived upper and lower bounds are about 3.80475% and 4.25908%. The recomputed bounds are about 3.80158% and 4.08694%. Each left-pointing arrow is an upper bound for −23 and each right-pointing arrow a lower bound for −83.](figures/density-bounds.png)

The first command checks the hashes of the four archived endpoint files and prints their conservative gap. In the second row, take the strict upper bound from the last line of `strong23.py` and the outward percentage bound in the **`D=-83`** block of `selected_full.py`. The smaller lower bound for $-83$ accounts for the smaller gap, even though the upper bound for $-23$ improves. [Inputs, expected output and CI logs](VERIFICATION.md#reproducing-the-two-rows)

## Research contribution

Ng studied the same discriminants. His thesis gives a comparison of one Frobenius class with all primes and tabulates races between classes within each field under RH and linear independence. For quadratic residue races, Fiorilli obtained density bounds under GRH and a condition on zero multiplicities weaker than linear independence. Here **the two fields are compared at the same one-sixth threshold**. Polynomial inequalities valid even at a tie, finite checks of relations between zero ordinates, and mean-square control of the remaining oscillations give separate upper and lower bounds for the strict prime-counting events. [Ng, Chapter 5](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf) · [Fiorilli, §2](https://arxiv.org/html/1210.6946#S2) · [Transfer to the strict $-23$ event](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/replay/strong23-transfer.md) · [Transfer for the $-83$ lower bound](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/replay/selected-transfer.md)

## When does each form first lead?

At **2,539**, the form of discriminant $-83$ represents 62 of the first 371 primes. The form of discriminant $-23$ first leads at **1,959,241**, with 24,356 of 146,133 primes. Both first crossings are finite counts and hold unconditionally. The $-83$ crossing also has a Lean proof from the definitions of prime and representable. [Finite counts and checks](VERIFICATION.md#choose-a-check) · [Fixed Lean proof](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/lean/finite/First83.lean)

## Where the bounds come from

Write $A_D(x)$ for the number of primes up to $x$ represented by the form of discriminant $D$, counting each prime once. Its proportion of logarithmic time in the lead is

$$
d_D(X)=\frac{1}{\log X}\int_2^X \mathbf{1}_{\{6A_D(x)>\pi(x)\}}\,\frac{dx}{x}.
$$

Each interval from $x$ to $2x$ carries the same weight. Ties contribute zero. The gap in the table is $100(\liminf_{X\to\infty} d_{-83}(X)-\limsup_{X\to\infty} d_{-23}(X))$.

In each Hilbert class field the Galois group is $S_3$. The represented unramified primes split completely, accounting for their limiting share of one sixth. In the explicit formula for the normalized error, prime squares contribute a constant drift of $-1/2$. The zeros supply the oscillating terms. [Derivation and assumptions](VERIFICATION.md#what-links-the-calculation-to-primes) · [Devin, §§4–5](https://arxiv.org/html/1706.06394)

## What you can check

Run the following command from the repository root with Python 3.11 or later. It recomputes both first crossings by counting primes, verifies the four archived witness files and checks the final rational inequalities.

~~~sh
python verify.py
~~~

The Lean endpoint theorems check rational inequalities given the numerical endpoints. The analytic transfer from the zeros to strict prime counts and the interval computations are documented separately. We welcome checks of the treatment of common or repeated zero ordinates and of the inequality at ties, as well as references to an earlier ordering of these two strict lead densities under the same hypotheses. [Lean commands and scope](lean/README.md) · [Numerical replay](replay/strong23.md) · [Questions for independent review](VERIFICATION.md#questions-for-an-independent-review)

## How the project began

The initial exploration used the compact edition of `lsernau/grh-lean` to specialize a zero-location theorem to the quadratic characters modulo 23 and 83. A Landau lemma on arbitrarily late excursions motivated the question about time spent above one sixth. [Upstream zero-location theorem](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Main.lean#L10) · [Landau lemma](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Lib/Analytic/Landau/PolarLandau.lean#L88)

[Japanese summary](README.ja.md)
