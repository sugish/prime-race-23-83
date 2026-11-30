# Which quadratic form exceeds its one-sixth share more often?

The forms $u^2+uv+6v^2$ (discriminant $-23$) and $u^2+uv+21v^2$ ($-83$) each represent one sixth of the primes in the limit. **Assuming GRH for four $L$-functions, the lower logarithmic density of times when the second form exceeds that share is strictly greater than the upper logarithmic density for the first.** For each discriminant the hypothesis applies to the quadratic Dirichlet and weight-one dihedral $L$-functions. The comparison requires neither linear independence of zero ordinates nor the existence of either limiting lead density.

## The comparison

| Numerical evidence | Lower bound on the gap (percentage points) | What you can check |
|---|---:|---|
| Four archived endpoint witnesses | $\ge 0.454329938941974452977671$ | Verify the four file hashes and the exact subtraction of the upper endpoint for $-23$ from the lower endpoint for $-83$. [Fixed record](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/records/release26.json) |
| Recalculation from the public inputs | $>0.285363485965$ | Rebuild the 87-cell upper bound for $-23$ and a different lower bound for $-83$ from the polynomial and zero data. [Fixed calculation and exact endpoints](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/replay/strong23.md#compare-with-the-recomputed-lower-bound) |

The first row uses version 26 of the numerical witness ledger. The repository supplies its four endpoint files and records the hash of the full ledger. The public recalculation uses a stronger upper bound for $-23$ together with a smaller lower bound for $-83$. Both rows use the same four GRH assumptions. [Scope of the two calculations](VERIFICATION.md#release-26-and-the-recomputed-upper-bound)

![Archived bounds on the logarithmic lead densities. The upper bound for −23 lies below 3.805%, and the lower bound for −83 exceeds 4.259%.](figures/density-bounds.png)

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
