# Which quadratic form exceeds its one-sixth share more often?

[Verification guide](VERIFICATION.md) · [Lean proofs](lean/README.md)

Each of the forms $u^2+uv+6v^2$ and $u^2+uv+21v^2$ represents one sixth of all primes in the limit. The second form first exceeds that share at 2,539, when it represents 62 of the first 371 primes. The first form takes until 1,959,241, when it represents 24,356 of the first 146,133. Does the second form also spend more time ahead in the long run?

**Assuming the generalized Riemann hypothesis (GRH) for four specified $L$-functions, the answer is yes on a logarithmic time scale.** For all sufficiently large $X$, the second form has spent more of the interval from 2 to $X$ above one sixth, by over **0.45 percentage points**. The comparison requires no assumption of linear independence among the imaginary parts of the zeros.

![An arrow points left from 3.805% for discriminant −23 and another points right from 4.259% for discriminant −83. The two ranges are disjoint.](figures/density-bounds.png)

The first form (discriminant $-23$) has an upper logarithmic lead density below **3.805%**. The second ($-83$) has a lower logarithmic lead density above **4.259%**. [Exact bounds and definition](#the-comparison)

A separate calculation recomputes the projection errors and separates the two densities at **4.0865%**. [Proof from prime counts to density bounds](replay/selected-transfer.md) · [Reproduce the numerical comparison](replay/selected-scope.md#a-second-route-recomputes-the-projection-costs) · [Questions for independent review](VERIFICATION.md#questions-for-an-independent-review)

The strong $-23$ upper witness also has a replay. Its 87 polynomial cells give an upper density below **3.801577671195%**. Paired with the recomputed $-83$ lower density of **4.086941157160%**, this separates the two by more than **0.285363485965 percentage points** under the same four GRH assumptions. [Recompute the inputs and endpoints](replay/strong23.md) · [Pass from the finite witness to the prime counts](replay/strong23-transfer.md)

## Research contribution

Nathan Ng already studied the same two discriminants. His thesis gives the comparison of one Frobenius class with all primes in Lemma 5.1.1 and tabulates races between pairs of classes within each field in §5.3.1, assuming RH and linear independence. For races between quadratic residues and nonresidues, Fiorilli obtained density bounds under GRH and a condition on zero multiplicities that is weaker than linear independence. [Ng, *Limiting distributions and zeros of Artin L-functions*, Chapter 5](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf) · [Fiorilli, *Highly biased prime number races*, §2](https://arxiv.org/html/1210.6946#S2)

This project compares the two fields at a common threshold. Although both forms represent the same limiting share of primes, the upper logarithmic lead density for $-23$ lies strictly below the lower logarithmic lead density for $-83$ under the stated GRH. To separate the bounds, we use polynomial inequalities for the strict lead indicator, check the finitely many relations among zero ordinates needed to average those polynomials, and control the remaining oscillations in mean square. The inequalities hold at ties as well. This gives an example where one can order the two lead frequencies without first proving that either frequency converges. [Derivation and reproducible comparison](VERIFICATION.md)

## How the project began

Could tools from a Lean project on GRH for Dirichlet $L$-functions help answer a question about primes represented by quadratic forms? We started with the compact edition of `lsernau/grh-lean`. In an exploratory Lean file, we specialized its zero-location theorem to the quadratic characters modulo 23 and 83. We also explored a Landau lemma that, under suitable hypotheses, shows that a deviation can exceed a given bound at arbitrarily late times. [Upstream zero-location theorem](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Main.lean#L10) · [Landau lemma](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Lib/Analytic/Landau/PolarLandau.lean#L88)

This led to the question studied here: assuming GRH for the four relevant $L$-functions, can we determine which form spends more logarithmic time above its one-sixth share without assuming that the imaginary parts of the zeros are linearly independent?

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

## Where the bounds come from

For each $D$, the Hilbert class field of $\mathbb Q(\sqrt D)$ has Galois group $S_3$ over $\mathbb Q$. An unramified prime is represented by the principal form precisely when it splits completely. The identity class has one element out of six. The deviation from one sixth involves two nontrivial characters of $S_3$, the sign character and the two-dimensional standard character. We assume GRH for the corresponding **quadratic Dirichlet $L$-function and weight-one dihedral $L$-function for each $D$**.

For the error $(\log x)(A_D(x)-\pi(x)/6)/\sqrt{x}$, the explicit formula gives a constant drift of $-1/2$ from prime squares and oscillations indexed by zeros. To bound the frequency of a lead, the calculation constructs polynomial inequalities valid at each time, including times when the counts tie. It checks the finite set of frequency relations needed to average these polynomials, then uses mean-square bounds for the contribution of the remaining zeros. This last step carries the bounds back to the original, unsmoothed prime counts. A weak limiting distribution alone would leave open the possibility of mass at the threshold. [Lucile Devin, *Chebyshev’s bias for analytic L-functions*, §§4–5](https://arxiv.org/html/1706.06394)

## What you can check

For the smaller comparison at **4.09%**, the replay integrates the fixed polynomials over the finite model, checks both tail variance caps and applies the archived projection costs. A second calculation recomputes those costs from the enclosed zeros and separates the same two densities at **4.0865%**. [Reproduce both comparisons and inspect their shared inputs](replay/selected-scope.md)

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

[Japanese summary](README.ja.md)
