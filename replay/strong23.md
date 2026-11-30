# Recomputing the strong upper bound for discriminant −23

The strict lead event is $6A_{-23}(x)>\pi(x)$, where $A_{-23}$ counts primes represented by $u^2+uv+6v^2$. This replay uses the 87-cell polynomial from the strong upper witness. The [4.0865% comparison](selected-scope.md#a-second-route-recomputes-the-projection-costs) uses a different polynomial and gives the lower bound for $-83$ used below.

## Reconstruct the finite inequality

From a fresh clone, with Python 3.11 or later and [python-flint 0.9.0](https://pypi.org/project/python-flint/0.9.0/), run `python replay/strong23.py`. Alternatively, `uv run replay/strong23.py` selects the declared dependency. This step reads three ZIP files distributed in `replay/`. Two contain the 40,407 positive zero enclosures up to height 10,000. The third contains the degree-1010 polynomial, the coefficients of the 87 replacements and their rational slack. The script checks the input hashes and rebuilds the estimates below.

| Quantity | Direction | Result |
|---|---|---:|
| Repaired quartic mean $g$ | lower bound in probability | 0.96431552464021280543048676539047 |
| Sum of 87 gains $\Delta$ | lower bound in probability | $343678085622906767744/10^{24}$ |
| High-frequency projection norm $q$ | upper bound | 0.0196431094761652324887198 |
| Reflected curvature $K$ | upper bound | 26.7660650376403615304624313 |
| Variance above height 10,000, $V$ | input upper bound | $371467926623/4000000000000000$ |

The pointwise check for the 87 replacements covers 205,121 closed boxes, to depth 44. The original quartic check visits 81,166 Bernstein nodes. The gain and quartic mean are in probability, so the gain alone saves about 0.03437 percentage points. [Finite integration](strong23.py) · [Pointwise inequalities](strong23_strips.py) · [Projection](strong23_projection.py) · [Curvature](strong23_curvature.py)

The finite calculation returns the strict upper estimate

$$100(1-g-\Delta+q\sqrt V+KV)<3.801577671195.$$

Applying this as a percentage to the primes requires GRH for the two $-23$ functions, the zero counts, the bounded frequency-relation exclusions for these particular monomials, and the variance cap $V$. The finite command takes these inputs as given. The [original upper witness](../records/witnesses/upper23-audit.json) uses its own projection charge and reports $3.804748297350487884022329\%$.

## Rebuild the inputs

The [public Linux run at `117d651`](https://github.com/sugish/prime-race-23-83/actions/runs/46363438016) records a separate log for each stage. To repeat it, open [the strong-upper-bound workflow](../.github/workflows/strong23.yml) in GitHub Actions, choose **Run workflow**, and select `all`. The high-precision signs through 10,000 in the first row also have their own workflow in the [zero verification guide](zero_provenance.md).

| What the input establishes | Reproduction guide |
|---|---|
| Every positive zero through 10,000 is in one of the 40,407 high-precision boxes used by the polynomials. | [Independent contour counts](zero_provenance.md) · [450-decimal signs in the low band](refined_low23.md) · [450-decimal signs in the high band](refined23.md) |
| The constant terms computed by the moment program are the true time averages for these monomials. | [Relation lemma and its nine exhaustive searches](strong23_relations.md). The quartic search allows four additional terms at head degree 1,014. The sextic search treats the specific inner and outer supports at degree 1,016. |
| The pairs subtracted in the variance estimate consist of distinct zeros above 10,000. | [Endpoint signs and contour counts through 80,000](strong23_zeros.md). The positive lists have 147,536 Dirichlet and 255,148 dihedral ordinates. |
| The variance bound includes the infinitely many zeros above 80,000, including possible common or repeated ordinates. | [Bandwidth-20 detector and positive pair subtraction](strong23_tail.md) · [Direct signed sum over 25,617,272 prime powers](strong23_raw.md). The pair sum uses 843,074,428 unordered pairs. |
| The polynomial inequality applies at ties and passes from the actual residual to the strict prime lead. | [Proposition and proof](strong23-transfer.md). |

## Compare with the recomputed lower bound

For the other discriminant run `uv run replay/selected_full.py`. Its lower bound rounds down to $4.086941157160\%$. Under GRH for the four indicated $L$-functions, the two one-sided bounds give

$$
100\bigl(\liminf_{X\to\infty} d_{-83}(X)-\limsup_{X\to\infty}d_{-23}(X)\bigr)
> 0.285363485965.
$$

The separation is in percentage points. The strict sign follows from the upward rounding in the $-23$ command. The [reported gap of 0.454329938941974452977671 percentage points](../README.md#the-comparison) uses a different $-83$ witness. [Derivation of the recomputed lower bound](selected-transfer.md)
