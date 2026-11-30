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
