# Replaying the selected 4.09% witness

Under GRH for the four specified $L$-functions, the published upper logarithmic density for $-23$ is at most **4.086435528511%** and the lower logarithmic density for $-83$ is at least **4.091446474434%**. This page follows the bandwidth-17 computation in [records/selected.json](../records/selected.json). The [4% replay](README.md) uses different finite witnesses and tail budgets.

From the repository root, run

```sh
python -B replay/selected_tail.py
uv run replay/selected_finite.py
```

The first command requires only the Python 3.11+ standard library. The second uses python-flint 0.9.0 for outward-rounded interval arithmetic.

| Component | Recomputed in these two commands | Earlier evidence used as input |
|---|---|---|
| Finite polynomial | Rebuilds the pointwise quartic inequalities, including ties. Integrates the finite terms and middle-band diagonal terms. | Fixed polynomial candidates, certified zero tables, finite nonresonance receipts. |
| Far-tail variance | Rebuilds the pair sums, verifies a gamma-factor bound by rational arithmetic, and compares each resulting variance with the exact budget used by the finite witness. | Three logged intervals per discriminant, the zero boxes, and the endpoint sign receipts described below. |
| Transfer to the race | Subtracts the stored charges and verifies both published percentage bounds by outward comparison. | Projection, curvature and rounding estimates in the original witnesses. The explicit-formula and logarithmic mean-square argument is given in [VERIFICATION.md](../VERIFICATION.md). |

The finite replay gives an upper bound of 4.086119% for $-23$, rounded up, and a lower bound of 4.091776% for $-83$, rounded down. The two original reintegration files are pinned by the hashes in the selected record. The code checks cut membership, counts and disjointness of the enclosed zeros and reads the finite relation receipts. Certification of those zeros and exclusion of the stated finite relations are earlier steps. [Finite calculation](selected_finite.py) · [Quartic repair](selected_quartic.py)

### A second route recomputes the projection costs

Run `uv run replay/selected_full.py` from the repository root. Starting with the same fixed polynomials, enclosed zeros, finite relation exclusions and two bandwidth-17 variance caps, it recomputes the projection, curvature and rounding costs. For $-83$ it prices the error across 50 frequency cutoffs. With outward rounding, it gives

$$
\overline\delta_{-23}\le 4.085871484609\% < 4.0865\%
<4.086941157160\% \le \underline\delta_{-83}.
$$

Thus the strict ordering survives a separate calculation of these costs. The first route uses the original projection charges to clear 4.09%. The second clears 4.0865%. Both use the logarithmic mean-square transfer and the same GRH hypotheses. [Proposition connecting these endpoints to primes](selected-transfer.md) · [End-to-end calculation of the costs](selected_full.py) · [Upper projection](selected_upper_projection.py) · [Lower projection and band prices](selected_lower_projection.py) · [Gram estimates](selected_projection_math.py)

## Which finite relations can be checked from the zero boxes?

For the common head and degree-two checks, run the following command.

~~~sh
python -I -B replay/selected_relations.py
~~~

Here the **head** consists of the 80 or 120 waves of largest amplitude. The command excludes all nontrivial relations supported on the head with coefficient $\ell^1$ norm at most 844. It also allows up to two signed additional ordinates through height 5,000, with repetitions. It checks 18,469 additional ordinates for $-23$ and 20,470 for $-83$. The following exhaustive searches supply the higher-degree and higher-band checks used by the two selected witnesses. [Common relation verifier](selected_relations.py)

| Run from the repository root | Head coefficient bound and additional terms checked |
|---|---|
| `python -I -B replay/relations_quartic23.py` | $-23$, bound 844 and up to four other ordinates below 5,000. Eight direct partitions cover 682,244,861 two-term states each. [Proof, results and C11 build](relations_quartic23.md) |
| `uv run replay/relations_high23.py` | $-23$, bound 842 and one ordinate between 5,000 and 10,000 plus up to two below 5,000. A separate check allows bound 844 and up to two terms both in the upper band. [Search and input checks](relations_high23.py) |
| `uv run replay/relations_full83.py` | $-83$, bound 844 and up to four additional ordinates below 1,500, or bound 842 and one between 1,500 and 5,000 plus up to two below 1,500. The command also runs the degree-two check through 5,000. [Proof, results and resource requirements](relations_full83.md) |

These finite checks exclude relations in the listed ranges, conditional on the enclosed ordinates. They allow repeated terms and remove trivial cancellations. Full linear independence of either zero set remains unnecessary. Manually running the repository's verification workflow on GitHub Actions also runs the three exhaustive searches.

The four coarse zero tables can themselves be regenerated from the completed functions. Through height 10,000 there are respectively 15,132 and 25,275 positive ordinates for $-23$, and 17,175 and 27,317 for $-83$. The run through height 20,000 also checks the 98,138 additional intervals used for the tail pair savings. For each series it tests disjoint sign-changing intervals and obtains a count with multiplicity by a separate contour calculation. Both tests share the theta integrals and error estimates. [Coarse enclosures, contour counts and commands](zero_provenance.md)

The bounded-relation searches need narrower intervals. In six batches the endpoint programs evaluate both ends of all 40,407 refined intervals for $-23$ through 10,000 (450 decimal places) and all 20,590 for $-83$ through 5,000 (650 places). A sign change inside the matching coarse interval places its unique zero in the fine interval. In the raw prime-power detector each of the 17,104 intervals at 105 places is checked to contain its corresponding finer interval. Choose the **refined** suite in the GitHub Actions workflow to run all six batches, or follow the individual commands. [Low band for $-23$](refined_low23.md) · [High band for $-23$](refined23.md) · [650-decimal endpoints for $-83$](refined83.md)

## Where the far-tail saving comes from

Write $T=10{,}000$, $w(t)=1/(4+t^2)$ and $\mu_t=m_\chi(t)+2m_f(t)$ at each distinct positive ordinate. The variance for $t>T$ is

$$
V=\sum_{t>T}\frac{\mu_t^2}{18(1/4+t^2)}.
$$

The positive detector for $L_\chi L_f^2$ uses $h(v)=(\sin(17v/2)/(17v/2))^2$, with $h(0)=1$. Multiplying the detector at $t$ by $\mu_t w(t)$ and summing gives a diagonal and nonnegative off-diagonal terms. After division by 18 and multiplication by $(T^2+4)/(T^2+1/4)>1$, the diagonal dominates $V$. For two distinct certified ordinates $t,u>T$, one may therefore subtract at least $\mu_t\mu_u(w(t)+w(u))h(t-u)/18$ from the raw upper bound. This counts coincident unknown zeros with their full grouped multiplicity. The four GRH hypotheses suffice for this step. [Explicit-formula framework, Booker, §3](https://arxiv.org/abs/math/0507502)

The code merges the two series on $T<t<2T$ and keeps pairs one or two positions apart. For a certified upper bound $v$ on their distance, integrating $\cos x\ge1-x^2/2$ gives $h(t-u)\ge\max(0,1-17^2 v^2/24)^2$. The integer computation rounds both weights down. It reproduces the two archived exact rational pair sums for each discriminant.

| $D$ | Boxes in the band | Positive pairs at rank 1 / 2 | Pair saving, rounded down | New net upper bound, rounded up | Required cap |
|---|---:|---:|---:|---:|---:|
| $-23$ | 47,026 | 33,844 / 7,929 | 0.00002379207376 | 0.000136994369 | 0.000138 |
| $-83$ | 51,112 | 39,565 / 11,693 | 0.00002962103840 | 0.000153421834 | 0.000154 |

The three logged intervals bound the tail mass $M=\sum\mu_t w(t)$, the log moment $J=\sum\mu_t w(t)\log(t/T)$, and the signed prime-power correction $C$, including its factor $-2/17$. The independent gamma estimate shifts each digamma argument by 11 using its recurrence. Binet's formula and an elementary integral bound then give $G=23.17$ for $-23$ and $G=25.10$ for $-83$ as upper bounds for the constant part. Before the pair saving the variance is at most

$$
\frac{T^2+4}{18(T^2+1/4)}
\left[\frac2{17}\left(GM+\frac52 J\right)+C\right].
$$

The gamma calculation uses a rational lower bound for the exponential to check the logarithms. As a separate comparison, applying the same pair sums to the original printed raw detector also yields both required caps. [Rational gamma bound](selected_arch.py) · [Binet's formula](https://dlmf.nist.gov/5.9.E15) · [Pair calculation](selected_tail.py)

The four band tables come from [bulk-data.zip](bulk-data.zip). At packaging, every band center rounded down to a multiple of $10^{-12}$ agreed with the original height-20,000 table. The short verifier checks the digests of those ordered sequences, the original parent digests, the signed-box counts and the reported endpoint-error margins. The two original detector logs, four sign receipts, original exact rank sums and the four sequence digests occupy 6,059 bytes in [selected-tail-data.zip](selected-tail-data.zip).

## Rebuild the signed prime-power detector

To recompute the raw detector from the height-10,000 zero tables and refined low-lying zero intervals, run this command from the repository root.

~~~sh
uv run replay/selected_raw.py
~~~

For each discriminant this run computes $M$ from the completed logarithmic derivative, bounds $J$ by an integral of the tail Stieltjes transform and recomputes $C$ from all 1,517,020 prime powers through $\lfloor e^{17}\rfloor=24{,}154{,}952$. A Green function yields the full cosine sum at each prime power. An interval Fourier transform and interpolation bound subtract the known zeros' contribution. The final check compares the upper endpoint of the recomputed raw variance with the exact ceiling used in the archived pair calculation. This route uses the original detector implementation and its analytic estimates. The finite zero enclosures, counts and refined low-lying intervals remain inputs. [Isolated launcher](selected_raw.py) · [Detector source, estimates and refined intervals](selected-raw-inputs.zip)

In both isolated runs the printed intervals for $M$ and $J$ matched the original logs. The signed-correction intervals were contained in the earlier intervals. Both raw ceilings passed before applying any pair saving.

| $D$ | Recomputed signed correction | Recomputed raw upper endpoint | Archived raw ceiling |
|---|---:|---:|---:|
| $-23$ | $0.000400\pm0.000000723$ | 0.00016112350958010136 | 0.0001611270042474209 |
| $-83$ | $0.000416\pm0.000000647$ | 0.0001833922205973177 | 0.0001833960338391158 |
