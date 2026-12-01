# How to check the comparison

[Research paper, Theorem 1.1 and Sections 2–5](paper/lead-densities.pdf) · [English overview](README.md) · [Japanese summary](README.ja.md)

### Reproducing the two rows

**Archived witnesses.** Run `python verify.py` from the root. It authenticates the four files listed in `records/release26.json`, takes the larger of the two upper endpoints and the smaller of the two lower endpoints, and checks their difference as a rational number. The comparison uses the archived numerical work behind those files. The following lines identify this row among the other checks in the same command. [Fixed release-26 inputs](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/records/release26.json)

~~~text
Release 26 (percent): 3.804748297350487884022329 < 4.259078236292462337
Release 26 gap (percentage points): >= 0.454329938941974452977671
~~~

**Public recalculation.** The two commands below run the finite endpoint calculations using the distributed inputs and python-flint 0.9.0. Each reads input files relative to its own location. Run them from the repository root.

| Command | Inputs | Line to read |
|---|---|---|
| `uv run replay/strong23.py` | `replay/strong23-data.zip` for the polynomial and 87 replacements, `replay/selected-finite-data.zip` and `replay/relations_high23_data.zip` for the zero enclosures. | The last line reads `strict -23 upper < 3.801577671195%` |
| `uv run replay/selected_full.py` | `records/selected.json`, `replay/selected-finite-data.zip`, `replay/bulk-data.zip` and the referenced files in `replay/evidence/old-work/race-three-high/`. | The `D=-83` block reads `outward percentage bound = 4.086941157160` |

Subtracting the rounded upper endpoint from the rounded lower endpoint gives `4.086941157160 − 3.801577671195 = 0.285363485965` percentage points. The strict upper inequality for $-23$ makes the density gap strictly larger than this difference. The final line of `selected_full.py` compares its *own* two endpoints to 4.0865%. [Published endpoint calculation](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/replay/strong23.md#compare-with-the-recomputed-lower-bound)

The numerical commands take zero enclosures, frequency-relation checks and tail bounds as inputs. To audit those inputs and the analytic transfer under the four GRH hypotheses, follow the [strong upper guide](replay/strong23.md#rebuild-the-inputs) and the [selected lower guide](replay/selected-scope.md). The Linux logs record the 14 strong-upper jobs at [`117d651`](https://github.com/sugish/prime-race-23-83/actions/runs/46363438016) and the root verifier and selected endpoint replay at [`0135230`](https://github.com/sugish/prime-race-23-83/actions/runs/46420171949).

### Choose a check

| Question | From a fresh clone | What the check uses |
|---|---|---|
| Where does each form first lead? Do the reported bounds separate? | Run `python verify.py` at the repository root. | Python 3.11+ standard library. An integer sieve, enumeration of both quadratic forms, the recorded witnesses and rational arithmetic. |
| Does Lean prove that 2,539 is the first lead for $D=-83$? | Run the finite project in [lean/README.md](lean/README.md). | Lean 4.34.1, pinned mathlib, integer primality and representability. No GRH assumption. |
| Does the final rational comparison follow in the Lean kernel? | In `lean`, run `lean FinalOrder26.lean` and `lean SelectedOrder.lean`. | Lean 4.33.1 standard library. The endpoints are inputs to these theorems. |
| Can I follow the numerical evidence for an ordering? | Use the [portable numerical replay](replay/README.md). | Selected finite and tail certificates, enclosed zeros, and the stated mathematical transfer. |
| Can I rebuild the smaller comparison from the functions themselves? | In GitHub Actions select **Run workflow → all**, or run the commands in the [selected witness guide](replay/selected-scope.md). | Four finite-height contour counts, high-precision endpoint signs, the bounded relation searches, finite integrals and tail estimates. The analytic transfer to the primes assumes GRH for the four functions. |
| Can I rebuild the strong $-23$ upper bound? | Run the [14-job strong-witness workflow](.github/workflows/strong23.yml) or follow the [87-cell replay](replay/strong23.md). | Polynomial inequalities, high-precision zero boxes from the smaller replay, nine stronger relation scans, contour counts to 80,000 and the bandwidth-20 tail detector. |

The integer check uses $4p=(2u+v)^2+|D|v^2$. It enumerates nonnegative $v$ and $|2u+v|$ of the same parity up to the search limit. This covers every integral representation, including zero coordinates. A crossing can occur only at a prime. The earliest counts are 24,356 of 146,133 for $D=-23$ and 62 of 371 for $D=-83$.

### What links the calculation to primes?

For the 4.0865% comparison, one proposition follows the original strict prime-counting events through the explicit formula, the actual residual in the polynomial inequality, and the two outward-rounded endpoints. [Proposition, proof and certificate inputs](replay/selected-transfer.md)

1. **Match the counted primes to a class function.** Both imaginary quadratic fields have class number three. Their Hilbert class fields have Galois group $S_3$ over the rationals. Away from the ramified prime, representation by the principal form means the Frobenius element is the identity. For the sign and two-dimensional standard characters, $6\mathbf{1}_{g=1}-1=\chi(g)+2\tau(g)$. The two functions for each discriminant are the associated quadratic Dirichlet and weight-one dihedral $L$-functions. GRH is assumed for all four.
2. **Use the explicit formula in logarithmic time.** Put $y=\log x$ and $E_D(y)=y e^{-y/2}(A_D(e^y)-\pi(e^y)/6)$. Its sign is the sign of the original race. Removing the prime-square contribution gives a constant $-1/2$ because the class average of $\chi(g^2)+2\tau(g^2)$ is 3. The recorded central values exclude zeros at the center. Under the stated hypotheses the finite sums of zero waves approximate $E_D+1/2$ in logarithmic mean square. Each distinct positive ordinate $\gamma$ has wave $-\mu_\gamma\operatorname{Re}(e^{i\gamma y}/(1/2+i\gamma))/3$, with $\mu_\gamma=m_\chi(\gamma)+2m_\tau(\gamma)$. [Devin, §§4.2–4.4](https://arxiv.org/html/1706.06394#S4.SS2)
3. **Keep the strict threshold.** Use $E=E_D$ for $D=-83$ and $E=-E_D$ for $D=-23$. On each nonnegatively weighted cell a pointwise inequality has the form $P(X)+Q(X)r-Cr^2\leq\mathbf{1}_{X+r>0}$. At a tie $r=-X$ the right side is zero. Substitute the actual prime-counting residual before passing to a mean-square limit in the linear and quadratic terms. For the upper bound use $\mathbf{1}_{E_D>0}\le 1-\mathbf{1}_{-E_D>0}$, which allows positive mass at zero.
4. **Control which frequencies can interact.** A nonzero exponential frequency has time average zero. The finite certificates exclude only the integer relations needed for the monomials in the selected polynomials. The contribution of the remaining frequencies is bounded in mean square. In the tail variance a common ordinate contributes $\mu_\gamma^2/[18(1/4+\gamma^2)]$. Multiplicities from both families must be added before squaring.

### A short numerical witness on either side of 4%

Write the sign-adjusted deviation as $X+B+R$, with $X$ the input to the finite polynomial, $B$ the intermediate band and $R$ the tail above a cut. Let $M$ denote the mean of the finite or mean-square expressions used below. Take a lower bound $g$ for $M(P+QB-CB^2)$, an upper bound $n$ on the norm of the high-frequency projection of $Q-2CB$, and variance bounds $M(R^2)\le v\le s^2$. The quadratic charge is at most $kv$, and the coefficient-rounding charge is at most $e$. One application of Cauchy–Schwarz gives a lower bound $g-ns-kv-e$ for the strict event in the chosen orientation.

| $D$ | $g$ | $n$ | $v$ | $s$ | $k$ | $e$ |
|---|---:|---:|---:|---:|---:|---:|
| $-23$ | .96263 | .050 | .000103 | .01015 | 20.57 | .000001 |
| $-83$ | .04447 | .130 | .000188 | .01372 | 14.01 | .000001 |

For $-23$ subtract the result from one. For $-83$ use it directly. This gives **3.999721% < 4% < 4.005152%** for the two one-sided bounds. The cuts for the linear tail term are at 10,000 and 5,000, respectively. The tail estimates include all higher zeros. The $-83$ calculation sums the intermediate variance contributions of 9,140 quadratic and 14,762 dihedral ordinates between 5,000 and 10,000. [Rational inputs](records/one-cut.json)

### Reconstruct the selected 4.09% certificate

The **selected 4.09% certificate** has a separate replay from its zero intervals and fixed polynomials. It recomputes the finite polynomial integral and middle-band diagonal for each discriminant, and checks the far-tail variance caps against the same rational inputs used at the endpoints. The scope note lists the steps that can be regenerated and the upstream data still supplied as certificates. [Selected certificate, commands and dependencies](replay/selected-scope.md)

A second replay calculates the projection and curvature costs from the same enclosed zeros and polynomial witnesses. Its two bounds straddle **4.0865%** and prove the same ordering. [Computation and one-sided bounds](replay/selected-scope.md#a-second-route-recomputes-the-projection-costs)

<a id="the-strongest-reported-bounds"></a>

### Release 26 and the recomputed upper bound

For the $-23$ upper bound, the [87-cell replay](replay/strong23.md) reconstructs the pointwise polynomial bounds, finite means and projection costs from the polynomial coefficients and zero intervals. The guide identifies the frequency exclusions and tail variance needed to interpret its output as a lead frequency.

In release 26 the two computations of the $-23$ upper bound give approximately 3.80273837% and 3.80474830%. The two $-83$ lower bounds are approximately 4.25907824% and 4.26005317%. A common upper bound takes the maximum, and a common lower bound takes the minimum. The root verifier checks the recorded SHA-256 of all four original endpoint witnesses and does these comparisons with exact fractions. [Release 26 and four linked witness files](records/release26.json) · [Separate, reduced comparison at 4.09%](records/selected.json)

The underlying research archive records a clean replay of release 26, including 26 versions, 27 accepted bounds and 54 witnesses. This repository distributes the four endpoint files and a smaller, separately reproducible numerical comparison. The two numerical implementations share the explicit formula, certified zero data, FLINT/Arb and some numerical routines. Reproducing the endpoints tests implementation and transcription. Assessing the common inputs and analytic inequalities is a distinct part of reviewing this computer-assisted argument. The original full ledger is identified by its SHA-256 in the release record.

### Questions for an independent review

- Does the normalization above give the stated drift and the correct sign in both races?
- Does each finite nonresonance certificate cover the degree and external frequencies used in its integral?
- Does the tail variance cover repeated or shared ordinates, and is the pointwise minorant valid at a tie?

Issues in English or Japanese are welcome. Identify the formula, witness field or command involved and, for a numerical discrepancy, the expected and observed values. This computational research release and its documentation were prepared with assistance from Codex.
