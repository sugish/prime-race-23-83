# Finite frequency averages for the strong −23 upper bound

Take the 40,407 positive zero ordinates through height 10,000. Order the ordinates $\gamma$ by decreasing amplitude $m/(3\sqrt{1/4+\gamma^2})$, with $m=1$ for the Dirichlet factor and $m=2$ for the weight-one factor. Write $H$ for the first 80 ordinates, $U$ for the next 1,300, and $V$ for the final 39,027. Starting from the published radius-one boxes at scale $Q=10^{450}$, the checker verifies that this ordering holds throughout every box. [Zero-box verification](zero_provenance.md) · [Source of the high-band boxes](relations_high23.py)

**Bounded relation lemma.** Let $h,u,v$ be integer coefficient vectors on these three sets. If $h\cdot H+u\cdot U+v\cdot V=0$ and the coefficients satisfy any row below, then $h=u=v=0$. Coefficients are reduced by collecting occurrences of the same ordinate, including both signs.

| Head $\ell^1$ bound | Auxiliary and remaining terms |
|---:|---|
| 1,014 | $\lVert u\rVert_1+\lVert v\rVert_1\le4$ |
| 1,016 | $v=0$, $\lVert u\rVert_1\le6$ |
| 1,016 | $\lVert v\rVert_1=1$, $\lVert u\rVert_1\le4$ |
| 1,016 | $\lVert v\rVert_1=2$, $\lVert u\rVert_1\le2$ |

For a finite Laurent polynomial with exponents in this table, its logarithmic-time average is its constant coefficient. Indeed $Y^{-1}\int_0^Y e^{i\lambda y}\,dy\to0$ for each nonzero frequency, and the lemma identifies all zero frequencies. This gives the independent-phase integral for these polynomials without an independence assumption on the full zero set. The degree-1,010 head weights times quartic polynomials use the first row. The added terms $z^5,z^6,xz^4$ use the next two rows, since the centered variable $z$ uses only $H,U$, while $x-z$ uses only $V$. The passage to the prime counts also uses an analytic bound for the remaining infinite sum. [Endpoint polynomials](strong23.py) · [Analytic transfer](strong23-transfer.md)

## Proof from the integer checks

For a head coefficient budget $D$ and $k$ external terms, the corresponding signed sum of integer ticks has absolute value at most $D+k$ at a zero relation. Given a multiplier $q$, set $r_i$ equal to the centered residue of $qt_i$ modulo $Q$ at each head tick, and set $P=\max_i|r_i|$. The signed sum of the external $qt$ consequently has distance at most $DP+(D+k)|q|$ from $Q\mathbb Z$. The checker derives all 81 rows from the public multipliers and verifies $D(P+|q|)<Q$. With an empty exterior, if $e=\sum h_i t_i$, the integer $\sum h_i r_i-qe$ is a multiple of $Q$ of absolute value less than $Q$. The matrix of rows $(r_1,\ldots,r_{80},-q)$ has rank 81 modulo 1,000,000,007. Thus its integer kernel is trivial.

For nonempty exterior support, use modulus $2^{16}$. The quartic coordinates are the floors of the rescaled residues. For the sextic test, floor first at scale $2^{50}$ and round those values to the nearest 16-bit tick, always storing the negative label as the exact additive inverse. With $B=DP+(D+k)|q|$, valid circular radii are

$$
R_4=\lfloor 2^{16}B/Q\rfloor+5,\qquad
R_6=\left\lfloor\frac{\lfloor2^{50}B/Q\rfloor+8}{2^{34}}\right\rfloor+3.
$$

Each quartic signed term contributes less than one unit of grid error. Each sextic signed term contributes at most one half-tick from rounding and less than one unit on the intermediate 50-bit grid. These errors give the displayed radii for four and six signed terms.

For the quartic comparison, represent every nonzero reduced combination as a difference of two distinct states of degree at most two on $U,V$. For the sextic comparison, a state is either a reduced word of degree at most three on $U$, or one signed $V$ label with at most one $U$ label. The difference of two states of the first kind covers up to six auxiliary terms. A state of each kind covers up to four auxiliary terms with one remaining term. Two states of the second kind cover up to two auxiliary terms with two remaining terms, including a repeated $V$ ordinate. To see coverage, distribute the signed terms between slots of the indicated capacities and negate the second state. Empty slots model shorter words. The number of reduced words of degree at most $d$ on $n$ labels is $\sum_j 2^j\binom{n}{j}\binom{d}{j}$, by choosing the support, the signs and the positive multiplicities.

The checkers group states by seven 16-bit coordinates in boxes of width 2,048 on each axis. In the quartic grids the shifts are $0,256,512,768,1024,1279,1535,1791$. In the sextic grids they are $128,384,640,896,1151,1407,1663,1919$. On each axis, a pair within radius can straddle a boundary for at most one shift because consecutive boundaries for these eight grids are at least 255 ticks apart. The first seven quartic radii are $228,233,235,238,242,250,254$, and the sextic radii are $226,231,233,237,240,249,253$. A surviving pair must therefore share a box for at least one shift across all seven axes. Negating every label interchanges shift $s$ with $2047-s$ on these half-open integer boxes, so five direct shifts suffice for the quartic test and four for the sextic test. For every pair in a common box the checker tests all 81 radii. [Quartic kernel](relations_quartic23.c) · [Sextic kernel](strong23_relations.c) · [Coordinates, controls and scans](strong23_relations.py)

## Reproduction

From the repository root, on a little-endian host with a GCC- or Clang-compatible C compiler:

```sh
uv run replay/strong23_relations.py controls
uv run replay/strong23_relations.py inputs
uv run replay/strong23_relations.py quartic
uv run replay/strong23_relations.py sextic
```

The first command checks small planted relations against direct enumeration. Its sextic controls use 429 states. They exercise all three external supports, equality at the radius and a near collision that fails only on the 81st axis, by one tick. The second command checks ranks, coordinate bounds and the quartic input digest. The last two enumerate all candidate pairs. To distribute work, add `--cover K` separately for each listed cover (quartic 0–4, sextic 0–3). On x86-64 Windows, `--lean-toolchain PATH` selects the compiler distributed with Lean. An existing dedicated directory may be specified with `--work-directory PATH`; use a separate directory per concurrent process.

| Cover index | Quartic candidate pairs | Sextic candidate pairs |
|---:|---:|---:|
| 0 | 153,975,699 | 143,054,953 |
| 1 | 153,965,542 | 143,051,739 |
| 2 | 153,950,557 | 143,044,517 |
| 3 | 153,942,814 | 143,069,749 |
| 4 | 153,924,432 | — |
| **Total** | **769,759,044** | **572,220,958** |

Each quartic cover visits 3,252,614,513 states, each sextic cover 3,135,735,255. The required outcome is zero unresolved pairs in each cover. The driver checks the visited population and archival comparison counts **after** running the native elimination. Counts may include the same pair in different covers. The quartic coordinate-file SHA-256 is `2437526239f2157f49e627ba0086d0e9cd2a6beb47b5442198c2eb894617c40a`. For the sextic scan, rounding the original rational residues directly to 16 bits reproduces all 3,266,487 positive-label coordinates. The little-endian signed coordinate rows, including the zero label, have SHA-256 `6aa3912eaca1cbad5ff9de65dec1b0a4bfda5a7b5305c635f54db93316dc6bc0`.
