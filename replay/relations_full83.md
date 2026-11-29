# Finite relation checks for the selected −83 witness

From the repository root, run

```sh
uv run replay/relations_full83.py
```

The input comprises the two height-5,000 zero tables in `bulk-data.zip` (each interval has radius one tick at scale $Q=10^{650}$) and 121 integer multipliers in `selected_relations.json.gz`. The script verifies both table digests, the choice of the 120 head ordinates, and the height-1,500 cut. It calls the elementary head-rank and signed-pair verifier on all 20,470 residual ordinates. All remaining computations use integer arithmetic in Python and NumPy. [Input handling and rank proof](selected_relations.py) · [Full search](relations_full83.py)

Write $A$ for the 5,196 residual ordinates below 1,500 and $B$ for the 15,274 between 1,500 and 5,000. The following table gives the families of zero relations excluded. Repetitions and sign changes are allowed. Terms at the same ordinate are combined first.

| Head coefficient $\ell^1$ bound | Allowed residual terms |
|---:|---|
| 844 | Up to two terms from $A\cup B$ |
| 844 | Up to four terms from $A$ |
| 842 | One term from $B$ and up to two from $A$ |

The populations and degrees are specific to the bandwidth-17 small comparison. They suffice for its selected −83 finite relation receipts. The analytic certification of the zero boxes is an input. [Scope of the density comparison](selected-scope.md)

## Integer filter

For a multiplier $q$, let $M_q$ be the largest absolute value among the 120 centered head residues $qt_i\pmod Q$. For head degree $H$ and at most $k$ signed residual ordinates, a zero relation forces the residual sum of ticks $u$ to satisfy

$$
\operatorname{dist}(qu,Q\mathbb Z)\le H M_q +(H+k)|q|.
$$

Indeed each tick differs by at most one from $Q$ times its true ordinate. Multiplying the total tick error by $q$ and bounding the head sum modulo $Q$ yields the displayed inequality. With $S=2^{50}$, store a positive residual tick as $\lfloor S(qt\bmod Q)/Q\rfloor$ and a negative one as its exact additive inverse modulo $S$. Each signed term then has circular rounding error less than one. A relation must pass every grid test of radius $\lfloor S(HM_q+(H+k)|q|)/Q\rfloor+5$ in the searches below, since at most four signed terms occur.

## Four low terms

The vectors on $A$ of $\ell^1$ norm at most two are $0$, the signed singletons, $\pm2e_i$, and $\pm e_i\pm e_j$ for $i<j$. This gives $1+2|A|+2|A|^2=54{,}007{,}225$ states. Every nonzero residual vector of norm at most four is the difference of two distinct states. Distinct states with equal or sufficiently close residues must therefore be tested.

Use the first eleven filters, in increasing order of the bound, and split each of their circular grids into eight bins of width $U=S/8$. In partition $s$, all eleven coordinates receive the same shift $s$ before binning. Six shifts are $\lfloor(2j+1)U/24\rfloor$ for $0\le j<6$. The other six are their reflections $U-1-s$. The script checks that the cyclic gap between consecutive shifts modulo $U$ exceeds every radius used for these eleven coordinates.

For a putative near pair, one coordinate can land in different bins at at most one of the twelve shifts. Thus some shift works in all eleven coordinates. For integer residues, negating a coordinate and replacing $s$ by $U-1-s$ reverses its bin order, preserving bin equality. Every state has its negative in the enumeration, so searching the first six shifts covers both halves. In each shift, identical eleven-coordinate keys are grouped and every distinct pair in a group is tested against every available filter until one rejects it.

## One high and up to two low terms

Fix the sign of the $B$ term by negating the entire proposed relation if necessary. Each of the 15,274 positive $B$ ordinates provides a target. In each of the first three coordinates, index the target in every bin intersecting its closed radius interval, including endpoints and circular wrap. Look up each low pair state's bin, test all the associated targets and apply the full list of filters to each survivor. This includes states with zero or one low term.

## Reproduction and cost

Use `--part four` or `--part mixed` to run one search. Each part includes the head and degree-two checks. Use `--sample` for a quick test with 32 low and 64 high ordinates. That sample retains the full head and degree-two checks.

The two state-index arrays alone occupy 216,028,900 bytes. The quartic search groups states by the first coordinate in eight batches before sorting. On the verification host, the complete invocation above took 259.8 seconds, with an observed peak working set of about 0.85 GB. Both searches returned zero unresolved candidates. The candidate counts matched each original receipt, including each quartic partition.

| Search | Candidates examined |
|---|---:|
| Six low-quartic partitions | 170,206 + 170,429 + 170,092 + 169,694 + 169,638 + 169,992 = 1,020,051 |
| One high, up to two low | 89,054,960 |

The original receipts inside `selected-finite-data.zip` are `four83-n120-h844-t1500-p650.json` and `mixed83-n120-d420-t1500-l5000-p650.json`. They identify the historical programs `four83.py` and `mixed650.py` by SHA-256. Their reported unresolved counts are both zero.
