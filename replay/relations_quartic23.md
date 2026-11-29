# Four external ordinates in the selected −23 witness

For the 80 head ordinates of the selected witness, take integer coefficients of total absolute value at most 844. Add up to four signed terms from the 18,469 other ordinates below height 5,000. Given the published zero intervals, the resulting frequency vanishes only when every coefficient is zero after cancellation. Repetitions are allowed.

## Run

From the repository root on a little-endian host with Python 3.11+ and a C11 compiler, run

```sh
python -I -B replay/relations_quartic23.py
```

The script compiles the C checker in a temporary directory, runs small controls, rebuilds the coordinates from the three public zero tables and checks all eight grids. Use `--jobs 4` to run four grids concurrently or `--self-test` to run just the small controls. On x86-64 Windows, `--lean-toolchain PATH` selects the Clang and runtime shipped in a Lean distribution. [Python driver](relations_quartic23.py) · [C checker](relations_quartic23.c) · [Shared zero loading and homogeneous rank test](selected_relations.py)

## From zero intervals to modular coordinates

The common denominator of the interval midpoints is $Q=10^{450}$. Each ordinate represented by a tick $t$ belongs to $[(t-1)/Q,(t+1)/Q]$. For an exact zero relation, the same signed combination of ticks is an integer of magnitude at most $844+4$. For each checked multiplier $q$, write $r_i$ for the centered residue of $qt_i$ modulo $Q$ at each head tick. It follows that the signed sum of $qt$ over the external terms has distance to $Q\mathbb Z$ at most

$$
B_q=844\max_i |r_i|+848|q|.
$$

For each external tick store $v_q(t)=\lfloor 65536\,(qt\bmod Q)/Q\rfloor$, working modulo 65536. Store its negative as $-v_q(t)$ modulo 65536. Each signed term introduces a rounding error of magnitude less than one on this scale, so a zero relation must pass **each** integer circular-distance test with radius $\lfloor65536 B_q/Q\rfloor+5$. The first seven radii are 191, 195, 196, 199, 202, 209 and 213. The driver independently regenerates all 81 rows. Its coordinate-file SHA-256 is `9847c9386f27bb9706a3909c550695f9788e3bc8fe414fba5f7a5125e8664522`.

## Which comparisons cover the relation?

A state is a formal sum of at most two signed external terms. Use two sorted labels with a dummy zero label to represent shorter sums. Exclude pairs $+e_i,-e_i$, since their sum already has the label $(0,0)$. Two equal nonzero labels give $\pm2e_i$ and are included. This gives exactly one state per integer coefficient vector of $\ell^1$ norm at most two. There are $1+2n+2n^2=682{,}244{,}861$ states for $n=18{,}469$.

Every nonempty reduced sum of at most four signed external terms is a difference of two distinct states: split its terms into two groups of at most two and negate the second. Equal states leave only the head, where the shared check proves rank 81 for the 80 coefficients plus the integer tick error. Within each grid, the C checker compares distinct states in the same seven-coordinate bucket and tests the circular distance in all 81 coordinates.

For shift $s$, a coordinate $x$ has bucket $\lfloor((x+s)\bmod65536)/2048\rfloor$. The eight shifts are $0,256,\ldots,1792$. In any one of the first seven coordinates, two residues within the allowed distance have a connecting circular arc shorter than 256. That arc can cross bucket boundaries for at most one shift, since the boundary positions for all eight shifts are spaced by 256. Across seven coordinates at most seven shifts can separate the two states. At least one shift therefore tests them together, including pairs straddling residue zero.

The historical run tested shifts $0$ through $1024$ and used sign reversal for three more. For half-open integer buckets the reflected shift is $2047-s$, since the buckets of $-x$ at shift $s$ and of $x$ at shift $2047-s$ have opposite indices modulo 32. The resulting eight grids have boundary separation at least 255, which exceeds the first seven radii. This replay directly computes all eight evenly spaced shifts.

## Direct results

| Shift | States | Candidate comparisons | Unresolved |
|---:|---:|---:|---:|
| 0 | 682,244,861 | 6,768,895 | 0 |
| 256 | 682,244,861 | 6,774,201 | 0 |
| 512 | 682,244,861 | 6,773,110 | 0 |
| 768 | 682,244,861 | 6,771,974 | 0 |
| 1024 | 682,244,861 | 6,775,997 | 0 |
| 1280 | 682,244,861 | 6,772,000 | 0 |
| 1536 | 682,244,861 | 6,772,556 | 0 |
| 1792 | 682,244,861 | 6,774,237 | 0 |

The 54,182,970 comparisons include repeated examinations of a pair in different grids. The first five counts agree with the archived run on the same input. The replay uses the original C source, SHA-256 `78d523ef590d634f0c9b6027cb85ef6f53ab2b94bcd538a43cf807afc8658edb`. As controls, Python counts every candidate pair on a small input and compares all eight counts with the C program. A second input plants a four-term collision across seven grid boundaries and verifies that the eighth grid detects it. Certification of the zero intervals and the frequencies involving ordinates above 5,000 are separate parts of the selected witness. [Selected replay](selected-scope.md)
