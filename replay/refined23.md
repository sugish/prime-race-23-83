# Refined zero intervals for conductor 23 above height 5,000

Each row is an integer $m$ representing the interval
$[(m-1)/10^{450},(m+1)/10^{450}]$. The high band contains **8,117**
quadratic Dirichlet zeros and **13,741** zeros of the degree-two theta
$L$-function. The checker reads the two original integer tables from
[the high-band archive](relations_high23_data.zip) and verifies each
table's SHA-256 before using its endpoints.

For a check that takes a few seconds, run this command from the repository root.

```sh
uv run replay/refined23.py
```

The first quadratic interval is centered near $t=5000.717793841631$.
At its left and right endpoints, the checker encloses the real Hardy
function near $-2.82814629721264\times 10^{-450}$ and
$+4.90230118502550\times 10^{-450}$. The opposite signs prove a
critical-line zero in the open interval. To check four points across
the band with the same direct evaluation, add `--row 1 2706 5412 8117`.

For this calculation, write $s=1/2+it$, $z=(s+1)/2$ and
$A=(23/\pi)^z\Gamma(z)$. For the odd quadratic character modulo 23,
the functional equation makes $A L(s,\chi)$ real on the critical
line. The code evaluates $e^{i\arg A}L(s,\chi)$ by rigorous complex
ball arithmetic at each rational endpoint. Dividing the completed
function by $|A|$ preserves its sign. The default precision is
1,900 bits and the only package dependency is python-flint 0.9.0.

For **every** endpoint, use the commands below. They evaluate the
shifted theta integral on a shared grid and use 800 interpolation nodes
at 2,480-bit precision. The two runs verify 43,716 endpoint signs in
total, including the recorded alternating orientation from one row to
the next. Each command constructs its own grid.

```sh
uv run replay/refined23.py --family chi --all
uv run replay/refined23.py --family f --all
```

The [shared FFT implementation](refined83_engine.py) encloses truncation,
sampling and interpolation errors. For this band the contour angle is
$\pi/2-1/30$, the step is $1/11200$, and the transform length is
$2^{22}$. The zero count supplies the total multiplicity in the
coarse intervals. Together with disjointness and inclusion of the fine
intervals, it upgrades the sign changes to exactly one simple zero
per listed interval. [Zero counts](zero_provenance.md) ·
[Fine-to-coarse inclusion and the high-band relation check](relations_high23.py)
