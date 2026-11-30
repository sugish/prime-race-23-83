# The conductor-23 zeros through height 80,000

The strong upper bound uses two lists of positive ordinates for the quadratic Dirichlet $L$-function of $\chi_{-23}$ and the weight-one dihedral form $f_{23}$. Each listed center specifies a candidate interval of radius $4.1\times10^{-9}$. The replay recomputes endpoint signs from the functions and a zero count with multiplicities for each function. The line and contour calculations share the theta quadrature for each series. [Candidate intervals](strong23_zeros.zip) · [Verifier](strong23_zeros.py) · [Theta integrals and contour](zero_provenance_height.py)

From the repository root, run the short check and then the full verification. The full command runs the two series in succession. To run them separately, append `--family chi` or `--family f`.

~~~sh
uv run replay/strong23_zeros.py --height 14
uv run replay/strong23_zeros.py
~~~

| Height | $\chi_{-23}$, disjoint sign changes / contour count | $f_{23}$, disjoint sign changes / contour count |
|---|---:|---:|
| 14 | 7 / 7 | 6 / 6 |
| 80,000 | 147,536 / 147,536 | 255,148 / 255,148 |

Below height 40,000, the 69,355 character centers and 118,748 form centers agree exactly as decimals with the corresponding members of the earlier archive. No box in either list intersects heights 10,000, 20,000 or 40,000. [Earlier coarse tables](bulk-data.zip)

**Endpoint signs.** The archive stores the original decimal centers and their radii. After checking the two member digests, the verifier checks that the closed boxes lie strictly between 0 and 80,000 and are pairwise disjoint throughout both lists. It recomputes the rotated theta integrals at 300-bit precision, with integration step $1/52{,}000$, width 15, strip parameter 1,280 and rotation angle $\pi/2-1/640$. The replay checks the character values against the Kronecker symbol through index 1,038. For the weight-one series it checks all 112,358 coefficients of the difference of binary theta series (divided by two) against the pentagonal expansion of the eta product. For every center $c$, ball evaluations of the real completed function must have opposite signs at $c-4.0\times10^{-9}$ and $c+4.0\times10^{-9}$, strictly inside its published box.

The transform has length $N=2^{23}$. A sample at $r+16q$ uses the identity $e^{2\pi i j(r+16q)/N}=e^{2\pi i jr/N} e^{2\pi i jq/(N/16)}$, so the verifier can compute one residue class at a time. It interpolates the resulting finite trigonometric polynomial at 176 consecutive samples. If $\Delta$ is the sample spacing and $k$ is the ordinate scale ($1/2$ for $\chi$, $1$ for $f$), the 176th derivative is bounded by $10^6(15k)^{176}$ because the verifier bounds the sum of the absolute Fourier coefficients by $10^6$. Both evaluation points are checked to lie within the three central cells. There the product of distances to the nodes is at most $\Delta^{176}(89!)^2$. The error added to the interpolant covers this Lagrange remainder divided by $176!$ and the theta quadrature error, the latter multiplied conservatively by $89^2$. The sample cell is located with a float, then checked with ball arithmetic.

**Completeness.** The contour routine takes the height and the theta quadrature, with its horizontal error bound. It subdivides the top edge until an interval evaluation excludes the origin on each piece, using a degree-140 Taylor polynomial and remainder. The gamma factor, Euler product on $\operatorname{Re}s=2$, functional equation and conjugation fix the argument change. The result encloses one integer, half the total number of zeros with multiplicity in the symmetric rectangle. Its equality with the positive-height sign-change count, together with conjugation, gives one simple zero per box and exhausts the rectangle. This uses no GRH at finite height. The infinite tail bound and its use for prime counts have additional hypotheses. [Contour argument and its branch choice](zero_provenance.md)
