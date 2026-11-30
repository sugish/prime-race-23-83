# The signed prime-power term for the −23 bandwidth-20 detector

The [tail detector](strong23_tail.md) uses a rational upper bound `PRIME_CAP` for one signed quantity $C$. The [direct replay](strong23_raw.py) starts from the public zero tables, the archived explicit formula, and the ten rational amplitudes in [the detector](strong23_tail.py). Run it at the repository root.

```sh
uv run replay/strong23_raw.py --check --jobs 2
uv run replay/strong23_raw.py --jobs 2
```

The first command compares all 1,280 prime powers through 10,000 with the original sequential Green function and individual bandwidths. The second covers all 25,617,272 prime powers through $\lfloor e^{20}\rfloor=485{,}165{,}195$. Its JSON output has `full: true` and a rational `signed_upper` in the units of $C$. The program checks this fraction against `PRIME_CAP`. Use `--jobs` to set the number of simultaneous processes. An optional `--workdir PATH` retains the binary streams and the partial sums in a new directory for inspection.

A full six-process run took 192.1 seconds and returned

$$
C\le \frac{18842446315661619}{40000000000000000000}
   =0.000471061157891540475 < \texttt{PRIME\_CAP}.
$$

With a different number of shards the order of interval operations can alter the last digits. Each full run checks its own rational endpoint against the same detector bound.

### Prime powers and the Fourier weight

For $n=p^k$ put $b_n=\operatorname{tr}(p,k)\log(p)$ and $a_n=b_n/\sqrt n$. At the ramified prime 23 the trace is 2. For $p\ne23$ the Frobenius order $h$ is 1 for a principal prime, 3 for a nonprincipal split prime, and 2 for an inert prime. The trace is 5 if $h\mid k$ and $-1$ otherwise. The sieve tests principality by enumerating $(u^2+23v^2)/4$ with $u\equiv v\pmod2$. Nonnegative $u,v$ suffice. Sorting the prime powers and hashing the signed triples $(n,p,\operatorname{tr})$ reproduces the original SHA-256 `283eb9119899df5a5de4f392be719c685be62f0c9dad97a7d2d0c2bbd69ddbc0`. This is an additional check on the segment boundaries and the 2,710 higher powers.

Let $c_b$ be the signed coefficients of the squared detector, $1\le b\le20$. For $\ell\ge0$ set

$$
W(\ell)=\sum_{b>\ell} -\frac{2c_b}{b}\left(1-\frac{\ell}{b}\right),\qquad
H(\ell)=\sum_{0<\gamma\le10000}\frac{m_\gamma\cos(\gamma\ell)}{4+\gamma^2}.
$$

The root multiplicities are weighted by 1 for the quadratic character and 2 for the form. Write $G_{\rm all}$ for the same cosine sum over all positive zeros. The tail function in the detector is $G=G_{\rm all}-H$, and the correction is $C=\sum_n a_n W(\log n)G(\log n)$. Evaluating the affine function $W$ once per term retains the signs of all twenty coefficients. The [explicit formula and its original implementation](selected-raw-inputs.zip) are the analytic input, under the two relevant GRHs. Endpoint signs and contour counts for the five 450-digit zero tables belong to the [low](refined_low23.md) and [upper](refined23.md) zero replays.

### Finite cosine sum

The archived degree-47 cardinal interpolant moves each low-zero ordinate to the grid of spacing $1/32$. The frequency array is real. Splitting its nonzero positive-frequency coefficients equally between $j$ and $-j$ gives the cosine samples at distance $h=64\pi/2^{21}$. The second centered 48-node interpolant evaluates those samples at $\log n$. For either interpolation the absolute product of the 48 nodal distances in grid units is at most $(24!)^2$. The script bounds the first remainder by the total mass times $(20/32)^{48}(24!)^2/48!$ and the second by the grid coefficients' absolute sum times $(h\omega_{\max})^{48}(24!)^2/48!$. The movement of each root within its original interval adds at most its upper weight times $20$ times its radius.

Each Fourier sample is enclosed within $2\cdot2^{-92}$ of its stored tick. For the second interpolation the sum of the absolute cardinal weights is at most $(24!)^2 2^{47}/47!$. Indeed, for each cardinal numerator take the product of the 47 maximum nodal distances over the central cell. Each maximum is at least one, so this product is at most $(24!)^2$. The denominators are $j!(47-j)!$. These bounds give uniform absolute error below $10^{-13}$, which the computation rounds up to $10^{-13}$ at every evaluation. It also checks the total mass at zero and evaluates $H$ directly at the logarithms of both endpoint integers.

### Combining independent Green-function sums

Let $P$ and $g_0$ be the completed values from `transform.completed_data(23)`, and let $F(n)$ be the archimedean term `arch_cosine(n)`. Write $L=\sum_{m\le n} a_m m^2$ and $R=\sum_{m\le n} a_m/m^2$. The archived Green formula is

$$
G_{\rm all}(\log n)=\tfrac12\left[(g_0+P/4)/n^2 + F(n) -
  \tfrac14\bigl(L/n^2+n^2(P-R)\bigr)\right].
$$

For $n\ge128$, evaluate $F$ as a polynomial in $1/n$ times $1/\sqrt n$ through degree 7, plus the exact $n^{-2}$ term. The two omitted geometric tails together are bounded by $3n^{-1/2}n^{-8}/(1-1/n)$ since their denominators have absolute value greater than 1. The smaller integers use the archived series directly.

For a consecutive shard put $w_n=a_nW(\log n)$, compute $L,R$ from its own start, and temporarily put $P=0$ **only in** $n^2(P-R)$. If $L_0,R_0$ are the cumulative sums from preceding shards, the needed correction to its signed sum is exactly

$$
-\frac18\left(L_0\sum_{n\text{ in shard}}w_n/n^2+
          (P-R_0)\sum_{n\text{ in shard}}w_n n^2\right).
$$

All operations use real balls at 192-bit precision. The five numbers exchanged per shard are sent as outward-rounded integer endpoint pairs on the grid $2^{-180}$. The final upper endpoint is rounded upwards to a multiple of $10^{-21}$.
