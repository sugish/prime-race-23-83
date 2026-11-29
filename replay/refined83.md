# Rechecking the 650-decimal zero boxes for conductor 83

These commands re-evaluate the signs for the two tables used by the finite relation search through height 5,000. From the repository root, run

```sh
uv run replay/refined83.py --family chi --all
uv run replay/refined83.py --family f --all
```

There are 8,035 intervals for the quadratic Dirichlet series and 12,555 for the weight-one series. Each endpoint is the exact rational $(t\pm1)/10^{650}$ from the published tick $t$. Before any function evaluation, the launcher verifies both file hashes and matches every refined interval by containment to its coarse interval below height 5,000. The two tables of coarse intervals are the ones used by the height-10,000 zero count. A strict sign change proves existence. Together with the independently computed count with multiplicities, containment proves uniqueness and exhausts the finite range. These finite checks are unconditional. [Endpoint driver](refined83.py) · [Interval evaluator](refined83_engine.py) · [Argument-principle calculation](zero_provenance.md)

## Direct check of a single interval

Omit `--all` to check the first interval, or use `--index N` to choose a one-based index. This direct method is intended for low heights. With python-flint 0.9.0, the first intervals gave the following values rounded to six significant digits.

| Series | Left endpoint | Right endpoint | Elapsed time on verification host |
|---|---:|---:|---:|
| Quadratic character | $+2.33379\,10^{-649}$ | $-1.93878\,10^{-649}$ | 4.9 s |
| Weight one | $+8.77934\,10^{-652}$ | $-1.05740\,10^{-651}$ | 7.2 s |

For the quadratic character, the verifier checks all 83 character values against Euler's criterion. At $s=1/2+it$ and $u=(s+1)/2$ it evaluates $(83/\pi)^u\Gamma(u)L(s,\chi)$ by complex ball arithmetic. [FLINT Dirichlet $L$-functions](https://flintlib.org/doc/acb_dirichlet/index.html)

For the weight-one series it enumerates $a_n$ as half the difference of the representation numbers of $x^2+xy+21y^2$ and $3x^2+xy+7y^2$. Put $b=2\pi/\sqrt{83}$. Splitting the theta integral at one and applying its functional equation gives

$$
2\operatorname{Re}\sum_{n\ge1}a_n(bn)^{-s}\Gamma(s,bn).
$$

The class character has modulus one, so $|a_n|$ is bounded by the number of ideals of norm $n$, at most $d(n)\le n$. On the critical line the absolute Mellin integral of each upper half is at most $e^{-bn}/(bn)$. After $N$ terms, the two halves have total omitted magnitude at most $2e^{-b(N+1)}/[b(1-e^{-b})]$. The code adds this bound to the final interval. [Upper incomplete gamma integral](https://dlmf.nist.gov/8.2.E2)

## FFT check of a full table

The full computation uses the theta functional equation and the contour-shift method of the original refinement. In logarithmic coordinates the kernel is $g(u)=e^{au}\sum c_n\exp(-bn e^u)$. For the quadratic character, $a=3/4$, $b=\pi/83$, $c_{m^2}=m\chi(m)$ and the Fourier frequency is $kt=t/2$. For weight one, $a=1/2$, $c_n=a_n$, and $kt=t$. In both cases $g(-u)=g(u)$, and shifting the contour to $u+i\phi$ multiplies the transform by a positive factor. Thus one can test the sign of the shifted transform. The single-interval and full-table routes share the underlying completed functions and Arb arithmetic. They evaluate the signs by different formulas.

The grid spacing in $u$ is $1/H$ with $H=8{,}500$, and $|u|\le14$. The contour angle is $\phi=\pi/2-1/20$. On the two boundary lines of its strip of half-width $1/23$, set $\beta=b\cos(\phi+1/23)$. Using $|c_n|\le n$ and $a\le1$, integrate the exponential series over $u\ge0$ and reflect the other half. The $L^1$ norm there is at most $2/[\beta(e^\beta-1)]<10^8$. Shifting the Fourier integral to a strip boundary gives exponential decay of the aliased frequencies. Poisson summation and a geometric series give the uniform alias bound

$$
2\cdot10^8\,\frac{\exp(-(2\pi H-kT)/23)}{1-\exp(-2\pi H/23)},\qquad T=5{,}000.
$$

At each retained node, the theta sum includes every $n$ up to a verified exponent cutoff of 1,940. The omitted terms are bounded by a geometric series with coefficients $n$. For the grid beyond $|u|=14$, put $w_0=b\cos\phi$ and $E=w_0 e^{14}$. The positive envelope $e^{au}\exp(-w_0e^u)/(1-\exp(-w_0e^u))^2$ is decreasing there. Its omitted right Riemann sum is bounded by its integral. Including both sides gives $2e^{-E}/[w_0(1-e^{-E})^2]$.

The finite trigonometric sum has largest frequency in $t$ at most $14k$. The computed sum of absolute weights (counting both signs of each noncentral frequency) is below $10^6$. With 1,080 consecutive equally spaced samples, the central-cell Lagrange remainder is therefore at most $10^6(14k\,\Delta t)^{1080}(540!)^2/1080!$. The program checks that both endpoints lie in their claimed central cells and adds the interpolation, alias and truncation errors before testing signs. It verifies opposite endpoint signs and their alternating orientation throughout each series.

The transform has $2^{21}$ frequencies at 3,000-bit precision and is evaluated in eight blocks of $2^{18}$. The original computation, including refinement of the initial estimates, took 538 seconds for the quadratic character and 526 seconds for the weight-one series on its recording host. The replay uses the published 650-decimal ticks directly. [Original quadratic-character receipt](evidence/repo/research-ultra-1643/arithmetic/refine83-chi-5000.json) · [Original weight-one receipt](evidence/repo/research-ultra-1643/arithmetic/refine83-f-5000.json)
