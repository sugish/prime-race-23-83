# The high-zero variance for the strong −23 upper bound

For $F=L_{\chi_{-23}}L_f^2$, group the positive ordinates by their actual height and write $\mu_t=m_\chi(t)+2m_f(t)$. Under GRH for these two functions, the certificate uses

$$
 V=\sum_{t>T}\frac{\mu_t^2}{18(1/4+t^2)}
 <\frac{371467926623}{4000000000000000},\qquad T=10000.
$$

The finite computation supplies bounds on an explicit-formula detector and on a positive sum over distinct ordinates. The argument allows coincident or repeated zeros in the unknown spectrum. The zero counts below $T$ also exclude a central zero. [Transfer to the prime race](strong23-transfer.md)

Run the following from the repository root.

~~~sh
uv run replay/strong23_tail.py all
~~~

The individual targets are `moments`, `receipts`, `pairs` and `combine`. The receipts target recombines signed prime intervals and interpolation allowances from earlier computations. The pairs target reads the height-80,000 boxes, whose endpoint signs and counts have their own verifier. [Code](strong23_tail.py) · [Prime receipts](strong23_tail_receipts.py) · [Zero certification](strong23_zeros.md)

To evaluate the mixed signed prime sum directly from its 25,617,272 terms, run `uv run replay/strong23_raw.py`. A successful full run checks its upper bound against the same `PRIME_CAP` consumed here. The `--check` option compares a short prefix with the original Green function formula. [Prime-power derivation and replay](strong23_raw.md)

## What the detector bounds

Put $w(t)=1/(4+t^2)$, $s_b(v)=\sin(bv/2)/(bv/2)$ and $K=(\sum_{a=2,4,\ldots,20}x_a s_a)^2$, with the ten rational weights in `AMPLITUDES`. Thus $K\ge0$, $K(0)=1$. Expanding $K=\sum_{b=1}^{20}c_b s_b^2$ by the product-to-sum formula gives both signs among the $c_b$. The code checks $\sum c_b=1$ and $k=\sum 2c_b/b=60109350041/600000000000$.

At each $t>T$, sum $\mu_u K(u-t)$ over ordinates of **both signs**, multiply by $\mu_t w(t)$, then sum over the **positive** $t>T$. Call the resulting quantity $D$. Its diagonal is $\sum_{t>T}\mu_t^2w(t)$. Write $R=(T^2+4)/(T^2+1/4)>1$. Since $(t^2+4)/(t^2+1/4)\le R$, each certified distinct pair $t,u>T$ permits the subtraction of at least

$$
 \mu_t\mu_u\,[w(t)+w(u)]K(t-u)/18
$$

from $RD/18$ when bounding $V$. Every omitted off-diagonal term is nonnegative. For this subtraction, one certified zero in each disjoint box suffices. The counts are needed for the low spectral subtraction described below.

Write $b_n=-[n^{-s}]F'/F$ and $G(\ell)=\sum_{t>T}\mu_t w(t)\cos(t\ell)$. The signed prime term in bandwidth $b$ is

$$
 C_b=-\frac2b\sum_{\log n<b}\frac{b_n}{\sqrt n}
           (1-\log n/b)G(\log n).
$$

The ordinary Weil explicit formula for each squared sinc expresses $D$ as its archimedean terms plus $C=\sum c_b C_b$. The receipt calculation uses the lower end of $C_b$ for negative $c_b$ (bands 1–9) and the upper end for positive $c_b$ (bands 10–20). For bands 16–20 the recorded endpoints for the prime sum and its original raw detector enclose the same computed prime sum. Subtracting the lower archimedean and moment contributions from that detector's upper endpoint recovers more digits. For bands 19 and 20 it also accounts for the error common to the two tapered sums and the improvement from narrower low-zero boxes. Those signed sums, prime-weight lower sums and center-error improvements are inputs to the short receipts command. The independently recomputed $M,J$ below enter only the **new** archimedean allowance. The original explicit formula, and the Green function used to evaluate $G$, are in `race-three-tail/average-proof.txt`. [Original source packet](selected-raw-inputs.zip) · [Explicit-formula normalization](selected-scope.md)

Set $M=\sum_{t>T}\mu_tw(t)$, $J=\sum_{t>T}\mu_tw(t)\log(t/T)$ and $Q=\sqrt{23/\pi}\,(\sqrt{23}/(2\pi))^2$. The raw upper bound is

$$
 \frac{R}{18}\left[k\Big((\log Q+\tfrac52\log T-\tfrac12\log 2)M+\tfrac52 J\Big)
      + \frac{M}{1600}\sum_b \frac{2|c_b|}{b} + C\right].
$$


For the gamma allowance, a factor with $(\alpha,\kappa)=(3/4,1/2)$ or $(1/2,1)$ averages $\Re\psi(\alpha+i\kappa(t+v))$ against $b s_b(v)^2/(2\pi)$. The difference from its value at $v=0$ is the cosine transform at $y=\kappa t$ of $q(x)=e^{-\alpha x}\min(x/d,1)/(1-e^{-x})$, $d=b/\kappa$. This follows from the digamma integral and the triangle transform of the squared sinc. On $[0,d]$, $q(x)=e^{-(\alpha-1/2)x}x/(2d\sinh(x/2))$ is decreasing, as is $q$ on $[d,\infty)$. Integration by parts bounds the absolute difference by $q(0)/y=1/(bt)$.

For the unsmoothed value, apply the digamma recurrence 40 times, then Binet's formula at $W+iy$, $W=\alpha+40$. The absolute error in replacing $\Re\psi(\alpha+iy)$ by $\log y$ is at most

$$
 \frac1{12\cdot40^2}
 +\frac{41^2+41}{2y^2}
 +\frac{\sum_{j=0}^{39}(3/4+j)}{y^2}.
$$

In Binet's integral the two denominator factors each have modulus at least $W$. The other terms bound $\log|W+iy|-\log y$, the inverse linear term, and the recurrence. Here $y\ge5000$ and $1/(bt)\le1/10000$. The code checks that $5/2$ times the sum of these errors is less than $1/1600$, giving the two-sided bound required by the signed band coefficients.

## Mass, logarithmic moment and positive pairs

* **Mass.** The symmetric product for the completed $F$ gives $\sum_{t>0}\mu_t/(s^2+t^2)=(\Lambda_F'/\Lambda_F)(1/2+s)/(2s)$. At $s=2$, subtract all 15,132 Dirichlet and 25,275 form zeros below $T$, with their respective weights. The total uses the original Dirichlet jet and completed-theta derivative at $5/2$ from `transform.completed_data`. The result lies between $20399071499369/25000000000000000$ and $20399071499631/25000000000000000$.
* **Logarithmic moment.** Let $S(s)$ denote the same sum after low-zero subtraction and $H(s)=(s^2S(s)-4M)/(s^2-4)$. Each summand of $H$ is $\mu_t w(t)t^2/(s^2+t^2)$. Integrating it from $s=8$ to $\infty$ against $ds/s$ and subtracting $M\log(T/8)$ gives $J+\tfrac12\sum\mu_t w(t)\log(1+8^2/t^2)\ge J$. Evaluate the transform at $8\cdot 2^{j/32}$, $0\le j\le1280$, using the real logarithmic derivative and certified head boxes. With $\sigma=s+1/2$, the omitted Euler terms above $128$ are bounded by $5\int_{128}^\infty x^{-\sigma}\log x\,dx$. For $s>128$ the entire Euler derivative is below $10^{-37}$ by the first term and the same integral starting at 2. For a single scaled summand $h=(1+c e^{2x})^{-1}$, one has $h''''=16h(1-h)(1-2h)(1-12h(1-h))$, of absolute value at most 8. The composite Simpson allowance is $1280((\log 2)/32)^5\,8M/180$. For $s\ge L=8\cdot 2^{40}$, omit the low-zero subtraction and use $\psi(u)\le\log u$ to bound the remaining integral by $1.001[\log Q+10^{-37}+\tfrac52(\log L+1+2/L)]/(2L)$. The resulting $J$ is at most $895546120607166047373/10^{24}$.
* **Pairs.** Outward round the enlarged decimal boxes to the grid $2^{-36}$ and use integer lower weights $\lfloor10^{14}w(t_{\mathrm{right}})\rfloor$. Exactly **843,074,428** unordered disjoint pairs between heights 10,000 and 80,000 have center differences below 450. Bin the differences in cells of width $h=1/4096$, each divided into 1024 subcells. Let $u$ be the exact weighted mean of the subcell midpoints in one cell and $\rho$ the maximum box radius after rounding. The true kernel mean is at least $K(u)-\sup|K'|(2\rho+h/2048)-h^2\sup|K''|/8$. The linear Taylor term about the mean cancels for the midpoints, whose variance is at most $h^2/4$. Derivative bounds follow from $s_b(v)=\int_0^1\cos(bvz/2)\,dz$ near the origin and from differentiating the quotient away from it. Replace a negative cell bound by zero and round down to $10^{-17}$ before integer accumulation.

| Quantity | Certified value |
|---|---:|
| Raw upper bound $RD/18$ | $143705224815972561/10^{21}$ |
| Subtracted pair contribution, lower bound | $2287720942210046047345630507/(45\cdot10^{30})$ |
| Raw upper bound minus pair contribution | $4179014174508719197654369493/(45\cdot10^{30})$ |
| Rounded allowance used by the finite witness | $371467926623/4000000000000000$ |

See the finite witness for how this allowance enters its residual charge. [Witness and replay](strong23.md)
