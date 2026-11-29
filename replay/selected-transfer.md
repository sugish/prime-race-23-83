# From the 4.0865% certificate to prime counts

**Proposition.** For $D=-23,-83$, let $A_D(x)$ count primes represented by the principal form of discriminant $D$, counting each prime once. Put

$$
d_D(e^Y)=\frac1Y\int_{\log 2}^Y \mathbf1_{\{6A_D(e^y)>\pi(e^y)\}}\,dy .
$$

Assume GRH for the quadratic Dirichlet and weight-one dihedral $L$-functions of each discriminant. With the finite enclosures, inequalities and tail bounds specified below, the recomputed projection costs give

$$
\limsup_{Y\to\infty} d_{-23}(e^Y)
\ \le\ 4.085871484609\% \ <\ 4.0865\% \ <\ 4.086941157160\%
\ \le\ \liminf_{Y\to\infty}d_{-83}(e^Y).
$$

### Arithmetic and analytic inputs

For either discriminant the class group has order three. Its Hilbert class field over $\mathbb Q$ has group $S_3$, with complex conjugation acting by inversion on the class group. An unramified prime is represented by the principal form exactly when it splits completely. For the sign character $\chi$ and standard character $\tau$ one has $6\mathbf1_{\{g=1\}}-1=\chi(g)+2\tau(g)$. Thus the two prime sums have weights $1/6$ and $2/6$ in

$$ E_D(y)=y e^{-y/2}\big(A_D(e^y)-\pi(e^y)/6\big). $$

The single ramified prime changes the normalized character expression by $O(ye^{-y/2})$. The two characters give real self-dual $L$-functions. They satisfy Devin's Definition 1.1: unramified Euler parameters have absolute value one (finite image), and the completed nontrivial Dirichlet and dihedral Hecke functions are entire of order one with functional equation. For the squared Euler parameters the characters at $g^2$ are $1$ and $1-\chi(g)+\tau(g)$. Up to the ramified factor the corresponding products are $\zeta$ and $\zeta L_\tau/L_\chi$. They are nonzero and regular on $\Re s=1$ away from their simple pole at 1, as required for the prime-square term. This uses the usual zero-free line for zeta, with no assumption on its zeros inside the strip. [Devin, Definition 1.1 and Example 1(2)–(3)](https://arxiv.org/html/1706.06394#S1.SS2)

**Proof.** Write $M_Y f=Y^{-1}\int_{\log 2}^Y f(y)\,dy$, and $\|f\|_2=(\limsup_Y M_Y|f|^2)^{1/2}$. Write $M$ when the mean exists. In the prime-square term the class averages of $\chi(g^2)$ and $\tau(g^2)$ each equal one, so removing the squares gives drift $-(1+2)/6=-1/2$. At height 14 the half-counts in the symmetric contours are 7, 6, 9 and 9. The certified positive-height boxes and their conjugates account for every zero, excluding central zeros in all four functions. At each *distinct* positive ordinate put $\mu_\gamma=m_\chi(\gamma)+2m_\tau(\gamma)$, with multiplicity within each function. Set

$$
F_{D,H}(y)=-\tfrac12-\tfrac13\sum_{0<\gamma\le H}
  \mu_\gamma\,\Re\!\left(\frac{e^{i\gamma y}}{1/2+i\gamma}\right).
$$

Under GRH the real parts in the explicit formula are $1/2$. Devin's Proposition 4.5, equations (4)–(5), bounds the mean square of its truncation error; Lemma 4.7 and equation (10) remove prime powers and pass to the unweighted prime sum. In equation (11) the off-critical-line term vanishes here. Applying these bounds first to each function at fixed $H$, then combining with the two weights, gives $\|E_D-F_{D,H}\|_2^2\ll_D \log^2(2H)/H$. Thus $Y$ tends to infinity first and $H$ second. [Devin, §4.2](https://arxiv.org/html/1706.06394#S4.SS2) · [§4.3](https://arxiv.org/html/1706.06394#S4.SS3) · [§4.4](https://arxiv.org/html/1706.06394#S4.SS4) · [Contour counts and enclosures](zero_provenance.md)

### Insert the arithmetic residual before taking limits

Use $S=\sigma E_D$, with $\sigma=-1$ at $-23$ and $+1$ at $-83$. Let $X$ contain the drift $-\sigma/2$ and all signed waves below $T$. The windows depend on the sum of the indicated largest-amplitude waves (the *head*). Write $B$ for the waves between $T$ and $L$ and $R_H$ for those between $L$ and $H$, with their physical phases and signs from $\sigma F_{D,H}$. The certified boxes avoid the fixed cutoffs $T,L$ and 10,000. Use $L<\gamma\le H$ at the variable endpoint. Define $r=S-X$ from the actual prime counts and $r_H=B+R_H$.

| $D$ | Drift in $X$ | Head size | $T$ | $L$ | Variance cap above 10,000 |
|---|---:|---:|---:|---:|---:|
| $-23$ | $+1/2$ | 80 | 5,000 | 10,000 | $69/500000$ |
| $-83$ | $-1/2$ | 120 | 1,500 | 5,000 | $77/500000$ |

The finite certificate gives bounded trigonometric polynomials $P,Q,C$ by summing the repaired cell polynomials with their nonnegative windows. The windows sum to one (unused cells contribute zero). For every $y$ and every real $u$ they satisfy $P(y)+Q(y)u-C(y)u^2\le\mathbf1_{\{X(y)+u>0\}}$. The repair checks the closed half-line $u\le-X(y)$ with right side zero. In particular, substituting **$u=r(y)$** bounds the strict arithmetic event at ties as well. [Pointwise Bernstein check](selected_quartic.py) · [Finite integral](selected_finite.py)

Put $\epsilon_H=\|r-r_H\|_2=\|E_D-F_{D,H}\|_2$. The norms $\|r_H\|_2$ and $\|r\|_2$ stay bounded by the triangle inequality and convergence. Cauchy–Schwarz and $r^2-r_H^2=(r-r_H)(r+r_H)$ give

$$
\begin{aligned}
\limsup_Y |M_Y[Q(r-r_H)]|&\le \|Q\|_\infty\epsilon_H,\\
\limsup_Y |M_Y[C(r^2-r_H^2)]|&\le \|C\|_\infty\epsilon_H
       (\|r\|_2+\|r_H\|_2).
\end{aligned}
$$

Both errors tend to zero with $H$. For fixed $H$ the polynomial on the right below has a mean, since it is a finite exponential sum. These means are Cauchy as $H$ increases by the two displayed estimates applied through the common residual $r$. The pointwise bound gives

$$
\liminf_Y M_Y\mathbf1_{\{S>0\}}\ \ge\
\lim_{H\to\infty} M\big[P+Qr_H-Cr_H^2\big].
$$

### Which inequalities enter the finite mean?

For fixed $H$, averaging an exponential keeps exactly its real frequency-zero term. The finite relation checks justify the torus moments only for the monomials actually integrated. Distinct positive ordinates are pairwise orthogonal in this mean even when they satisfy higher relations. Hence

$$ M(R_H^2)=\sum_{L<\gamma\le H}\frac{\mu_\gamma^2}{18(1/4+\gamma^2)}. $$

This squares the *grouped* coefficient at every shared or repeated zero. Above 10,000 the positive detector bounds the full infinite sum by the cap in the table. At $-83$ the bands between 5,000 and 10,000 have their own enclosed variances. [Finite relation checks](selected-scope.md#which-finite-relations-can-be-checked-from-the-zero-boxes) · [Variance caps, detector and replay](selected-scope.md#where-the-far-tail-saving-comes-from)

Write $Q_0$ and $C_0\ge0$ for the linear coefficient and curvature built from degree-420 windows. The repaired minorant uses degree-840 windows. Write $V$ for the certified upper bound for the variance above $L$. The following bounds apply for every $H\ge10{,}000$: the variances of truncated bands are bounded by their full variances, while the projected fields are fixed.

| Quantity in the expanded mean | Certificate input |
|---|---|
| $M(P)$ | Lower bound $g$ from the repaired quartic integral. |
| $M(Q_0 B)$ and $M(C_0B^2)$ | The mixed-frequency checks give $0$ and $M(C_0)M(B^2)$ respectively. The latter has upper bound $d$. |
| $\lvert M[(Q_0-2C_0B)R_H]\rvert$ | Upper bound $\ell$. At $-23$, project the coefficient onto frequencies above $L$ in absolute value and multiply its norm by $\sqrt V$. At $-83$, bound the projection at 50 cuts and apply Young's inequality band by band. |
| $M(C_0R_H^2)$ | Upper bound $kV$ from the physical time reflection described below. |
| Change from $(Q_0,C_0)$ to $(Q,C)$ | Total loss at most $e$. The retained coefficient differences are bounded on the certified range of $X$ using $\|r_H\|_2\le\sqrt{M(B^2)+V}$. Omitted linear modes have zero mean against $B$ by the mixed checks and frequency support below $L$ against $R_H$. The extra unit of curvature at $-23$ costs at most $M(B^2)+V$. |

For the reflection step let $Z$ be the head sum divided by the sum of its amplitudes $a_\gamma=\mu_\gamma/(3|1/2+i\gamma|)$. The physical phases give $|Z(y)+Z(-y)|\le \rho$ with $\rho=(\sum_{\rm head}a_\gamma/|1/2+i\gamma|)/\sum_{\rm head}a_\gamma$. Write $R_H=O+J$ for its odd and even parts. By orthogonality, $\|O\|_2\le\|R_H\|_2$ and $\|J\|_2\le\|R_H\|_2/(2L)$, since the even coefficient of each wave has magnitude $a_\gamma/(2|1/2+i\gamma|)$. If $K_0$ bounds $(C_0(z)+C_0(z'))/2$ on $|z|,|z'|\le1$, $|z+z'|\le\rho$, and $K_1$ bounds $\sup C_0$, then averaging at $y$ and $-y$ gives $M(C_0(Z)O^2)\le K_0 M(O^2)$. The triangle inequality gives $k=(\sqrt{K_0}+\sqrt{K_1}/(2L))^2$. Reflection preserves the mean of finite trigonometric polynomials for arbitrary frequencies. [Projection at $-23$](selected_upper_projection.py) · [Band bounds at $-83$](selected_lower_projection.py) · [Reflection and Gram bounds](selected_projection_math.py)

Expanding $r_H=B+R_H$ now gives $M[P+Qr_H-Cr_H^2]\ge g-d-\ell-kV-e$. At $-83$ this bounds the lower lead density directly. At $-23$ use $\mathbf1_{\{E_D>0\}}\le1-\mathbf1_{\{-E_D>0\}}$ and take the limsup. Multiplying by 100 gives the percentage endpoints: the replay rounds $100(1-g+d+\ell+kV+e)$ **up** at $-23$ and $100(g-d-\ell-kV-e)$ **down** at $-83$. The bounds allow mass at zero and make no assumption of linear independence or existence of either lead density. $\square$

Run `uv run replay/selected_full.py` from the repository root to reproduce both percentages, the finite mean, the middle diagonal and the linear, curvature and combined lift charges. The inputs and commands for the zero boxes, relation checks and far variances are indexed in the selected witness guide. The stronger 0.45-percentage-point comparison has its own witnesses. [Baseline run and exact endpoint output](https://github.com/sugish/prime-race-23-83/actions/runs/46252589879/job/141314000230#step:6) · [Charge calculation](selected_full.py) · [Input reconstruction](selected-scope.md)
