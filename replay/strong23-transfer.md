# From the 87-cell upper witness to the strict −23 prime lead

**Proposition.** Let $A(x)$ count primes represented by $u^2+uv+6v^2$, once per prime. Assume GRH for the quadratic Dirichlet and weight-one dihedral $L$-functions of discriminant $-23$. Let $g,\Delta,q,K,V$ be the one-sided bounds below. Then

$$
\limsup_{Y\to\infty}\frac1Y\int_{\log 2}^Y
  \mathbf1_{\{6A(e^y)>\pi(e^y)\}}\,dy
\ \le\ 1-g-\Delta+q\sqrt V+KV .
$$

The finite cutoff is $T=10{,}000$ throughout. To recover a percentage, multiply the right side by 100. The [4.0865% proposition](selected-transfer.md) gives the arithmetic explicit formula and its cited hypotheses; here the degree, cutoff, polynomial and residual charges are those of the **strong** upper witness.

### The finite minorant, including its boundary

Write $M_Y f=Y^{-1}\int_{\log 2}^Y f(y)\,dy$, and $M f=\lim_Y M_Y f$ when it exists. Put $E(y)=y e^{-y/2}(A(e^y)-\pi(e^y)/6)$ and $S=-E$. At each distinct positive ordinate write $\mu_\gamma=m_\chi(\gamma)+2m_f(\gamma)$, combining multiplicities at a common height. With the central zeros excluded by the [contour counts](zero_provenance.md), the drift of $S$ is $+1/2$. Define

$$
w_\gamma(y)=\frac{\mu_\gamma}{3}\Re\frac{e^{i\gamma y}}{1/2+i\gamma},\qquad
X(y)=\tfrac12+\sum_{0<\gamma\le T}w_\gamma(y),\qquad
r(y)=S(y)-X(y).
$$

The 40,407 finite waves are ordered by amplitude. The degree-1010 Jackson windows $W_j$ depend on the sum of the first 80, normalized by their total amplitude. They are nonnegative and sum to one. Write $Z$ for the drift plus the first $80+1{,}300$ waves. The remaining 39,027 bound $|X-Z|$ by the sum of their amplitudes. Each cell uses fixed affine coordinates $x=(X-c_j)/s_j$, $z=(Z-c_j)/s_j$. In 87 cells a polynomial $p_j(x,z)$ replaces the repaired quartic in $x$; the linear coefficient $q_j(x)$ and the nonnegative curvature $C_j$ are unchanged. Include the downward repair or slack in $p_j$, and give unused cells zero coefficients.

On the entire enclosed $(X,Z)$ domain, each repaired cell satisfies

$$
p_j+q_j u-C_j u^2\ \le\ \mathbf1_{\{X+u>0\}}\qquad(u\in\mathbb R).
$$

For an active cell the positive branch is bounded by the unrestricted maximum $p_j+q_j^2/(4C_j)$. On the closed branch $u\le-X$, the maximum is at the vertex if $q_j+2C_jX\le0$, and otherwise at $u=-X$. The quartic and sextic checks bound these maxima by 1 and 0 on the respective branches. Multiplying by $W_j$ and summing yields the same inequality with $P=\sum W_jp_j$, $Q=\sum W_jq_j$, $C=\sum W_jC_j$. Substitution of the **actual** $u=r(y)$ gives a minorant of $\mathbf1_{\{-E(y)>0\}}$, also when $E(y)=0$. [Quartic check](selected_quartic.py) · [Sextic strip check](strong23_strips.py)

### The finite means and the residual

The finite relation exclusions identify $M(P)$ with the constant term for the degrees used. The quartic needs at most four external factors and head degree at most 1014. The additional monomials $z^5,z^6,xz^4$ need head degree at most 1016. In $xz^4$, a term containing one of the last 39,027 waves uses at most four auxiliary waves. Known phase shifts do not affect the constant term under these bounded exclusions. Integrating the repaired quartics gives a lower bound $g$; adding the 87 individual gains rounded down gives $\Delta$. Each gain is measured against the original quartic before its downward repair, so adding it to the repaired lower bound is conservative. [Finite relation supports and scans](strong23_relations.md) · [Polynomial coefficients and moment replay](strong23.py)

Set $R_H=\sum_{T<\gamma\le H}w_\gamma$ for $H>T$. With $\|f\|_2^2=\limsup_Y M_Y|f|^2$, Devin's explicit-formula estimate as applied in the [arithmetic proof](selected-transfer.md#arithmetic-and-analytic-inputs) gives $\epsilon_H=\|r-R_H\|_2\to0$. First take the mean at fixed $H$, then let $H\to\infty$. In replacing $r$ by $R_H$, the limsup of the absolute linear mean error is at most $\|Q\|_\infty\epsilon_H$. The quadratic error is at most $\|C\|_\infty\epsilon_H(\|r\|_2+\|R_H\|_2)$ by Cauchy–Schwarz. Both norms in parentheses stay bounded. This passage takes limits only in the polynomial.

For fixed $H$, three estimates now suffice.

* Orthogonality of distinct physical frequencies gives $M(R_H^2)=\sum_{T<\gamma\le H}\mu_\gamma^2/[18(1/4+\gamma^2)]\le V$. The [tail detector](strong23_tail.md) bounds the grouped square even at a repeated or common high zero.
* Write $\Pi_{>T}Q$ for the part of the finite Fourier sum with absolute frequency above $T$. Then $|M(QR_H)|=|M((\Pi_{>T}Q)R_H)|\le q\sqrt V$, where $q$ bounds $\|\Pi_{>T}Q\|_2$. The [projection replay](strong23_projection.py) groups the quadratic external terms by their frequency shifts, using the four-factor relation exclusion for the squared norm of the retained terms.
* The [physical reflection bound](strong23_curvature.py) gives $M(CR_H^2)\le K M(R_H^2)$. Indeed, for the odd and even parts $R_H=O+J$, $\|O\|_2\le\|R_H\|_2$ and $\|J\|_2\le\|R_H\|_2/(2T)$. Since a finite trigonometric mean is invariant under $y\mapsto-y$ and $O^2$ is even, $M(CO^2)=M(((C(y)+C(-y))/2)O^2)$. If $K_0$ bounds that averaged coefficient and $K_1$ bounds $\sup C$, the triangle inequality for $\|\sqrt C\,R_H\|_2$ gives $K=(\sqrt{K_0}+\sqrt{K_1}/(2T))^2$.

Thus $\liminf_Y M_Y\mathbf1_{\{-E>0\}}\ge g+\Delta-q\sqrt V-KV$. The pointwise inequality $\mathbf1_{\{E>0\}}\le1-\mathbf1_{\{-E>0\}}$ gives the proposition. This proves an upper logarithmic density without requiring linear independence of all ordinates, zero mass at ties, or existence of the lead density.

### Numerical inputs

The [finite replay](strong23.py) gives $g=0.96431552464021280543048676539047$ and $\Delta=343678085622906767744/10^{24}$ in **probability**. The latter saves $0.0343678085622906767744$ percentage points. The [tail replay](strong23_tail.py) supplies $V=371467926623/4000000000000000$. The endpoint command computes $q\le0.0196431094761652324887198$ and $K\le26.7660650376403615304624313$. Substitution gives an upper logarithmic density of at most **$3.801577671195\%$**, rounded upward. The [archived conservative endpoint](../records/witnesses/upper23-audit.json), $3.804748297350487884022329\%$, uses its own projection charge. The [zero checks](strong23_zeros.py) and [relation checks](strong23_relations.md) cover separate inputs to the finite mean.

```sh
uv run replay/strong23.py --part strips
uv run replay/strong23.py --part endpoint
```
