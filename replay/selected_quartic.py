"""Exact Bernstein repairs and Arb finite moments for the selected quartic witness.

The repaired inequality holds for every real residual, including a tie.
The moment evaluation uses the specified finite nonresonance input.
The algorithms were adapted from the independent archived quartic reintegration.
"""

import heapq
import itertools
from fractions import Fraction as Q
from math import comb, factorial

from flint import acb, arb, arb_poly


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def limits(x, places=24):
    scale = 10**places
    lower = (x * scale).lower().floor().unique_fmpz()
    upper = (x * scale).upper().ceil().unique_fmpz()
    return Q(int(lower), scale), Q(int(upper), scale)


def mul(p, q):
    z = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            z[i + j] += a * b
    return z


def add(*pieces):
    return [
        sum((p[i] for p in pieces if i < len(p)), Q(0))
        for i in range(max(map(len, pieces)))
    ]


def bern(p, low, high):
    d = len(p) - 1
    power = [
        sum(p[k] * comb(k, i) * low ** (k - i) for k in range(i, d + 1))
        * (high - low) ** i
        for i in range(d + 1)
    ]
    return tuple(
        sum(power[i] * Q(comb(j, i), comb(d, i)) for i in range(j + 1))
        for j in range(d + 1)
    )


def split(b):
    levels = [b]
    while len(levels[-1]) > 1:
        a = levels[-1]
        levels.append(tuple((x + y) / 2 for x, y in itertools.pairwise(a)))
    return tuple(a[0] for a in levels), tuple(a[-1] for a in reversed(levels))


def envelope(p, q, C, c, s, domain, tolerance):
    """Bound sup(P + Q*r - C*r² - 1[x+r>0]) by exact Bernstein subdivision."""
    # In the normalized polynomial coordinate y, x=c+s*y. The residual
    # parabola peaks at r=Q/(2C). On the closed non-winning side it peaks
    # there only if Q+2Cx <= 0, and otherwise at the tie r=-x.
    x = [c, s]
    u = add(q, [2 * C * c, 2 * C * s])
    free = add(p, [t / (4 * C) for t in mul(q, q)])
    edge = add(p, [-t for t in mul(q, x)], [-C * t for t in mul(x, x)])
    lo, hi = [(v - c) / s for v in domain]
    root = tuple(bern(f, lo, hi) for f in (free, edge, u))
    best = Q(0)
    queue = []
    count = 0

    def insert(node):
        nonlocal best, count
        count += 1
        f, e, sign = node
        for j in (0, -1):
            best = max(best, f[j] - 1, e[j] if sign[j] >= 0 else f[j])
        bound = max(f) - 1
        if min(sign) <= 0:
            bound = max(bound, max(f))
        if max(sign) >= 0:
            bound = max(bound, max(e))
        if bound > best + tolerance:
            heapq.heappush(queue, (-bound, count, node))

    insert(root)
    while queue and -queue[0][0] > best + tolerance:
        _, _, node = heapq.heappop(queue)
        children = list(map(split, node))
        for sgn in (0, 1):
            insert(tuple(a[sgn] for a in children))
    return best + tolerance, count


def cheb_basis(heads, degree):
    """Integrate T_k(S/A)(S/A)^h via the scalar exponential generating function."""
    # For S=sum a_i*cos(theta_i) the normalized even moment of order 2j
    # is (2j)! times [t^j] of the product of the individual cosine series.
    A = sum(a for g, a in heads)
    m = degree // 2
    prod = arb_poly([1])
    facs = [factorial(j) for j in range(m + 1)]
    for g, a in heads:
        ratio = (a / (2 * A)) ** 2
        powers = [arb(1)]
        for j in range(1, m + 1):
            powers.append(powers[-1] * ratio)
        prod = (prod * arb_poly([v / f**2 for v, f in zip(powers, facs)])).truncate(
            m + 1
        )
    raw = [arb(0) if k % 2 else prod[k // 2] * factorial(k) for k in range(degree + 1)]
    a, b = [1], [0, 1]
    T = []
    for k in range(degree + 1):
        T.append(a)
        next_poly = [0] + [2 * v for v in b]
        for j, v in enumerate(a):
            next_poly[j] -= v
        a, b = b, next_poly
    return A, [
        [
            sum((v * raw[j + h] for j, v in enumerate(poly) if v), arb(0))
            for poly in T[: degree - 3]
        ]
        for h in range(5)
    ]


def windows(basis, degree):
    """Fold the two symmetric node angles after integrating the positive square of the sine window."""
    N = 2 * degree + 3
    alpha = [((j + 1) * arb.pi() / (degree + 2)).sin() for j in range(degree + 1)]
    norm = sum(t * t for t in alpha)
    self_corr = [
        sum(a * b for a, b in zip(alpha, alpha[k:])) / norm for k in range(degree + 1)
    ]
    out = []
    for moment in basis:
        spectrum = [acb(0)] * N
        spectrum[0] = acb(moment[0])
        for k in range(1, degree + 1):
            spectrum[k] = spectrum[-k] = acb(self_corr[k] * moment[k])
        z = acb.dft(spectrum)
        out.append([z[j].real * (1 if not j else 2) / N for j in range(degree + 2)])
    require(
        sum(out[0]).contains(1) and all(t > 0 for t in out[0]),
        "incomplete or nonpositive partition",
    )
    return out


def quantized(v):
    # Exact reproduction of the specified binary64-to-decimal-grid encoding of the saved candidate.
    return Q(round(float(v) * 10**12), 10**12)
