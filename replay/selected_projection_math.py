"""Physical Chebyshev columns and rigorous projection bounds for the selected race.

The polynomial torus moments use the finite relation exclusions for the
indicated degree and sectors. A point-valued candidate in a Gram solve is
always reevaluated using ball arithmetic.
"""

from bisect import bisect_left, bisect_right
from collections import defaultdict, deque
from math import factorial

from flint import acb, arb, arb_mat, arb_poly
from selected_quartic import ball, quantized, require


def phi(head, degree):
    """Return cosine moments of 1 and U'^2, U = sum a_i cos(theta_i) / sum a_i."""
    A = sum(a for g, a in head)
    m = degree // 2
    fact = [factorial(k) for k in range(m + 1)]
    h = arb_poly([1])
    v = arb_poly([0])
    for g, a in head:
        w = a / A
        b = [arb(1)]
        for j in range(m):
            b.append(b[-1] * (w / 2) ** 2)
        coeff = [x / f**2 for x, f in zip(b, fact)]
        ordinary = arb_poly(coeff)
        sine = arb_poly([t * (w * g) ** 2 / (2 * j + 2) for j, t in enumerate(coeff)])
        v = (v * ordinary + h * sine).truncate(m + 1)
        h = (h * ordinary).truncate(m + 1)
    raw = [[p[j] * factorial(2 * j) for j in range(m + 1)] for p in (h, v)]
    a, b = [1], [0, 1]
    out = [[], []]
    for k in range(degree + 1):
        for dest, measure in zip(out, raw):
            dest.append(
                sum((x * y for x, y in zip(a[::2], measure)), arb(0))
                if k % 2 == 0
                else arb(0)
            )
        c = [0] + [2 * x for x in b]
        for j, x in enumerate(a):
            c[j] -= x
        a, b = b, c
    return out


def physical(rows, d, drift, A, var):
    """Expand Q in the centered small-wave variable and return its three columns and C."""
    N = 2 * d + 3
    alpha = [((i + 1) * arb.pi() / (d + 2)).sin() for i in range(d + 1)]
    norm = sum(x * x for x in alpha)
    weights = [
        sum(x * y for x, y in zip(alpha, alpha[k:])) / norm for k in range(d + 1)
    ]
    val = [[arb(0)] * N for _ in range(4)]
    for j, row in enumerate(rows):
        if row is None:
            continue
        b0, b1, b2 = map(quantized, row[1])
        C, c, s = map(quantized, row[2:5])
        t = (drift - c) / s
        for v, x in zip(
            val, [b0 + b1 * t + b2 * t * t, (b1 + 2 * b2 * t) / s, b2 / s**2, C]
        ):
            v[j] = v[-j] = ball(x)

    def times_x(p):
        a = [arb(0)] * (len(p) + 1)
        a[1] = p[0]
        for j, v in enumerate(p[1:], 1):
            a[j + 1] += v / 2
            a[j - 1] += v / 2
        return a

    co = []
    for v in val:
        dft = acb.dft([acb(t) for t in v])
        co.append(
            [dft[k].real * weights[k] * (2 if k else 1) / N for k in range(d + 1)]
        )
    p0, p1, p2, C = co
    p1x, p2x = times_x(p1), times_x(p2)
    p2xx = times_x(p2x)
    for v in (p0, p1, p2, C):
        v.extend([arb(0), arb(0)])
    p1x.append(arb(0))
    p2x.append(arb(0))
    return [
        [x + A * y + A * A * z + var * w for x, y, z, w in zip(p0, p1x, p2xx, p2)],
        [x + 2 * A * y for x, y in zip(p1, p2x)],
        p2,
        C,
    ]


def differentiated(p):
    out = [arb(0)] * (len(p) - 1)
    carry = [arb(0), arb(0)]
    for k in range(len(p) - 1, 0, -1):
        j = k - 1
        carry[j % 2] += k * p[k]
        out[j] = carry[j % 2] * (2 if j else 1)
    return out


def profiles(cols, moments, degree, step):
    """At each degree, bound the full residual energy by explicit midpoint trial coefficients."""
    n = len(cols[0])
    width = len(cols)

    def corr(p):
        # T_i T_j=(T_(i+j)+T_|i-j|)/2. The polynomial convolutions form
        # the Toeplitz/Hankel products without any Gram-factor assumption.
        u, v = arb_poly(p), arb_poly(p[::-1])
        m = arb_poly(moments)
        f, r = u * m, v * m
        return [
            (f[i] + r[n - 1 - i] - p[i] * moments[0] + r[n - 1 + i]) / 2
            for i in range(n)
        ]

    cs = [corr(p) for p in cols]
    E = [sum(a * b for a, b in zip(p, v)) for p, v in zip(cols, cs)]
    full = [x.upper() for x in E]
    require(all(x >= 0 for x in full), "negative total energy")
    out = {-1: full}
    prev = full
    for k in range(0, degree + 1, step):
        delta = [arb(0)] * width
        for parity in (0, 1):
            ids = list(range(parity, k + 1, 2))
            if not ids:
                continue
            G = arb_mat(
                [[(moments[i + j] + moments[abs(i - j)]) / 2 for j in ids] for i in ids]
            )
            b = arb_mat([[v[i] for v in cs] for i in ids])
            try:
                x = G.solve(b)
            except (ZeroDivisionError, ValueError):
                continue
            v = arb_mat(
                [[x[i, j].mid() for j in range(width)] for i in range(len(ids))]
            )
            cost = v.transpose() * (G * v - 2 * b)
            for j in range(width):
                delta[j] += cost[j, j]
        now = [(e + r).upper() for e, r in zip(E, delta)]
        require(all(x >= 0 for x in now), ("negative residual energy", k))
        prev = [min(a, b) for a, b in zip(prev, now)]
        out[k] = prev
    return out


def reflected(C, head, cut, n=65536):
    """Grid interpolation with a uniform second derivative bound and a monotone range-maximum deque."""
    require(cut > 0 and n > len(C), "reflection cutoff or interpolation grid")
    F = [acb(0)] * (2 * n)
    F[0] = acb(C[0])
    for k, v in enumerate(C[1:], 1):
        F[k] = F[-k] = acb(v / 2)
    vals = acb.dft(F)
    h = arb.pi() / n
    interpolation = h * h * sum(k * k * abs(v) for k, v in enumerate(C)) / 8
    radius = sum(a / (arb(1) / 4 + g * g).sqrt() for g, a in head) / sum(
        a for g, a in head
    )
    scale = 10**14

    def down(v):
        return int((v * scale).lower().floor().unique_fmpz())

    def up(v):
        return int((v * scale).upper().ceil().unique_fmpz())

    lo, hi = [], []
    for i in range(n + 1):
        x = -(i * h).cos()
        lo.append(down(x))
        hi.append(up(x))
    # The search grid is increasing in x=-cos(i*h). The DFT gives
    # C(cos(j*h)), so its samples at the endpoints are j=n-i and n-i-1.
    # The interpolation error is at most h^2/8 times the supremum of the
    # absolute second derivative of theta -> C(cos(theta)).
    peaks = [
        up(max(vals[n - i].real.upper(), vals[n - i - 1].real.upper()) + interpolation)
        for i in range(n)
    ]
    # Left/right endpoints of the companion range increase as the main cell decreases.
    # An admissible reflected pair satisfies |x+y| <= radius. Inflate every
    # grid endpoint outwards before searching for the partner interval.
    keep = deque()
    end = 0
    best = 0
    r = up(radius)
    for i in range(n - 1, -1, -1):
        start = max(0, bisect_left(hi, -r - hi[i + 1]) - 1)
        stop = min(n, bisect_right(lo, r - lo[i]))
        while end < stop:
            while keep and peaks[keep[-1]] <= peaks[end]:
                keep.pop()
            keep.append(end)
            end += 1
        while keep and keep[0] < start:
            keep.popleft()
        if start < stop:
            require(keep and start <= keep[0] < stop, "invalid angular companion")
            best = max(best, peaks[i] + peaks[keep[0]])
    return (
        (arb(best) / (2 * scale)).sqrt() + (arb(max(peaks)) / scale).sqrt() / (2 * cut)
    ) ** 2


def sector_bins(rest, T, L, width):
    """Group the cosine and centered-square sectors by sum/difference frequency. Everything in rest is off the head."""
    peaks = {}
    bands = [defaultdict(lambda: arb(0)) for _ in range(4)]
    bands[0][0, 0] = arb(1)
    for g, a in rest:
        if g > L:
            continue
        require(g < L and (g < T or g > T), "sector box straddles a cutoff")
        high = width * int((g / width).upper().ceil().unique_fmpz())
        low = high - width
        require(low < g < high, "uncertain bin")
        if g < T:
            u, z = peaks.get((low, high), (arb(0), arb(0)))
            peaks[low, high] = u + a * a, z + a**4
        else:
            bands[3][max(T, low), min(L, high)] += a * a / 2
    rows = sorted(peaks.items())
    for i, ((lo, hi), (b, q)) in enumerate(rows):
        bins = bands[2]
        bands[1][lo, hi] += b / 2
        bins[2 * lo, 2 * hi] += q / 8
        pair = (b * b - q) / 4
        bins[2 * lo, 2 * hi] += pair
        bins[0, hi - lo] += pair
        for (ll, hh), (c, _) in rows[:i]:
            w = b * c / 2
            bins[lo + ll, hi + hh] += w
            bins[max(0, lo - hh), hi - ll] += w
    return bands
