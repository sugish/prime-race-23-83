"""Bound the linear projection and reflected curvature for the -83 witness."""

from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import isqrt

from flint import arb, ctx
from selected_projection_math import (
    differentiated,
    phi,
    physical,
    profiles,
    reflected,
    sector_bins,
)
from selected_quartic import limits, require

SOURCE_CUT = 1500
OUTER_CUT = 5000
CUTS = (*range(OUTER_CUT, 6501, 50), *range(6600, 8001, 100), 8500, 9000, 9500, 10000)


def sqrt_up(value):
    """Upper rational square root on the 32-decimal grid."""
    scale = 10**32
    numerator = value.numerator * scale**2
    root = isqrt(numerator // value.denominator)
    if root * root * value.denominator < numerator:
        root += 1
    return Fraction(root, scale)


def band_price(energy, variance):
    """Apply Young's inequality with positive nondecreasing scales.

    If e[i] bounds the cumulative squared projection above cut i, summation
    by parts bounds the energy charge by sum((t[i]-t[i-1])*e[i])/2.
    Adjacent pools whose optimal scales are out of order are merged before
    choosing rational scales. The final expression uses the scales exactly.
    """
    require(len(energy) == len(variance) and len(energy) > 0, "band dimensions")
    cumulative = []
    for value in energy:
        cumulative.append(min(cumulative[-1], value) if cumulative else value)

    pools = []
    for i, v in enumerate(variance):
        following = cumulative[i + 1] if i + 1 < len(cumulative) else 0
        pools.append((v, cumulative[i] - following, 1))
        while len(pools) >= 2:
            v1, e1, n1 = pools[-2]
            v2, e2, n2 = pools[-1]
            if v1 * e2 <= v2 * e1:
                break
            pools[-2:] = [(v1 + v2, e1 + e2, n1 + n2)]

    scales = []
    for v, e, n in pools:
        require(v > 0 and e > 0, "empty or flat Young pool")
        scales.extend([sqrt_up(v / e)] * n)
    require(scales == sorted(scales), "Young scales out of order")
    cost = 0
    previous = Fraction(0)
    for v, t, e in zip(variance, scales, cumulative, strict=True):
        cost += v / t + (t - previous) * e
        previous = t
    return cost / 2


def lower_projection(head, rest, base, far_variance):
    """Return linear charge, curvature coefficient, variance above 5000, cut count.

    The inputs contain enclosed positive ordinates with their wave amplitudes
    through height 10000. The last band uses the supplied B17 variance above
    10000. Earlier bands are obtained anew from the zero boxes.
    """
    with ctx.workprec(2600):
        amplitude = sum(a for _, a in head)
        max_head = max(g.upper() for g, _ in head)
        variance = sum(a * a / 2 for g, a in rest if g < SOURCE_CUT)
        columns = physical(base["sets"], 420, Fraction(-1, 2), amplitude, variance)
        measures = phi(head, 844)
        projection = [
            profiles(columns, measures[0], 112, 2),
            profiles([differentiated(p) for p in columns], measures[1], 112, 2),
        ]
    with ctx.workprec(240):
        strips = []
        for step in (2, 5, 11, 20, 38, 65, 110, 180, 300, 480):
            sigma = arb(step) / 10000
            radius = (
                (sum(a * (sigma * g).sinh() ** 2 for g, a in head) / amplitude)
                .sqrt()
                .asinh()
            )
            growth = [(j * radius).cosh() for j in range(423)]
            sums = []
            for column in columns:
                tail = [arb(0)] * 424
                for j in range(422, -1, -1):
                    tail[j] = tail[j + 1] + abs(column[j]) * growth[j]
                sums.append(tail)
            strips.append((sigma, sums))

        @cache
        def energy_above(twice_cutoff, column):
            # Low Chebyshev degree gives spectral support strictly below the
            # cutoff. Use either a Gram residual, its derivative, or a strip.
            if twice_cutoff <= 0:
                return projection[0][-1][column]
            frequency = arb(twice_cutoff) / 2
            k = int((frequency / max_head).lower().floor().unique_fmpz())
            if not k * max_head < frequency:
                k -= 1
            if k >= 422:
                return arb(0)
            candidates = []
            for derivative, profile in enumerate(projection):
                degree = min(112, k - derivative)
                degree = 2 * (degree // 2) if degree >= 0 else -1
                candidates.append(
                    (profile[degree][column] / frequency ** (2 * derivative)).upper()
                )
            for sigma, tails in strips:
                norm = (-sigma * frequency).exp() * tails[column][k + 1]
                candidates.append((2 * norm**2).upper())
            return min(candidates)

        groups = sector_bins(rest, SOURCE_CUT, OUTER_CUT, 8)[:3]
        middle = defaultdict(lambda: arb(0))
        bands = [arb(0)] * (len(CUTS) - 1)
        for g, a in rest:
            if g < SOURCE_CUT:
                continue
            if g < OUTER_CUT:
                lo = int((2 * g).lower().floor().unique_fmpz())
                hi = int((2 * g).upper().ceil().unique_fmpz())
                require(
                    hi == lo + 1 and hi <= 2 * OUTER_CUT,
                    "ambiguous middle half-unit bin",
                )
                middle[lo, hi] += a * a / 4
            else:
                i = bisect_right(CUTS, float(g)) - 1
                require(
                    0 <= i < len(bands) and CUTS[i] < g < CUTS[i + 1],
                    "ambiguous high band",
                )
                bands[i] += a * a / 2
        energies = []
        for cut in CUTS:
            q = arb(0)
            for j, bins in enumerate(groups):
                for (lo, hi), mass in bins.items():
                    require(hi < cut, "small-pair shift crosses cutoff")
                    q += (
                        mass
                        * (
                            energy_above(2 * (cut - hi), j)
                            + energy_above(2 * (cut + lo), j)
                        )
                        / 2
                    )
            cb = sum(
                (
                    mass
                    * (energy_above(2 * cut - hi, 3) + energy_above(2 * cut + lo, 3))
                    for (lo, hi), mass in middle.items()
                ),
                arb(0),
            )
            energies.append(limits(q + 4 * cb)[1])
        curvature = limits(reflected(columns[3], head, OUTER_CUT))[1]
        variance_bands = [limits(v)[1] for v in bands] + [Fraction(far_variance)]
        return (
            band_price(energies, variance_bands),
            curvature,
            sum(variance_bands),
            len(CUTS),
        )
