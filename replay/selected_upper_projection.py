"""D = -23 projection at height 10,000 for the selected B17 witness.

This is the projection-only calculation of the archived fixed603_detail.py.
The squared norm of the high-frequency part of Q - 2 C B is at most
E_Q + 4 E_CB by the finite mixed-frequency exclusions for this witness.
The second bound K gives the charge K times the far-tail variance.
"""

from fractions import Fraction
from functools import cache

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


def upper_projection(head, rest, base):
    """Return outward rational upper bounds for E_Q + 4 E_CB and K."""
    finite, outer, degree = 5000, 10000, 420
    require(
        len(head) == 80 and len(base["sets"]) == degree + 2, "upper projection geometry"
    )
    require(all(0 < g < finite and a > 0 for g, a in head), "upper head cutoff")
    require(
        all(0 < g < outer and (g < finite or g > finite) and a > 0 for g, a in rest),
        "upper residual cutoff",
    )
    with ctx.workprec(2600):
        total_amplitude = sum(a for _, a in head)
        small_variance = sum(a * a / 2 for g, a in rest if g < finite)
        columns = physical(
            base["sets"], degree, Fraction(1, 2), total_amplitude, small_variance
        )
        max_degree = degree + 2
        measures = phi(head, 2 * max_degree)
        profile = (
            profiles(columns, measures[0], 112, 2),
            profiles([differentiated(col) for col in columns], measures[1], 112, 2),
        )
        max_ordinate = max(g.upper() for g, _ in head)

    with ctx.workprec(210):
        strips = []
        for numerator in (2, 5, 11, 20, 38, 65, 110, 180, 300, 480):
            sigma = arb(numerator) / 10000
            vertical = sum(a * (sigma * g).sinh() ** 2 for g, a in head)
            eta = (vertical / total_amplitude).sqrt().asinh()
            chebyshev_bounds = [(j * eta).cosh() for j in range(max_degree + 1)]
            bounds = []
            for column in columns:
                require(len(column) == max_degree + 1, "physical Chebyshev column")
                tail = [arb(0)] * (max_degree + 2)
                for j in range(max_degree, -1, -1):
                    tail[j] = tail[j + 1] + abs(column[j]) * chebyshev_bounds[j]
                bounds.append(tail)
            strips.append((sigma, bounds))

        @cache
        def energy(quarter, column):
            # Energies decrease with the frequency cutoff. The integer argument
            # is a lower bound for four times that cutoff.
            if quarter <= 0:
                return profile[0][-1][column]
            t = arb(quarter) / 4
            k = int((t / max_ordinate).lower().floor().unique_fmpz())
            if not (k * max_ordinate < t):
                k -= 1
            if k >= max_degree:
                return arb(0)
            candidates = []
            for order, bounds in enumerate(profile):
                trial = min(max(bounds), k - order)
                trial = trial - trial % 2 if trial >= 0 else -1
                candidates.append((bounds[trial][column] / t ** (2 * order)).upper())
            for sigma, bounds in strips:
                candidates.append(
                    (2 * ((-sigma * t).exp() * bounds[column][k + 1]) ** 2).upper()
                )
            return min(candidates)

        # All true shifts from two small waves are strictly below 2*finite.
        # A rounded bin ending at outer includes the possible zero-frequency atom.
        q_energy = arb(0)
        for column, bins in enumerate(sector_bins(rest, finite, outer, 8)[:3]):
            for (lo, hi), mass in bins.items():
                require(0 <= lo <= hi <= outer, "upper sector shift")
                left = energy(4 * (outer - hi), column)
                right = energy(4 * (outer + lo), column)
                q_energy += mass * (left + right) / 2

        cb_energy = arb(0)
        for g, a in rest:
            if g > finite:
                left = int((4 * (outer - g)).lower().floor().unique_fmpz())
                right = int((4 * (outer + g)).lower().floor().unique_fmpz())
                cb_energy += a * a * (energy(left, 3) + energy(right, 3)) / 4
        squared_norm = limits(q_energy + 4 * cb_energy)[1]
        curvature = limits(reflected(columns[3], head, outer))[1]
    return squared_norm, curvature
