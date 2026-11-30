"""High-frequency norm of the degree-1010 D=-23 witness through height 10,000.

The H=1014, four-external-term exclusion is an input. The polynomial is
reconstructed directly from its witness cells. No archived projection norm
or auxiliary model occurs in this calculation.
"""

from fractions import Fraction
from functools import cache

from flint import arb, ctx
from selected_projection_math import differentiated, phi, physical, profiles, sector_bins
from selected_quartic import limits, require


def linear_projection(head, rest, shape):
    """Return an outward rational bound on the norm of Q at |frequency| > 10,000."""
    cutoff, degree, retained = 10000, 1010, 422
    require(shape["degree"] == degree and shape["height"] == cutoff
            and len(shape["sets"]) == degree + 2, "strong upper witness")
    require(len(head) == 80 and len(rest) == 40327
            and all(0 < g < cutoff and a > 0 for g, a in head + rest),
            "strong upper finite population")
    with ctx.workprec(2600):
        amplitude = sum(a for _, a in head)
        variance = sum(a*a/2 for _, a in rest)
        full = physical(shape["sets"], degree, Fraction(1, 2), amplitude, variance)[:3]
        columns = [p[:retained+1] for p in full]
        # With Z the normalized head and U the external cosine sum, the
        # columns multiply 1, U and U^2 - E(U^2), respectively. |T_j(Z)|<=1.
        radius = sum(a for _, a in rest)
        factors = (1, radius, radius**2 + variance)
        remainder = sum(c*sum(abs(v) for v in p[retained+1:])
                        for c, p in zip(factors, full, strict=True))
        moments, derivative_moments = phi(head, 2*retained)
        ordinary = profiles(columns, moments, 112, 2)
        derivative = profiles([differentiated(p) for p in columns], derivative_moments, 112, 2)
        max_height = max(g.upper() for g, _ in head)

    with ctx.workprec(220):
        strips = []
        for numerator in (2, 5, 11, 20, 38, 65, 110, 180, 300, 480):
            sigma = arb(numerator)/10000
            vertical = sum(a*(sigma*g).sinh()**2 for g, a in head)
            # The complexified Z lies in the ellipse of parameter eta.
            # Its support function in direction alpha is bounded by the
            # weighted mean of sqrt(cos(alpha)^2 + sinh(sigma*g)^2);
            # concavity of sqrt bounds this by the support of that ellipse.
            eta = (vertical/amplitude).sqrt().asinh()
            weights = [(j*eta).cosh() for j in range(retained+1)]
            tails = []
            for p in columns:
                tail = [arb(0)]*(retained+2)
                for j in reversed(range(retained+1)):
                    tail[j] = tail[j+1] + abs(p[j])*weights[j]
                tails.append(tail)
            strips.append((sigma, tails))

        @cache
        def energy(t, field):
            """Two-sided energy of the retained head field beyond the cutoff t."""
            if t <= 0:
                return ordinary[-1][field]
            k = int((arb(t)/max_height).lower().floor().unique_fmpz())
            if not k*max_height < t:
                k -= 1
            if k >= retained:
                return arb(0)
            estimates = []
            for order, bounds in enumerate((ordinary, derivative)):
                # A polynomial in Z of degree k has frequency support <=k*h.
                # The derivative trial is p(Z) Z', which costs one head wave.
                trial = min(max(bounds), k-order)
                trial = trial-trial%2 if trial >= 0 else -1
                estimates.append((bounds[trial][field] / arb(t)**(2*order)).upper())
            for sigma, tails in strips:
                # Shift to the boundary of the strip on each half-axis and
                # apply Parseval. Terms of degree <=k disappear on projection.
                estimates.append((2*((-sigma*t).exp()*tails[field][k+1])**2).upper())
            return min(estimates)

        # The external signatures occurring in the square have l1 norm <=4.
        # H=1014 covers all head products here (degree at most 844).
        total = arb(0)
        for j, bins in enumerate(sector_bins(rest, cutoff, cutoff, 8)[:3]):
            for (lo, hi), mass in bins.items():
                require(0 <= lo <= hi <= 2*cutoff, "strong upper shift bin")
                # If the shift can cross the cutoff, both translated half-lines
                # can already see low head frequencies. Charge the whole field.
                if hi > cutoff:
                    e = energy(0, j)
                else:
                    # For a real head field the positive and negative spectral
                    # tails carry equal mass. True nonzero shifts are strictly
                    # inside their upper bin endpoint, including hi == cutoff.
                    e = (energy(cutoff-hi, j) + energy(cutoff+lo, j))/2
                total += mass.upper()*e
        return limits(total.sqrt() + remainder, 25)[1]
