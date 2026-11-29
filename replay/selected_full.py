# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Recompute both B17 endpoints without importing an archived projection charge.

The checked inputs are the zero enclosures and winding counts, the selected
degree-420 and degree-840 polynomials, finite nonresonance, and the two B17
far-variance caps. See selected-scope.md for the scope of the checks on those
inputs. This calculation proves a separation at 4.0865 percent.
"""

import json
from fractions import Fraction as Q
from zipfile import ZipFile

from flint import acb, arb, ctx
from selected_finite import HERE, integrate, physical_waves, read_inputs, residual_bands
from selected_lower_projection import lower_projection, sqrt_up
from selected_quartic import ball, limits, quantized, require
from selected_upper_projection import upper_projection


def field_modes(rows):
    """Cosine coefficients of the three Q fields in physical x and the cap C."""
    degree = len(rows) - 2
    length = 2 * degree + 3
    grid = [[acb(0)] * length for _ in range(4)]
    for j, row in enumerate(rows):
        if row is None:
            continue
        q0, q1, q2 = map(quantized, row[1])
        cap, center, scale = map(quantized, row[2:5])
        require(scale > 0 and cap >= 0, "field scale and nonnegative curvature cap")
        offset = center / scale
        fields = (
            q0 - q1 * offset + q2 * offset**2,
            (q1 - 2 * q2 * offset) / scale,
            q2 / scale**2,
            cap,
        )
        for column, value in zip(grid, fields, strict=True):
            column[j] = column[-j] = acb(ball(value))
    theta = arb.pi() / (degree + 2)
    sines = [((j + 1) * theta).sin() for j in range(degree + 1)]
    weights = [
        sum(x * y for x, y in zip(sines, sines[k:])) * 2 / (degree + 2)
        for k in range(degree + 1)
    ]
    columns = []
    for column in grid:
        spectrum = acb.dft(column)
        columns.append(
            [
                spectrum[k].real * (2 if k else 1) * weight / length
                for k, weight in enumerate(weights)
            ]
        )
    return columns


def residual_cost(disc, head, small, height, outer, base, fine, variance):
    """Charge the lift in Q and C against the middle and far waves."""
    coarse, lifted = field_modes(base["sets"]), field_modes(fine["sets"])
    max_head = max(g.upper() for g, _ in head)
    norms = []
    constant = int(disc == 23)
    for j, (before, after) in enumerate(zip(coarse, lifted, strict=True)):
        norm = arb(0)
        for k, value in enumerate(after):
            if j < 3 and k + j <= 842 and k * max_head + j * height < outer:
                # Finite mixed exclusions kill the middle product and its
                # frequency support lies strictly below the far band.
                continue
            previous = before[k] if k < len(before) else 0
            norm += abs(value - previous - (constant if k == 0 and j == 3 else 0))
        norms.append(limits(norm, 31)[1])
    radius = sum(a for _, a in head) + sum(small)
    drift = Q(1 if disc == 23 else -1, 2)
    domain = (limits(ball(drift) - radius, 3)[0], limits(ball(drift) + radius, 3)[1])
    xmax = max(map(abs, domain))
    linear = sum(norm * xmax**j for j, norm in enumerate(norms[:3]))
    return constant * variance, linear * sqrt_up(variance) + norms[3] * variance


def decimal_bound(q, digits, upper):
    scale = 10**digits
    integer = (
        -((-q.numerator * scale) // q.denominator)
        if upper
        else (q.numerator * scale // q.denominator)
    )
    require(integer >= 0, "percentage sign")
    return f"{integer // scale}.{integer % scale:0{digits}d}"


def main():
    selected = json.loads((HERE.parent / "records" / "selected.json").read_bytes())
    endpoints = []
    with (
        ZipFile(HERE / "selected-finite-data.zip") as packet,
        ZipFile(HERE / "bulk-data.zip") as bulk,
    ):
        for i, (disc, height, outer, count) in enumerate(
            ((23, 5000, 10000, 80), (83, 1500, 5000, 120))
        ):
            # read_inputs authenticates the archived file hashes. Its witness
            # fee fields do not enter any mathematical calculation here.
            _, fine, base, record, census = read_inputs(disc, selected, packet, bulk)
            require((base["n"], base["T"]) == (count, height), "model identity")
            far_cap = Q(selected["variance_upper"][i])
            require(
                far_cap == (Q(69, 500000) if disc == 23 else Q(77, 500000)), "B17 cap"
            )
            with ctx.workprec(2600):
                head, rest = physical_waves(disc, height, outer, count, record)
                small, middle = residual_bands(rest, height, outer)
                require(
                    census == (height, len(head), len(small), len(middle)),
                    "finite scans",
                )
                gross, diagonal, cells = integrate(
                    disc, head, small, middle, fine, base
                )
                mid_var = limits(sum(a * a / 2 for a in middle))[1]
            with ctx.workprec(245):
                if disc == 23:
                    norm, curvature = upper_projection(head, rest, base)
                    far_var = far_cap
                    linear = sqrt_up(norm * far_var)
                else:
                    linear, curvature, far_var, cuts = lower_projection(
                        head, rest, base, far_cap
                    )
                    require(cuts == 50, "number of outer cutoffs")
                extra, residual = residual_cost(
                    disc, head, small, height, outer, base, fine, mid_var + far_var
                )
                charges = diagonal + linear + curvature * far_var + extra + residual
                value = 100 * (1 - gross + charges if disc == 23 else gross - charges)
                endpoints.append(value)
            print(
                f"D=-{disc}: finite quartic lower = {gross}, Bernstein nodes = {cells}\n"
                f"  middle diagonal upper = {diagonal}\n"
                f"  linear charge <= {decimal_bound(linear, 16, True)}\n"
                f"  curvature charge <= {decimal_bound(curvature * far_var, 16, True)}\n"
                f"  added and residual charges <= {decimal_bound(extra + residual, 16, True)}\n"
                f"  outward percentage bound = {decimal_bound(value, 12, disc == 23)}",
                flush=True,
            )
    separator = Q("4.0865")
    require(endpoints[0] < separator < endpoints[1], "strict density separation")
    print("Verified by exact rational comparison: D=-23 upper < 4.0865% < D=-83 lower.")


if __name__ == "__main__":
    main()
