# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Reintegrate the 87-cell degree-1010 upper witness for the strict -23 race.

Run uv run replay/strong23.py from the repository root. The calculation takes
the 450-digit zero enclosures, their multiplicities, the H=1014 and H=1016
relation exclusions and the stated far-variance cap as inputs. It constructs
both projection charges from the physical waves. The strong23-transfer note
explains how GRH for the two functions turns these inputs into a density bound.
"""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from itertools import pairwise
from math import comb
from pathlib import Path
from zipfile import ZipFile

from flint import arb, ctx

from selected_quartic import ball, cheb_basis, envelope, limits, quantized, require, windows
from selected_relations import INPUTS
from strong23_strips import POW as POWERS, pointwise


HERE = Path(__file__).resolve().parent
HIGH_INPUTS = (
    ("roots23-chi-5000-10000-p450.json", 1,
     "ad4702112bac74b235902da101737eda543d737ca34abd7cf15329594d28f432"),
    ("roots23-f-5000-10000-p450.json", 2,
     "87b1259864ad8231c70f3bb29e014fef63cee7d3bd9141d0d410f2482e9a7acd"),
)
DEGREE = 1010


def inputs():
    """Read the two families of disjoint certified intervals and order the physical waves."""
    ticks = []
    scale = 10**450
    for file, members in [("selected-finite-data.zip", INPUTS[23]),
                          ("relations_high23_data.zip", HIGH_INPUTS)]:
        with ZipFile(HERE / file) as archive:
            for member, mass, digest in members:
                data = archive.read(member)
                require(hashlib.sha256(data).hexdigest() == digest, member)
                record = json.loads(data)
                require(record["scale"] == scale and record["radius"] == 1, member)
                ticks.extend((t, mass) for t in record["ticks"])
    levels = sorted(t for t, mass in ticks)
    require(len(levels) == 40407 and 1 < levels[0] and levels[-1]+1 < 10000*scale
            and all(b-a > 2 for a, b in pairwise(levels)), "zero population")
    ticks.sort(key=lambda pair: (4//pair[1]**2)*(scale**2 + 4*pair[0]**2))
    waves = []
    for tick, mass in ticks:
        g = arb(tick, 1) / scale
        a = mass / (3 * (arb(1)/4 + g*g).sqrt())
        waves.append((g, a))
    require(all(a > b for (_, a), (_, b) in pairwise(waves)), "amplitude ordering")
    return waves


def polynomials():
    file = HERE / "strong23-data.zip"
    require(hashlib.sha256(file.read_bytes()).hexdigest() ==
            "75367fbd52c97101090d74d10aa95cab1990697b3206ce9295254d992f065b97", "polynomials")
    with ZipFile(file) as archive:
        shape = json.loads(archive.read("bw20first-a.json"))
        rows = json.loads(archive.read("cells.json"))
    cells = {i: (coef, Q(slack)) for i, coef, slack in rows}
    require(len(cells) == len(rows) == 87 and len(shape["sets"]) == DEGREE+2
            and shape["degree"] == DEGREE and shape["height"] == 10000, "shape")
    require(all(isinstance(i, int) and 0 <= i < len(shape["sets"]) and shape["sets"][i]
                and len(coefs) == len(POWERS) and all(isinstance(x, int) for x in coefs)
                and slack >= 0 for i, (coefs, slack) in cells.items()), "sextic cells")
    return shape, cells


def strip_domain(waves):
    def radius(group):
        return limits(sum(a for _, a in group), 3)[1]

    full, inner, outer = radius(waves), radius(waves[:1380]), radius(waves[1380:])
    drift = Q(1, 2)
    return [drift-full, drift+full, drift-inner, drift+inner, outer]


def cosine_moments(group, degree):
    """Moments of an independent sum of cosines using their exact even moments."""
    m = [arb(0) for _ in range(degree+1)]
    m[0] = arb(1)
    for _, a in group:
        var, fourth = a*a/2, 3*a**4/8
        if degree == 6:
            m[6] += 15*m[4]*var + 15*m[2]*fourth + 5*a**6/16
        m[4] += 6*m[2]*var + fourth
        m[2] += var
    return m


def window_moments(waves):
    # E_k = E[T_k(S/A)] where S is the 80-wave head and A its total amplitude.
    # The Chebyshev product identity gives T_k(S/A)*S^j using only E_{|k+j-2h|}.
    with ctx.workprec(3000):
        amp, basis = cheb_basis(waves[:80], DEGREE+10)
        expected = basis[0]
    inner = cosine_moments(waves[80:1380], 6)
    outer = cosine_moments(waves[1380:], 4)
    shifted = [sum(comb(j, i)*inner[i]/2**(j-i) for i in range(j+1)) for j in range(7)]
    modes = [[(amp/2)**j * sum(comb(j, h)*expected[abs(k+j-2*h)] for h in range(j+1))
              for k in range(DEGREE+1)] for j in range(7)]
    head = windows(modes, DEGREE)
    # raw[j][i] = E[W_i(S/A) Z^j], Z = 1/2 + S + the 1300 inner waves.
    raw = [[sum(comb(j, h)*shifted[j-h]*head[h][i] for h in range(j+1))
            for i in range(DEGREE+2)] for j in range(7)]
    return raw, outer


def integrate(waves, shape, cells, domain):
    raw, outer = window_moments(waves)
    gross, ticks, nodes = arb(0), 0, 0
    for i, row in enumerate(shape["sets"]):
        if row is None:
            continue
        p, q = (list(map(quantized, v)) for v in row[:2])
        cap, c, s = map(quantized, row[2:5])
        require(len(p) == 5 and len(q) == 3 and cap > 0 and s > 0, "quartic cell")
        repair, count = envelope(p, q, cap, c, s, domain[:2], Q(1, 10**13))
        nodes += count
        center, scale = ball(c), ball(s)
        degree = 6 if i in cells else 4
        centered = [sum(comb(k, h)*(-center)**(k-h)*raw[h][i] for h in range(k+1))
                    for k in range(degree+1)]

        def moment(x, z):
            # X=Z+V. V consists of the 39027 outer waves, with mixed
            # moments factored only in the spectral degrees covered by the scans.
            return sum(comb(x, b)*outer[b]*centered[x+z-b] for b in range(x+1)) / scale**(x+z)

        quartic = sum(ball(pk)*moment(k, 0) for k, pk in enumerate(p))
        gross += quartic - ball(repair)*raw[0][i]
        if i in cells:
            coefficients, slack = cells[i]
            sextic = sum(arb(a)/10**12*moment(x, z)
                         for a, (x, z) in zip(coefficients, POWERS))
            gain = sextic - ball(slack)*raw[0][i] - quartic
            tick = int((gain*10**24).lower().floor().unique_fmpz())
            require(tick > 0, f"nonpositive gain in cell {i}")
            ticks += tick
    return limits(gross, 32)[0], Q(ticks, 10**24), nodes


def strips(shape, cells, domain):
    counts = [pointwise(shape["sets"][i], co, slack, domain) for i, (co, slack) in cells.items()]
    return sum(n for n, depth in counts), max(depth for n, depth in counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part", choices=("strips", "moments", "endpoint", "all"), default="all")
    part = parser.parse_args().part
    ctx.prec = 3000
    waves = inputs()
    shape, cells = polynomials()
    ctx.prec = 440
    domain = strip_domain(waves)
    if part in ("strips", "all"):
        nodes, depth = strips(shape, cells, domain)
        require((nodes, depth) == (205121, 44), "strip subdivision regression")
        print(f"87 sextic cells, {nodes} boxes, maximum depth {depth}", flush=True)
    if part == "strips":
        return
    quartic, gain, nodes = integrate(waves, shape, cells, domain)
    require(gain == Q(343678085622906767744, 10**24), "sextic integral regression")
    print(f"quartic lower {quartic}, {nodes} Bernstein nodes", flush=True)
    print(f"87-cell lower gain {gain} in probability", flush=True)
    if part == "moments":
        return
    from strong23_curvature import curvature_upper
    from strong23_projection import linear_projection

    q = linear_projection(waves[:80], waves[80:], shape)
    k = curvature_upper(waves[:80], shape)
    variance = Q(371467926623, 4000000000000000)
    root_variance = limits(ball(variance).sqrt(), 48)[1]
    percent = 100 * (1 - quartic - gain + q*root_variance + k*variance)
    require(percent < Q("3.80474830"), "strong upper endpoint")
    print(f"projection norm <= {q}, curvature <= {k}, variance input {variance}")
    # Strictly round up even if the rational happens to lie on the output grid.
    ticks = percent * 10**12
    rounded = ticks.numerator // ticks.denominator + 1
    print(f"strict -23 upper < {rounded // 10**12}.{rounded % 10**12:012d}%")


if __name__ == "__main__":
    main()
