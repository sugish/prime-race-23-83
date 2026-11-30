# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26,<3", "python-flint==0.9.0"]
# ///
"""Check the high-zero variance for the 87-cell upper bound; see strong23_tail.md."""

import argparse
import json
import sys
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx

from selected_raw import stage
from strong23_zeros import read_centers, require


T = 10000
AMPLITUDES = dict(zip(range(2, 21, 2), map(F, (
    "23/100000", "7/6250", "127/50000", "93/20000", "139/20000",
    "127/12500", "283/20000", "443/25000", "1343/50000", "45781/50000",
)), strict=True))
MASS = (F(20399071499369, 25000000000000000), F(20399071499631, 25000000000000000))
MOMENT_CAP = F(895546120607166047373, 10**24)
PRIME_CAP = F(61847944805641093888767240757609264454059003570083592545637956251263,
              131250000000000000000000000000000000000000000000000000000000000000000000)
RAW_CAP = F(143705224815972561, 10**21)
PAIR_FLOOR = F(2287720942210046047345630507, 45000000000000000000000000000000)
VARIANCE_CAP = F(371467926623, 4000000000000000)


def ball(q):
    q = F(q)
    return arb(q.numerator) / q.denominator


def band_coefficients():
    coeff = {}
    for a, x in AMPLITUDES.items():
        for b, y in AMPLITUDES.items():
            for n, sign in ((a+b, 1), (abs(a-b), -1)):
                if n:
                    k = n // 2
                    coeff[k] = coeff.get(k, F(0)) + sign * x*y*F(n*n, 4*a*b)
    require(sum(AMPLITUDES.values()) == sum(coeff.values()) == 1, "kernel normalization")
    check = sum(2*x*y/max(a, b) for a, x in AMPLITUDES.items() for b, y in AMPLITUDES.items())
    require(check == sum(2*c/b for b, c in coeff.items()), "kernel integral")
    return coeff


def conductor():
    return (arb(23)/arb.pi()).log()/2 + 2*(arb(23).sqrt()/(2*arb.pi())).log()


def check_moments(work):
    stage(work, 23)
    sys.path.insert(0, str(work / "race-three-tail"))
    from transform import completed_data, prime_powers

    head_mass = arb(0)
    low = []
    for family, m in (("chi", 1), ("f", 2)):
        coarse = json.loads((work/"race-three-high"/f"certified23-{family}-{T}.json").read_bytes(),
                            parse_float=Decimal)
        fine = json.loads((work/"race-three-lower"/f"roots23-{family}-2400-p105.json").read_bytes())
        radius = ball(F(coarse["radius"]) + F(2, 10**13))
        squares = []
        for i, center in enumerate(coarse["positive_zeros"]):
            z = ball(center) + arb(0, radius.upper())
            require(z < T or z > T, "box meets height cutoff")
            if z > T:
                continue
            if i < len(fine["ticks"]):
                refined = ball(F(fine["ticks"][i], fine["scale"])) + arb(
                    0, ball(F(fine["radius"], fine["scale"])).upper())
                require(z.contains(refined), "head refinement escapes box")
                z = refined
            squares.append(z*z)
            head_mass += m / (4+z*z)
        low.append((m, squares))
    require([len(r) for _, r in low] == [15132, 25275], "10000 head counts")
    mass = completed_data(23)[1]/2 - head_mass
    require(ball(MASS[0]) < mass and mass < ball(MASS[1]), "tail mass")

    terms = [(arb(n).log(), tr*arb(p).log()) for n, p, tr in prime_powers(23, 128)]
    log128 = arb(128).log()
    logq = conductor()
    step = arb(2).log()/32
    intervals = 40*32
    integral = arb(0)
    for j in range(intervals+1):
        s = 8*(j*step).exp()
        square = s*s
        if s > 128:
            euler = arb(0, "1e-37")
        else:
            sigma = s+arb(1)/2
            rest = 5*((1-sigma)*log128).exp()*(log128/(sigma-1)+1/(sigma-1)**2)
            euler = -sum(v*(-sigma*l).exp() for l, v in terms) + arb(0, rest.upper())
        arch = logq + ((s+arb(3)/2)/2).digamma()/2 + 2*(s+arb(1)/2).digamma()
        spectral = (arch+euler)/(2*s) - sum(m*sum(1/(square+q) for q in part) for m, part in low)
        h = (square*spectral-4*mass)/(square-4)
        require(h > 0 and h < mass, "Stieltjes transform")
        weight = 1 if j in (0, intervals) else (4 if j%2 else 2)
        integral += weight*h
    simpson = intervals*step**5*8*mass/180
    last = arb(8*2**40)
    rest = arb("1.001")*(logq+arb("1e-37")+arb(5)/2*(last.log()+1+2/last))/(2*last)
    upper = integral*step/3 + simpson + rest - mass*arb(T//8).log()
    require(upper < ball(MOMENT_CAP), "tail log moment")
    print(f"M in {MASS}; J <= {MOMENT_CAP}", flush=True)


GRID, SUB, LIMIT = 4096, 1024, 450
Q, WEIGHT, KERNEL = 2**36, 10**14, 10**17


def pair_histogram():
    rows = []
    counts = []
    for family, roots in read_centers().items():
        multiplicity = {"chi": 1, "f": 2}[family]
        radius = F("4.1e-9") + F(2, 10**13)
        start = len(rows)
        for center in roots:
            t = F(center)
            if not T < t-radius < t+radius < 80000:
                continue
            left, right = ((t-radius)*Q).__floor__(), ((t+radius)*Q).__ceil__()
            w = WEIGHT*Q**2 // (4*Q**2+right**2)
            rows.append(((left+right)//2, left, right, multiplicity, w))
        counts.append(len(rows)-start)
    require(sorted(counts) == [132404, 229873], "80000 shell counts")
    centers, left, right, m, weight = np.array(sorted(rows), dtype=np.int64).T.copy()
    radius = max(int((centers-left).max()), int((right-centers).max()))
    require(2*radius < Q and np.all(left[1:] > right[:-1]), "dyadic shell boxes")
    sums = np.zeros(LIMIT*GRID, dtype=np.int64)
    offsets = np.zeros_like(sums)
    max_weight = int(weight.max())
    count = 0
    width = Q//GRID
    for lag in range(1, len(centers)):
        delta = centers[lag:] - centers[:-lag]
        selected = delta < LIMIT*Q
        if not selected.any():
            break
        distance = delta[selected]
        idx = distance//width
        sub = (distance % width)//(width//SUB)
        weights = (weight[lag:][selected]+weight[:-lag][selected])*m[lag:][selected]*m[:-lag][selected]
        count += len(idx)
        require(count*8*max_weight*SUB < 2**63, "integer accumulation overflow")
        np.add.at(sums, idx, weights)
        np.add.at(offsets, idx, weights*sub)
    require(count == 843074428, "positive off-diagonal pair count")
    print(f"{count} unordered disjoint pairs", flush=True)
    return sums, offsets, radius


def derivatives(lo):
    size = first = second = F(0)
    for b, w in AMPLITUDES.items():
        s, d, dd = F(1), F(b, 4), F(b*b, 12)
        if lo > 0:
            t = F(lo)
            s = min(s, 2/(b*t))
            d = min(d, 1/t + 2/(b*t*t))
            dd = min(dd, b/(2*t) + 2/t**2 + 4/(b*t**3))
        size += w*s
        first += w*d
        second += w*dd
    return ball(2*size*first), ball(2*(first*first+size*second))


def check_pairs():
    sums, offsets, radius = pair_histogram()
    coeff = [ball(x/b) for b, x in AMPLITUDES.items()]
    change = ball(F(2*radius, Q) + F(1, 2*GRID*SUB))
    total = 0
    for strip in range(LIMIT):
        d1, d2 = derivatives(max(0, strip-1))
        error = d1*change + d2/(8*GRID*GRID)
        for j in range(strip*GRID, (strip+1)*GRID):
            w = int(sums[j])
            if not w:
                continue
            t = arb(2*(j*SUB*w+int(offsets[j]))+w)/(2*GRID*SUB*w)
            sn, co = t.sin_cos()
            prev = value = arb(0)
            for c in coeff:
                value += c*sn
                prev, sn = sn, 2*co*sn-prev
            lower = ((2*value/t)**2-error).lower()
            total += w*max(0, int((KERNEL*lower).floor().unique_fmpz()))
    gain = F(total, 18*WEIGHT*KERNEL)
    require(gain >= PAIR_FLOOR, "off-diagonal gain")
    print(f"pair lower = {gain}", flush=True)


def combine():
    coeff = band_coefficients()
    k = sum(2*c/b for b, c in coeff.items())
    # Uniform error per digamma factor after the 40-step recurrence, Binet
    # bound and one integration by parts against the triangular transform.
    gamma_error = (F(1, 12*40**2) + F(41**2+41, 2*5000**2)
                   + F(40*(3+2*39), 4*5000**2) + F(1, T))
    require(F(5, 2)*gamma_error < F(1, 1600), "gamma approximation")
    arch = (conductor()+arb(5)/2*arb(T).log()-arb(2).log()/2)*ball(MASS[1])+ball(F(5, 2)*MOMENT_CAP)
    error = MASS[1]*sum(2*abs(c)/b for b, c in coeff.items())/1600
    conversion = F(4*T*T+16, 18*(4*T*T+1))
    raw = ball(conversion)*(ball(k)*arch+ball(PRIME_CAP+error))
    require(raw < ball(RAW_CAP), "raw upper endpoint")
    cap = RAW_CAP-PAIR_FLOOR
    require(0 < cap < VARIANCE_CAP, "far-tail variance")
    print(f"raw <= {RAW_CAP}\nraw minus pairs <= {cap}\nendpoint allowance = {VARIANCE_CAP}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", nargs="?", choices=("all", "moments", "receipts", "pairs", "combine"), default="all")
    part = parser.parse_args().part
    ctx.prec = 140
    if part in ("all", "moments"):
        with TemporaryDirectory(prefix="race-23-moment-") as folder:
            check_moments(Path(folder))
    if part in ("all", "receipts"):
        from strong23_tail_receipts import check_receipts
        check_receipts()
    if part in ("all", "pairs"):
        check_pairs()
    if part in ("all", "combine"):
        combine()
