# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy>=1.26,<3"]
# ///
"""Recheck the signed boxes and zero counts to height 80,000 for D=-23."""

import argparse
import hashlib
import json
from decimal import Decimal
from math import comb, factorial, isqrt
from pathlib import Path
from zipfile import ZipFile

from flint import acb, arb, ctx, fmpz

import zero_provenance_height as engine


HERE = Path(__file__).resolve().parent
ENGINE_HASH = "04b06bf25c1faa557c2a507d79226bca9d5ab25ed6bd27ade2b58d0c5d834d9a"
TABLES = {
    "chi": (147536, "bc5b5a0769e79cac162c51e24784c917365dbe518ba49763ec5b1f7969b2b124"),
    "f": (255148, "cc96ef80d543c04e1ead57433436943b120458ad4377ec5949fa57f2561f0a67"),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_centers():
    centers = {}
    radius = Decimal("4.1e-9")
    with ZipFile(HERE / "strong23_zeros.zip") as packet:
        for family, (count, digest) in TABLES.items():
            raw = packet.read(f"certified23-{family}-80000.json")
            require(hashlib.sha256(raw).hexdigest() == digest, "wrong zero table")
            record = json.loads(raw, parse_float=Decimal)
            roots = record["positive_zeros"]
            require((record["discriminant"], record["family"], record["height"],
                     record["radius"], record["winding"], len(roots))
                    == (-23, family, 80000, radius, count, count), "wrong table metadata")
            require(all(a < b for a, b in zip(roots, roots[1:])), "unordered centers")
            centers[family] = roots
    combined = sorted(centers["chi"] + centers["f"])
    require(combined[0] > radius and combined[-1] + radius < 80000,
            "box crosses the contour boundary")
    require(all(b-a > 2*radius for a, b in zip(combined, combined[1:])),
            "overlapping boxes")
    return centers


def real_samples(values, size, first, last, pieces=16):
    """Compute the real Fourier samples indexed by first <= j < last in smaller DFTs."""
    block = size // pieces
    require(block * pieces == size and last - first <= size, "DFT dimensions")
    samples = [None] * (last - first)
    for residue in range(pieces):
        folded = [acb(0) for _ in range(block)]
        folded[0] = values[0].real
        step = acb(0, 2*arb.pi()*residue/size).exp()
        rotation = acb(1)
        for j in range(1, len(values)):
            rotation *= step
            term = rotation * values[j]
            folded[j % block] += term.conjugate()
            folded[-j % block] += term
        transformed = acb.dft(folded)
        for j in range(first + (residue-first) % pieces, last, pieces):
            samples[j-first] = transformed[((j-residue)//pieces) % block].real
        del transformed, folded
    return samples


def check_coefficients(family):
    """Compare every coefficient used at height 80,000 by two exact formulas."""
    cosine = (arb(1)/640).sin()
    factor = arb.pi()/23 if family == "chi" else 2*arb.pi()/arb(23).sqrt()
    limit = int((230/(factor*cosine)).ceil().unique_fmpz()) + 2
    if family == "chi":
        # (-23/2) = 1, so the Kronecker symbol reduces to the odd part.
        for n in range(1, isqrt(limit)+1):
            odd = n
            while odd % 2 == 0:
                odd //= 2
            symbol = fmpz(-23).jacobi(odd)
            expected = 0 if n % 23 == 0 else (1 if pow(n, 11, 23) == 1 else -1)
            require(symbol == expected, "quadratic theta coefficient")
        return
    # Euler's pentagonal identity for q E(q) E(q^23).
    terms = [(0, 1)]
    for m in range(1, isqrt(limit)+1):
        sign = -1 if m % 2 else 1
        for index in (m*(3*m-1)//2, m*(3*m+1)//2):
            if index < limit:
                terms.append((index, sign))
    coefficients = [0] * (limit+1)
    for i, u in terms:
        for j, v in terms:
            n = 1+i+23*j
            if n > limit:
                break
            coefficients[n] += u*v
    require(coefficients == engine.theta_coefficients(23, limit), "weight-one theta coefficients")


def verify_signs(centers, values, k, quadrature_error):
    size, order = engine.SIZE, engine.ORDER
    dt = 2*arb.pi()*engine.H/(size*k)
    mid = order//2-1
    stop = int((arb(engine.T)/dt).upper().ceil().unique_fmpz()) + order + 1
    table = real_samples(values, size, -mid, stop)
    norm = abs(values[0]) + 2*sum(abs(v) for v in values[1:])
    require(norm < 10**6, "interpolant norm bound")
    interpolation_error = (10**6 * (engine.WIDTH*k*dt)**order
                           * factorial(order//2+1)**2 / factorial(order))
    error_ball = arb(0, ((order//2+1)**2 * quadrature_error + interpolation_error).upper())
    coefficients = [(-1)**j * comb(order-1, j) for j in range(order)]
    inner = arb("4e-9")
    for center in centers:
        t = arb(str(center))
        cell = int(float(t/dt))  # Both evaluation points are checked rigorously below.
        values_in_cell = table[cell:cell+order]
        require(len(values_in_cell) == order, "FFT sample range")

        def value_at(point):
            x = point/dt - (cell-mid)
            require(mid-1 < x and x < mid+2, "interpolation point outside central cells")
            weights = [c/(x-j) for j, c in enumerate(coefficients)]
            return sum(w*v for w, v in zip(weights, values_in_cell)) / sum(weights) + error_ball

        require(value_at(t-inner) * value_at(t+inner) < 0, f"uncertified sign at {center}")


def verify(family, centers, height):
    ctx.prec = 300
    engine.T = height
    if height == 14:
        engine.H, engine.STRIP, engine.SIZE = 192, 8, 2**15
        engine.PHI = arb(1)
    else:
        engine.H, engine.STRIP, engine.SIZE = 52000, 1280, 2**23
        engine.PHI = arb.pi()/2 - arb(1)/640
    engine.ROT = acb(0, engine.PHI).exp()
    require(all(abs(t-height) > Decimal("4.1e-9") for t in centers),
            "finite-height boundary intersects a box")
    centers = [t for t in centers if t < height]
    require(hashlib.sha256(Path(engine.__file__).read_bytes()).hexdigest() == ENGINE_HASH,
            "wrong theta/contour engine")
    check_coefficients(family)
    print(f"D=-23 {family}: computing the theta integrals", flush=True)
    values, k, error, contour_error = engine.setup(23, family)
    print(f"D=-23 {family}: checking {len(centers)} endpoint pairs", flush=True)
    verify_signs(centers, values, k, error)
    count = engine.horizontal_count(23, family, values, k, contour_error)
    require(count == len(centers), "contour count differs from number of sign changes")
    print(f"D=-23 {family}, T={height}: {count} enclosed sign changes, "
          f"{count} zeros by the argument principle", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family", choices=("chi", "f"), help="run only one of the two series")
    parser.add_argument("--height", type=int, choices=(14, 80000), default=80000,
                        help="use 14 for a quick check (default: 80000)")
    args = parser.parse_args()
    if not __debug__:
        parser.error("the theta engine requires Python assertions")
    tables = read_centers()
    for name in (args.family,) if args.family else TABLES:
        verify(name, tables[name], args.height)
