# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Recheck the signed endpoints of the selected 450-place boxes for D=-23 below 5000.

Run uv run replay/refined_low23.py for direct samples. Add --all for the
full certified theta transform or --family chi / --family f for just one factor.
"""

import argparse
import hashlib
import itertools
import json
from fractions import Fraction
from math import isqrt
from pathlib import Path
from zipfile import ZipFile

from selected_relations import INPUTS, require


HERE = Path(__file__).resolve().parent
SCALE = 10**450
# The parent intervals are the same as for the coarse argument-principle replay.
PARENTS = {
    "chi": (7015, 15132, "271ef8462f452e0468bb1c242dcc403c34d0cce8d96f14aa3bae806e5cfed908"),
    "f": (11534, 25275, "0befb5f8515db24dd6442e91a38e1f9ea02a4e52d5ddaa9256a9a77a27c010dc"),
}
# Historical 450-place grids, using the published maxima for the whole band.
GRID = {
    "chi": dict(precision=1930, H=8400, W=740, L=1250),
    "f": dict(precision=2080, H=9100, W=840, L=1380),
}


def fixed_ticks(family):
    count, coarse_count, coarse_digest = PARENTS[family]
    with ZipFile(HERE / "selected-finite-data.zip") as archive:
        original = archive.read(f"certified23-{family}-10000.json")
        require(hashlib.sha256(original).hexdigest() == coarse_digest, "coarse-box commitment")
        coarse = json.loads(original, parse_float=Fraction)
        centers, radius = coarse["positive_zeros"], coarse["radius"]
        require(len(centers) == coarse_count and radius > 0 and centers[0] > radius
                and centers[-1] + radius < 10000
                and all(y - x > 2*radius for x, y in itertools.pairwise(centers))
                and all(abs(t - 5000) > radius for t in centers), "coarse table")
        ticks = []
        for name, mass, digest in INPUTS[23]:
            if mass != (1 if family == "chi" else 2):
                continue
            raw = archive.read(name)
            require(hashlib.sha256(raw).hexdigest() == digest, name)
            data = json.loads(raw)
            require(data["scale"] == SCALE and data["radius"] == 1, "fine-box convention")
            ticks.extend(data["ticks"])
    low = [c for c in centers if c < 5000]
    require(len(ticks) == len(low) == count, "low zero population")
    for t, c in zip(ticks, low, strict=True):
        require(abs(Fraction(t, SCALE) - c) + Fraction(1, SCALE) < radius,
                "fine box escapes coarse interval")
    return ticks


def check_eta_coefficients():
    """Check the full degree-65536 theta polynomial against the eta product."""
    from refined83_engine import theta_coefficients
    from flint import arb

    limit = 1 << 16
    damping = 2 * arb.pi() / arb(23).sqrt() * (arb(1)/32).sin()
    require(GRID["f"]["L"]/damping + 3 < limit, "theta polynomial exceeds eta check")
    # Euler's pentagonal identity gives each coefficient of
    # q*prod(1-q^n)(1-q^(23n)) by a finite signed convolution.
    terms = [(0, 1)]
    for k in range(1, isqrt(limit) + 1):
        sign = -1 if k % 2 else 1
        for exponent in (k*(3*k-1)//2, k*(3*k+1)//2):
            if exponent < limit:
                terms.append((exponent, sign))
    coefficients = [0] * (limit + 1)
    for i, a in terms:
        for j, b in terms:
            n = 1 + i + 23*j
            if n > limit:
                break
            coefficients[n] += a*b
    require(coefficients == theta_coefficients(23, limit), "weight-one eta coefficients")


def run(family, full):
    ticks = fixed_ticks(family)
    if family == "f":
        check_eta_coefficients()
    if full:
        from refined83_engine import fft_endpoints

        indices = range(len(ticks))
        pairs = fft_endpoints(23, family, SCALE, ticks, height=5000, BASE=2**18,
                              FULL=2**21, WID=14, STRIP=40, deficit=32, **GRID[family])
    elif family == "chi":
        from refined23 import quadratic_hardy_signs

        indices = [0, len(ticks) - 1]
        pairs = (quadratic_hardy_signs(23, ticks[i], SCALE) for i in indices)
    else:
        from refined83_engine import direct_endpoints

        # Direct Mellin evaluation of the weight-one series is intended for low heights.
        indices = [0, 1]
        pairs = (direct_endpoints(23, family, SCALE, ticks[i]) for i in indices)

    first_sign = None
    minimum = None
    for i, (left, right) in zip(indices, pairs, strict=True):
        require(left * right < 0, f"{family} zero {i+1} endpoint sign unresolved")
        sign = 1 if left > 0 else -1
        initial = sign if i % 2 == 0 else -sign
        if first_sign is None:
            first_sign = initial
        require(first_sign == initial, f"{family} zero {i+1} left sign out of sequence")
        margin = min(abs(left).lower(), abs(right).lower())
        minimum = margin if minimum is None else min(minimum, margin)
        if not full:
            print(f"{family} zero {i+1}: left {sign:+d}, right {-sign:+d}", flush=True)
    mode = "all" if full else "sampled"
    print(f"D=-23 {family}: {len(indices)} {mode} boxes, {2*len(indices)} signed endpoints; "
          f"minimum certified endpoint magnitude {minimum.lower().str(12)}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--family", choices=tuple(PARENTS))
    args = parser.parse_args()
    for family in ([args.family] if args.family else PARENTS):
        run(family, args.all)


if __name__ == "__main__":
    main()
