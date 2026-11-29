# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify signs at radius 10^-450 for conductor 23 between heights 5,000 and 10,000."""

import argparse
import hashlib
import json
from itertools import pairwise
from pathlib import Path
from zipfile import ZipFile

from flint import acb, arb, ctx, dirichlet_char


HERE = Path(__file__).resolve().parent
TABLES = {
    "chi": (8117, -1, "ad4702112bac74b235902da101737eda543d737ca34abd7cf15329594d28f432"),
    "f": (13741, 1, "87b1259864ad8231c70f3bb29e014fef63cee7d3bd9141d0d410f2482e9a7acd"),
}


def quadratic_hardy_signs(D, tick, scale, *, precision=1900):
    """Enclose both real Hardy values at (tick ± 1)/scale for D = 23 or 83."""
    if D not in (23, 83) or scale <= 0 or precision < 64:
        raise ValueError("expected conductor 23 or 83, positive scale and at least 64 bits")
    with ctx.workprec(precision):
        character = dirichlet_char(D, D - 1)
        residues = {n*n % D for n in range(1, D)}
        if character(0) != 0 or any(character(n) != (1 if n in residues else -1)
                                    for n in range(1, D)):
            raise ArithmeticError("unexpected values of the quadratic character")
        log_conductor = (arb(D) / arb.pi()).log()

        def endpoint(numerator):
            s = acb(arb(1) / 2, arb(numerator) / scale)
            z = (s + 1) / 2
            phase = (z.lgamma() + z * log_conductor).imag
            hardy = s.dirichlet_l(character) * acb(0, phase).exp()
            if not hardy.imag.contains(0):
                raise ArithmeticError("Hardy rotation fails its reality check")
            return hardy.real

        left, right = endpoint(tick - 1), endpoint(tick + 1)
        if not ((left < 0 and right > 0) or (left > 0 and right < 0)):
            raise ArithmeticError(f"endpoint signs are not certified at {precision} bits")
        return left, right


def high_table(family):
    count, _, digest = TABLES[family]
    with ZipFile(HERE / "relations_high23_data.zip") as archive:
        raw = archive.read(f"roots23-{family}-5000-10000-p450.json")
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("unexpected conductor-23 high-band table")
    table = json.loads(raw)
    ticks, scale = table["ticks"], table["scale"]
    if (table["radius"] != 1 or scale != 10**450 or len(ticks) != count
            or any(b - a <= 2 for a, b in pairwise(ticks))
            or not (5000 * scale < ticks[0] - 1 and ticks[-1] + 1 < 10000 * scale)):
        raise ValueError("invalid high-band endpoints or population")
    return ticks, scale


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--row", type=int, nargs="+", metavar="N",
                       help="one-based table rows (default: first row)")
    group.add_argument("--all", action="store_true", help="select all rows of the chosen table")
    parser.add_argument("--family", choices=TABLES, default="chi",
                        help="quadratic Dirichlet L (chi) or degree-two theta L (f)")
    parser.add_argument("--precision", type=int, help="working precision in bits for direct Dirichlet L")
    args = parser.parse_args()
    family = args.family
    use_fft = args.all or family == "f"
    if use_fft and args.precision is not None:
        parser.error("--precision applies only to direct Dirichlet L evaluation")
    ticks, scale = high_table(family)
    rows = args.row or (range(1, len(ticks) + 1) if args.all else [1])
    if any(row < 1 or row > len(ticks) for row in rows) or len(set(rows)) != len(rows):
        parser.error(f"rows must be distinct integers from 1 to {len(ticks)}")
    if use_fft:
        from refined83_engine import fft_endpoints

        values = fft_endpoints(23, family, scale, [ticks[row - 1] for row in rows],
                               height=10000, precision=2480, H=11200, WID=14,
                               BASE=2**19, FULL=2**22, W=800, L=1570, STRIP=40, deficit=30)
    else:
        bits = 1900 if args.precision is None else args.precision
        values = (quadratic_hardy_signs(23, ticks[row - 1], scale, precision=bits)
                  for row in rows)
    first_sign = TABLES[family][1]
    for row, (left, right) in zip(rows, values, strict=True):
        sign = first_sign if row % 2 else -first_sign
        if not (sign * left > 0 and sign * right < 0):
            raise ArithmeticError(f"row {row} failed the recorded sign orientation")
        if len(rows) < 10 or row == 1 or row % 1000 == 0 or row == len(ticks):
            print(f"row {row}: left {left.str(15)}, right {right.str(15)}", flush=True)
    print(f"PASS opposite endpoint signs for {len(rows)} conductor-23 {family} pair(s)")


if __name__ == "__main__":
    main()
