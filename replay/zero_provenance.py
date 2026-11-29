# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy>=1.26,<3"]
# ///
"""Recompute zero boxes and their argument-principle count for the four series."""

import argparse
import json
import sys
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

from flint import acb, arb

import zero_provenance_height as engine


HERE = Path(__file__).resolve().parent
ENGINE_DIGEST = "04b06bf25c1faa557c2a507d79226bca9d5ab25ed6bd27ade2b58d0c5d834d9a"


def published_boxes(discriminant, name):
    source = f"certified{discriminant}-{name}-10000.json"
    if discriminant == 23:
        with ZipFile(HERE / "selected-finite-data.zip") as archive:
            data = archive.read(source)
    else:
        data = (HERE / "evidence" / "old-work" / "race-three-high" / source).read_bytes()
    table = json.loads(data, parse_float=Decimal)
    radius = Fraction(table["radius"])
    low = [Fraction(t) for t in table["positive_zeros"]]
    if any(abs(t - min(engine.T, 10000)) <= radius for t in low):
        raise ValueError("published box intersects the verification height")
    boxes = [(c, radius) for c in low if c < min(engine.T, 10000)]
    if engine.T <= 10000:
        return boxes

    # These are the same ordered high-band ticks and outward radius as
    # selected_tail.signed_boxes, the input used for the off-diagonal savings.
    with ZipFile(HERE / "selected-tail-data.zip") as archive:
        origins = json.loads(archive.read("band-origins.json"))
    ref = origins[f"certified{discriminant}-{name}-20000.json"]
    with ZipFile(HERE / "bulk-data.zip") as archive:
        tab = json.loads(archive.read(ref["bulk_member"]), parse_float=Decimal)
    if (tab["discriminant"], tab["family"], tab["height"]) != (-discriminant, name, 40000):
        raise ValueError("wrong high-band zero table")
    original_radius = Fraction(tab["radius"])
    ticks = []
    for ordinate in tab["positive_zeros"]:
        t = Fraction(ordinate)
        if any(abs(t - boundary) <= original_radius for boundary in (10000, 20000)):
            raise ValueError("published high-band box intersects a band boundary")
        if 10000 < t < 20000:
            tick = int(t * 10**12)
            detector_center = Fraction(tick, 10**12)
            detector_radius = Fraction(5001, 10**12)
            if abs(t - detector_center) + original_radius > detector_radius:
                raise ValueError("detector rounding failed to enclose a published box")
            ticks.append(tick)
            # Containment of a fresh sign change in this narrower box also
            # certifies the exact rounded box used by the tail-pair arithmetic.
            boxes.append((t, original_radius))
    digest = sha256("".join(f"{t}\n" for t in ticks).encode("ascii")).hexdigest()
    if digest != ref["band_ticks_sha256"]:
        raise ValueError("rounded centers differ from the tail-pair input")
    return boxes


def verify(discriminant, name):
    boxes = published_boxes(discriminant, name)
    values, k, line_error, contour_error = engine.setup(discriminant, name)
    roots = engine.boxes(values, k, line_error)
    count = engine.horizontal_count(discriminant, name, values, k, contour_error)
    if len(roots) != count or count != len(boxes):
        raise ValueError("new sign-change count, contour count and table length disagree")
    inner_radius = Fraction(4, 10**9)  # engine.boxes evaluates both signs at this radius.
    if any(abs(Fraction(str(t)) - c) + inner_radius > radius
           for t, (c, radius) in zip(roots, boxes, strict=True)):
        raise ValueError("a recomputed sign-changing interval escaped its published box")
    if any(c <= radius for c, radius in boxes) or any(
        b - a <= r + s for (a, r), (b, s) in zip(boxes, boxes[1:])
    ):
        raise ValueError("published boxes must be positive, ordered and disjoint")
    print(f"D={-discriminant} {name}, T={engine.T}: {count} enclosed sign changes, "
          f"{count} zeros by the argument principle", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, choices=(14, 10000, 20000), default=14)
    parser.add_argument("--discriminant", type=int, choices=(23, 83))
    parser.add_argument("--family", choices=("chi", "f"))
    args = parser.parse_args()
    if not __debug__:
        sys.exit("the archived engine requires Python assertions to be enabled")
    if sha256(Path(engine.__file__).read_bytes()).hexdigest() != ENGINE_DIGEST:
        sys.exit("archived height engine digest differs")
    if args.height == 14:
        # A smaller contour needs fewer Fourier samples. The engine evaluates
        # the truncation, sampling, and sign-error bounds with these settings.
        engine.T = 14
        engine.H = 192
        engine.STRIP = 8
        engine.SIZE = 1 << 15
        engine.PHI = arb(1)
        engine.ROT = acb(0, engine.PHI).exp()
    elif args.height == 20000:
        # Original height-20,000 quadrature and transform parameters. The
        # monolithic DFT evaluates the same Fourier samples as the split DFT.
        engine.T = 20000
        engine.H = 13000
        engine.SIZE = 1 << 21
    for discriminant in (args.discriminant,) if args.discriminant else (23, 83):
        for name in (args.family,) if args.family else ("chi", "f"):
            verify(discriminant, name)


if __name__ == "__main__":
    main()
