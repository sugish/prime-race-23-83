"""Rebuild the two B=17 far-tail variance caps in records/selected.json."""
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re
from zipfile import ZipFile

from selected_arch import raw_upper


HERE = Path(__file__).resolve().parent
TICKS, RADIUS, WEIGHT_SCALE = 10**12, 5001, 10**17
HEIGHT, BAND = 10_000, 17
BALL = re.compile(r"\[([^ ]+) \+/- ([^\]]+)\]")


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def enclosure(text):
    match = BALL.fullmatch(text)
    require(match is not None, f"invalid printed interval {text}")
    center, radius = map(Fraction, match.groups())
    require(radius >= 0, "negative enclosure radius")
    return center - radius, center + radius


def archive(path, expected):
    require(sha256(path.read_bytes()).hexdigest() == expected, path.name)
    return ZipFile(path)


def signed_boxes(d, family, packet, bulk, origins, references):
    name = f"certified{d}-{family}-20000.json"
    source = origins[name]
    record = json.loads(bulk.read(source["bulk_member"]), parse_float=Decimal)
    audit_name = f"sign-audit-{d}-{family}-20000.json"
    audit_bytes = packet.read(audit_name)
    require(sha256(audit_bytes).hexdigest() == references[audit_name], audit_name)
    audit = json.loads(audit_bytes)
    require((record["discriminant"], record["family"], record["height"]) ==
            (-d, family, 40000), name)
    require((audit["D"], audit["family"], audit["range"]) ==
            (-d, family, [HEIGHT, 2 * HEIGHT]), audit_name)
    require(record["winding"] == len(record["positive_zeros"]), "winding count")
    require(audit["input_sha256"] == references[name] == record["old_file_sha256"]
            == source["old_parent_sha256"], "20,000 parent SHA")
    require(enclosure(audit["minimum_endpoint_absolute_lower"])[0] >
            enclosure(audit["total_uniform_error_upper"])[1], "endpoint margin")
    radius = Fraction(record["radius"])
    require(0 < Fraction(audit["checked_radius"]) <= radius and
            radius * TICKS + 1 <= RADIUS, "outward rounding of boxes")

    ordinates = [int(v * TICKS) for v in record["positive_zeros"] if HEIGHT < v < 2 * HEIGHT]
    require(all(HEIGHT * TICKS < v - RADIUS < v + RADIUS < 2 * HEIGHT * TICKS
                for v in ordinates), "threshold crossing")
    require(len(ordinates) == audit["certified_boxes"], "signed-box count")
    canonical = "".join(f"{v}\n" for v in ordinates).encode("ascii")
    require(sha256(canonical).hexdigest() == source["band_ticks_sha256"], "20,000 prefix")
    multiplicity = 1 if family == "chi" else 2
    return [(v, multiplicity, WEIGHT_SCALE * TICKS**2 // (4 * TICKS**2 + (v + RADIUS)**2))
            for v in ordinates]


def pair_gains(rows):
    """Lower-bound the nonnegative off-diagonal terms at rank differences 1 and 2."""
    require(all(y[0] - x[0] > 2 * RADIUS for x, y in zip(rows, rows[1:])), "box overlap")
    scale = 24 * TICKS**2
    for lag in (1, 2):
        numerator = count = 0
        for (x, m, u), (y, n, v) in zip(rows, rows[lag:]):
            kernel = scale - (BAND * (y - x + 2 * RADIUS))**2
            if kernel > 0:
                count += 1
                numerator += m * n * (u + v) * kernel**2
        yield count, Fraction(numerator, 18 * WEIGHT_SCALE * scale**2)


def detector_records(d, packet, references):
    name = f"tail{d}-run.txt"
    data = packet.read(name)
    require(sha256(data).hexdigest() == references[name], name)
    lines = data.decode("utf-16").splitlines()
    mass_line, = [ln for ln in lines if ln.startswith(f"d {d} tail mass ")]
    prime_line, = [ln for ln in lines if ln.startswith(f"{d} {BAND}.0 prime correction ")]
    m, j, _head_err = (enclosure(x.group())[1] for x in BALL.finditer(mass_line))
    c, reported = (enclosure(x.group())[1] for x in BALL.finditer(prime_line))
    return raw_upper(d, m, j, c), reported


def main():
    selected = json.loads((HERE.parent / "records" / "selected.json").read_bytes())
    bulk_sha = "1dc80308086627255f8444a42aa5769da4479730c2675d0d2294f48f815f1c68"
    tail_sha = "dc6c18d78d9e31e37c5e88d2a4bd8ad710d47e23dd9b79d794879a090f35b105"
    with archive(HERE / "bulk-data.zip", bulk_sha) as bulk, archive(HERE / "selected-tail-data.zip", tail_sha) as packet:
        origins = json.loads(packet.read("band-origins.json"))
        historical = json.loads(packet.read("b17-rank-two-tail.json"))
        for d, cap in zip((23, 83), map(Fraction, selected["variance_upper"]), strict=True):
            ref = historical[str(d)]
            hashes = {name.split("/")[-1]: sha for name, sha in ref["inputs"].items()}
            rows = sorted(row for family in ("chi", "f")
                          for row in signed_boxes(d, family, packet, bulk, origins, hashes))
            pairs = list(pair_gains(rows))
            require(len(rows) == ref["roots"], "merged count")
            require([(i["pairs"], Fraction(i["lower"])) for i in ref["rank_diagonals"]] ==
                    pairs, "archived pair sums")
            gain = sum(x for _, x in pairs)
            raw, archived_raw = detector_records(d, packet, hashes)
            require(archived_raw == Fraction(ref["raw_detector_upper"]) and
                    cap == Fraction(ref["variance_upper"]), "archived detector record")
            require(raw - gain <= cap and archived_raw - gain <= cap, "selected tail cap")
            # Floats here are solely for display. Both comparisons above are exact.
            print(f"D={-d}: {len(rows)} boxes, {sum(n for n, _ in pairs)} pairs, "
                  f"gain {float(gain):.12g}, net {float(raw - gain):.12g} <= {cap}")


if __name__ == "__main__":
    main()
