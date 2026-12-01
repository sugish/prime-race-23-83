"""Check the two race counts and the rational arithmetic used in the reported comparisons."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, floor, isqrt
from pathlib import Path


RECORDS = Path(__file__).resolve().parent / "records"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def release26():
    summary = read(RECORDS / "release26.json")
    for direction, combine in (("upper23", max), ("lower83", min)):
        values = []
        for ref in summary[direction + "_witnesses"]:
            blob = (RECORDS / ref["file"]).read_bytes()
            require(sha256(blob).hexdigest() == ref["sha256"], "witness digest mismatch")
            value = Q(json.loads(blob)[ref["field"]])
            require(0 <= value <= 100, "percentage out of range")
            values.append(value)
        require(len(values) == 2 and combine(values) == Q(summary[direction + "_percent"]),
                f"wrong conservative endpoint for {direction}")
    gap = Q(summary["lower83_percent"]) - Q(summary["upper23_percent"])
    require(gap == Q(summary["certified_separation_percentage_points"]) > 0, "incorrect gap")
    print("Release 26 (percent):", summary["upper23_percent"], "<", summary["lower83_percent"])
    print("Release 26 gap (percentage points): >=", summary["certified_separation_percentage_points"])


def selected():
    data = read(RECORDS / "selected.json")
    ticks = 10**12
    upper = max(Q(data[k]) for k in ("primary_upper", "independent_upper"))
    lower = min(Q(data[k]) for k in ("primary_lower", "independent_lower"))
    upper = Q(ceil(upper * ticks), ticks)
    lower = Q(floor(lower * ticks), ticks)
    require(upper == Q(data["common_upper_percent"]) and lower == Q(data["common_lower_percent"]),
            "wrong directed rounding")
    require(0 < upper < Q("4.09") < lower < 100 and
            lower - upper == Q(data["separation_percentage_points"]), "selected bounds disagree")
    print("Selected comparison (percent):", data["common_upper_percent"], "< 4.09 <", data["common_lower_percent"])


def one_cut():
    rows = read(RECORDS / "one-cut.json")
    bounds = []
    for row in rows:
        g, n, v, s, k, e = (Q(row[name]) for name in ("g", "n", "v", "s", "k", "e"))
        require(0 <= g <= 1 and min(n, v, s, k, e) >= 0 and v <= s*s,
                "norm, variance or rounding bound out of range")
        minorant = g - n*s - k*v - e
        density = 1 - minorant if row["D"] == -23 else minorant
        require(100*density == Q(row["percent"]), "one-cut calculation differs")
        bounds.append(100*density)
    require([r["D"] for r in rows] == [-23, -83] and bounds[0] < 4 < bounds[1],
            "one-cut bounds do not separate")
    print("One-cut comparison (percent):", rows[0]["percent"], "< 4 <", rows[1]["percent"])


def first_lead(discriminant, limit, primes):
    # 4p = (2u+v)^2 + |D|v^2. Choosing both absolute values preserves
    # the parity of 2u+v and v, which is sufficient to reconstruct integral u.
    represented = bytearray(limit + 1)
    for v in range(isqrt(4 * limit // abs(discriminant)) + 1):
        term = abs(discriminant) * v * v
        for w in range(v % 2, isqrt(4 * limit - term) + 1, 2):
            represented[(term + w*w) // 4] = 1
    count = 0
    for total, p in enumerate(primes, 1):
        count += represented[p]
        if 6*count > total:
            return p, count, total
    raise ValueError("no crossing in the search interval")


def finite_counts():
    limit = 1_959_241
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes(1 + (limit - p*p) // p)
    primes = [p for p in range(2, limit + 1) if sieve[p]]
    for d, expected in ((-23, (limit, 24_356, 146_133)), (-83, (2539, 62, 371))):
        result = first_lead(d, expected[0], (p for p in primes if p <= expected[0]))
        require(result == expected, f"incorrect first crossing for {d}")
        print(f"First lead for D={d}: x={result[0]}, {result[1]}/{result[2]} primes")


if __name__ == "__main__":
    finite_counts()
    release26()
    selected()
    one_cut()
