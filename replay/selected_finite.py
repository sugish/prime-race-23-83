# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Reintegrate the selected 4.09% finite witnesses from zero boxes and polynomials.

Run uv run replay/selected_finite.py. The far variance and its linear and
curvature charges, the zero counts / enclosures and the finite nonresonance
certificates are inputs. All finite quartic and middle-band diagonal integrals
are recomputed. The window integrals are conditional on the relation checks.
"""

import itertools
import json
from contextlib import ExitStack
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from math import comb
from pathlib import Path
from zipfile import ZipFile

from flint import arb, ctx
from selected_quartic import (
    ball,
    cheb_basis,
    envelope,
    limits,
    quantized,
    require,
    windows,
)

HERE = Path(__file__).resolve().parent
NAMES = {
    23: (
        "upper-free3-raw-square.json",
        "lift-5000-840-model-5000-free3.json",
        "wide23-420-mix603-T5000-L10000.json",
    ),
    83: (
        "lower-cap28-raw-square.json",
        "plain120c28.json",
        "n120-d420-t1500-cap28.json",
    ),
}


def read_inputs(disc, selected, packet, bulk):
    name, fine_name, base_name = NAMES[disc]
    raw = packet.read(name)
    require(sha256(raw).hexdigest() == selected["reintegrations_sha256"][name], name)
    witness = json.loads(raw)
    hashes = {
        key.replace("\\", "/").split("/")[-1]: value
        for key, value in witness["dependencies_sha256"].items()
    }

    def checked(file):
        if file in packet.namelist():
            data = packet.read(file)
        elif file.endswith("-p650.json"):
            data = bulk.read("repo/research-ultra-1643/arithmetic/" + file)
        else:
            data = (
                HERE / "evidence" / "old-work" / "race-three-high" / file
            ).read_bytes()
        require(sha256(data).hexdigest() == hashes[file], "input hash " + file)
        return data

    def record(file):
        return json.loads(checked(file), parse_float=Decimal)

    four = record(
        "native-certified-5000.json"
        if disc == 23
        else "four83-n120-h844-t1500-p650.json"
    )
    require(
        (four["D"], four["H"], four["unresolved"]) == (-disc, 844, 0),
        "finite quartic relation receipt",
    )
    if disc == 23:
        data = checked("triple-5000-L10000.txt")
        text = data.decode(
            "utf-16" if data.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
        )
        require(
            "PASS D=-23 n=80 d<=420 T=5000 L=10000 triple and pairs" in text,
            "finite mixed relation receipt",
        )
        (row,) = (line for line in text.splitlines() if line.startswith("PASS triple "))
        n_small, n_middle = map(int, row.split()[2:4])
        cut = four["height"]
    else:
        mixed = record("mixed83-n120-d420-t1500-l5000-p650.json")
        require(
            (mixed["D"], mixed["H"], mixed["T"], mixed["L"], mixed["unresolved"])
            == (-83, 842, 1500, 5000, 0),
            "finite mixed relation receipt",
        )
        n_small, n_middle = mixed["small"], mixed["high"]
        cut = four["T"]
        require(four["core"] == mixed["core"], "mixed head size")
    require(four["external"] == n_small, "quartic and mixed external sizes")
    census = cut, four["core"], n_small, n_middle
    return witness, record(fine_name), record(base_name), record, census


def physical_waves(disc, height, outer, head_count, record):
    combined = []
    for family, mass in (("chi", 1), ("f", 2)):
        boxes = record(f"certified{disc}-{family}-10000.json")
        radius = Q(boxes["radius"]) + Q(2, 10**13)
        centers = [Q(x) for x in boxes["positive_zeros"] if Q(x) < 10000]
        count = record(f"high{disc}-{family}-10000.json")["counts"]["10000"]
        require(count == [len(centers)] * 2, "winding count")
        require(centers == sorted(centers), "family index order")
        if disc == 83:
            files = [f"roots83-{family}-5000-p650.json"]
        elif family == "chi":
            files = ["roots23-chi-5000-p450.json"]
        else:
            files = ["roots23-f-2400-p450.json", "roots23-f-2400-5000-p450.json"]
        refined = []
        for file in files:
            fine = record(file)
            require(fine["radius"] == 1 and fine["scale"] > 0, file)
            refined.extend((tick, fine["scale"]) for tick in fine["ticks"])
        require(len(refined) == sum(x < 5000 for x in centers), "refined count")
        for j, x in enumerate(centers):
            lo, hi = x - radius, x + radius
            require(
                lo > 0
                and all(abs(x - cut) > radius for cut in (height, outer, 5000, 10000)),
                "zero box crosses a cutoff",
            )
            if j < len(refined):
                tick, scale = refined[j]
                require(
                    lo < Q(tick - 1, scale) <= Q(tick + 1, scale) < hi,
                    "refined box index mismatch",
                )
                g = arb(tick, 1) / scale
            else:
                g = ball(lo).union(ball(hi))
            a = mass / (3 * (arb(1) / 4 + g * g).sqrt())
            combined.append((lo, hi, g, a))
    combined.sort(key=lambda row: row[0])
    require(
        all(a[1] < b[0] for a, b in itertools.pairwise(combined)),
        "coincident or overlapping zero boxes",
    )
    by_amplitude = sorted(
        ((g, a) for _, _, g, a in combined), key=lambda w: float(w[1]), reverse=True
    )
    head, rest = by_amplitude[:head_count], by_amplitude[head_count:]
    require(
        min(a.lower() for _, a in head) > max(a.upper() for _, a in rest)
        and all(g < height for g, _ in head),
        "ambiguous finite head",
    )
    return head, rest


def residual_bands(rest, height, outer):
    return [a for g, a in rest if g < height], [
        a for g, a in rest if g > height and g < outer
    ]


def integrate(disc, head, small, mid, fine, base):
    drift = Q(1 if disc == 23 else -1, 2)
    degree = len(fine["sets"]) - 2
    require(degree == 840 and len(base["sets"]) == 422, "polynomial degrees")
    radius = sum(a for _, a in head) + sum(small)
    domain = limits(ball(drift) - radius, 3)[0], limits(ball(drift) + radius, 3)[1]
    amplitude, basis = cheb_basis(head, degree + 4)
    weights = windows(basis, degree)
    coarse_weights = windows(basis[:1], 420)[0]
    # The archived projection charges were built for the degree-420 curvature.
    # Its difference from the lifted curvature is covered by a separate charge.
    curvature_mean = sum(
        ball(quantized(row[2])) * w
        for row, w in zip(base["sets"], coarse_weights)
        if row is not None
    )
    small_variance = sum(a * a / 2 for a in small)
    moments = [
        arb(1),
        arb(0),
        small_variance,
        arb(0),
        3 * small_variance**2 - 3 * sum(a**4 for a in small) / 8,
    ]
    gross = arb(0)
    nodes = 0
    for j, row in enumerate(fine["sets"]):
        if row is None:
            continue
        p, q = [list(map(quantized, arr)) for arr in row[:2]]
        cap, center, scale = map(quantized, row[2:5])
        require(
            len(p) == 5 and len(q) == 3 and cap > 0 and scale > 0, "quartic and cap"
        )
        repair, count = envelope(p, q, cap, center, scale, domain, Q(1, 10**10))
        gross -= ball(repair) * weights[0][j]
        nodes += count
        for k, pk in enumerate(p):
            for h in range(k + 1):
                for b in range(0, k - h + 1, 2):
                    coefficient = (
                        pk
                        * comb(k, h)
                        * comb(k - h, b)
                        * (drift - center) ** (k - h - b)
                        / scale**k
                    )
                    gross += (
                        ball(coefficient) * amplitude**h * moments[b] * weights[h][j]
                    )
    diagonal = curvature_mean * sum(a * a / 2 for a in mid)
    return limits(gross)[0], limits(diagonal)[1], nodes


def main():
    selected = json.loads((HERE.parent / "records" / "selected.json").read_bytes())
    ctx.prec = 2250
    results = {}
    with ExitStack() as stack:
        packet = stack.enter_context(ZipFile(HERE / "selected-finite-data.zip"))
        bulk = stack.enter_context(ZipFile(HERE / "bulk-data.zip"))
        for i, disc in enumerate((23, 83)):
            witness, fine, base, record, census = read_inputs(
                disc, selected, packet, bulk
            )
            require(
                Q(witness["far_variance_upper"]) == Q(selected["variance_upper"][i]),
                "B17 variance used in the archived charges",
            )
            height, outer, size = (5000, 10000, 80) if disc == 23 else (1500, 5000, 120)
            require(base["n"] == size and base["T"] == height, "model identity")
            head, rest = physical_waves(disc, height, outer, size, record)
            small, mid = residual_bands(rest, height, outer)
            require(
                census == (height, len(head), len(small), len(mid)),
                "zero boxes and nonresonance scans use different frequency ranges",
            )
            gross, diagonal, nodes = integrate(disc, head, small, mid, fine, base)
            fees = sum(Q(witness[k]) for k in ("curvature_upper", "linear_upper"))
            if disc == 23:
                fees += Q(witness["residual_qC_upper"]) + Q(
                    witness["extra_curvature_upper"]
                )
                endpoint = 100 * (1 - gross + diagonal + fees)
            else:
                fees += Q(witness["rounding_upper"]) + Q(
                    witness["added_curvature_upper"]
                )
                endpoint = 100 * (gross - diagonal - fees)
            results[disc] = endpoint
            print(
                f"D=-{disc}: head + small = {len(head)} + {len(small)}, middle = {len(mid)}, "
                f"Bernstein nodes = {nodes}\n"
                f"  finite quartic lower = {gross}\n  middle diagonal upper = {diagonal}\n"
                f"  endpoint (percent, outward) = {endpoint}",
                flush=True,
            )
    upper = Q(selected["common_upper_percent"])
    lower = Q(selected["common_lower_percent"])
    require(results[23] <= upper < Q("4.09") < lower <= results[83], "4.09% separation")
    print(
        "The new integrals and the stated inputs imply the published common bounds "
        f"{selected['common_upper_percent']}% < 4.09% < {selected['common_lower_percent']}%."
    )


if __name__ == "__main__":
    main()
