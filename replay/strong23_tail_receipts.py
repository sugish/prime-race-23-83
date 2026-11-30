"""Recompose the stored signed prime-power receipts for the mixed -23 detector."""

import json
import re
from fractions import Fraction as F
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

from flint import arb, ctx

from selected_raw import checked
from strong23_tail import PRIME_CAP, T, ball, band_coefficients, conductor, require


HERE = Path(__file__).resolve().parent


def lines(raw):
    return raw.decode("utf-16" if raw[:2] in (b"\xff\xfe", b"\xfe\xff") else "utf-8-sig").splitlines()


def interval(line, name):
    match = re.search(re.escape(name) + r" \[([^ ]+) \+/- ([^\]]+)\]", line)
    require(match is not None, name)
    center, radius = map(F, match.groups())
    require(radius >= 0, "signed log radius")
    return center-radius, center+radius


def check_receipts():
    raw = (HERE/"strong23_tail_receipts.zip").read_bytes()
    checked(raw, "cd0e896ce9059485cc685c6e953baf55ff9271c035699b363b045db86dfe022d", "prime receipts")
    with ZipFile(BytesIO(raw)) as packet:
        short = json.loads(packet.read("short-prime-bands-23.json"))
        weights = json.loads(packet.read("prime-error-weights-through20.json"))["bands"]
        centers = json.loads(packet.read("head-refinement-23.json"))
        nineteen = lines(packet.read("independent-B19-23.log"))
    with ZipFile(HERE/"selected-tail-data.zip") as packet:
        old = lines(checked(packet.read("tail23-run.txt"),
                            "1d61692c1e33dae7f831f7dc5235c86562b5584545b0f4cbb21b130c5f614f88", "16-18"))
    base = HERE/"evidence"/"repo"/"research-ultra-1643"/"baseline-audit"/"extension"
    twenty = lines(checked((base/"signed-B20-23.log").read_bytes(),
                           "588bca2cf6e915ae03e754c4412581a76c60f7edbf9b3f9151a123fe2bbaef63", "20"))
    require(short["D"] == centers["D"] == -23 and short["bands"] == list(range(1, 16)),
            "prime bands and centers")
    bounds = {int(b): (F(lo, short["scale"]), F(hi, short["scale"]))
              for b, (lo, hi) in short["prime_corrections"].items()}
    coeff = band_coefficients()
    for b in range(16, 21):
        log = {19: nineteen, 20: twenty}.get(b, old)
        mass, = (s for s in log if s.startswith("d 23 tail mass "))
        result, = (s for s in log if s.startswith(f"23 {b}.0 prime correction "))
        lo, hi = interval(result, "prime correction")
        # The same signed prime sum occurs in the printed raw-detector
        # calculation with a higher-precision upper endpoint.
        gamma = conductor()
        root = arb(16*b)/(6*arb.pi())*(arb(2)/b)**ball(F(3, 2))
        for k, m, alpha in ((F(1, 2), F(1, 2), F(3, 4)), (F(1), F(2), F(1, 2))):
            shift = 1+alpha
            gamma += ball(m)*(ball(k*T+shift).log() + ball(1/(12*shift**2))
                              + root/ball(T+shift/k).sqrt())
        ratio = F(4*T*T+16, 4*T*T+1)
        u = interval(result, "high variance upper")[1]
        recovered = ball(18*u/ratio)-ball(F(2, b))*(gamma*ball(interval(mass, "tail mass")[0])
                                                    + ball(F(5, 2)*interval(mass, "log-moment upper")[0]))
        upper = F(int((recovered.upper()*10**30).ceil().unique_fmpz()), 10**30)
        if b in (19, 20):
            # Apply the archived shared interpolation allowance only to the
            # recovered unrounded formula, whose construction includes it.
            e = interval(mass, "head approximation err")[0]
            delta = (b+1)*F(centers["unit_center_error_gain_lower"])
            w = weights[str(b)]["sums"]["23"]
            require(0 < delta < e and coeff[b] > 0, "head refinement")
            upper -= (F(4, b*b)*e*F(w["log_weight_lower"])
                      + F(2, b)*delta*F(w["taper_weight_lower"]))
        bounds[b] = lo, min(hi, upper)
    require(bounds.keys() == coeff.keys() and all(a <= b for a, b in bounds.values()),
            "twenty signed enclosures")
    total = sum(c*bounds[b][int(c > 0)] for b, c in coeff.items())
    require(total <= PRIME_CAP, "mixed signed prime bound")
    print(f"stored signed-prime receipts give C <= {total}")


if __name__ == "__main__":
    ctx.prec = 140
    check_receipts()
