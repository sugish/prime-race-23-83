"""Draw density-bounds.png with `uv run --with matplotlib figures/draw_bounds.py`."""

from decimal import Decimal, ROUND_FLOOR
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import FormatStrFormatter


HERE = Path(__file__).resolve().parent
archived = json.loads((HERE.parent / "records" / "release26.json").read_bytes())
upper26 = Decimal(archived["upper23_percent"])
lower26 = Decimal(archived["lower83_percent"])
assert lower26 - upper26 == Decimal(archived["certified_separation_percentage_points"])

# Outward-rounded percentages printed by strong23.py and selected_full.py.
upper_replay = Decimal("3.801577671195")
lower_replay = Decimal("4.086941157160")
assert lower_replay - upper_replay == Decimal("0.285363485965")

ink, muted = "#182831", "#405662"
blue, orange = "#085C83", "#983D0C"
fig, axes = plt.subplots(2, 1, sharex=True, figsize=(9, 5.25))
fig.subplots_adjust(left=.065, right=.95, top=.77, bottom=.15, hspace=.60)
fig.text(.065, .915, "Logarithmic time above one sixth", fontsize=23,
         fontweight="bold", color=ink)
fig.text(.065, .85, "Assuming GRH for the four L-functions", fontsize=14, color=muted)

rows = [
    ("Archived endpoint witnesses", upper26, lower26, False),
    ("Recomputed from public inputs", upper_replay, lower_replay, True),
]
for ax, (title, upper, lower, strict_upper) in zip(axes, rows):
    ax.set(xlim=(3.50, 4.50), ylim=(0, 1), yticks=[])
    ax.set_title(title, loc="left", color=ink, fontsize=14, fontweight="bold", pad=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.grid(axis="x", color="#DCE3E6", linewidth=.75)
    ax.tick_params(axis="x", length=0, colors=muted, labelsize=12)

    for bound, edge, color, symbol, label, open_endpoint in [
        (upper, 3.51, blue, "o", "−23 upper", strict_upper),
        (lower, 4.49, orange, "D", "−83 lower", False),
    ]:
        x = float(bound)
        ax.add_patch(FancyArrowPatch((x, .51), (edge, .51), arrowstyle="-|>",
                                     mutation_scale=20, lw=3, color=color,
                                     shrinkA=0, shrinkB=0, zorder=2))
        ax.plot(x, .51, marker=symbol, ms=8, markeredgewidth=1.8, color=color,
                markerfacecolor="white" if open_endpoint else color, zorder=3)
        # Keep rounded annotations explicitly approximate; the table gives exact bounds.
        ax.text((x + edge) / 2, .74, f"{label} ≈ {bound:.5f}%",
                ha="center", fontsize=12, color=color)

    left, right = float(upper), float(lower)
    ax.plot([left, left, right, right], [.41, .33, .33, .41], lw=1.3, color=muted)
    gap_floor = (lower - upper).quantize(Decimal(".00001"), rounding=ROUND_FLOOR)
    gap_sign = ">" if strict_upper else "≥"
    ax.text((left + right) / 2, .13, f"Gap {gap_sign} {gap_floor} pp",
            ha="center", va="center", fontsize=13, color=ink, fontweight="bold")

axes[-1].set_xticks([3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.1, 4.2, 4.3, 4.4, 4.5])
axes[-1].xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
axes[-1].spines["bottom"].set_visible(True)
axes[-1].spines["bottom"].set_color("#8E9AA0")
axes[-1].set_xlabel("Share of logarithmic time (%)   ·   pp = percentage points",
                    color=muted, fontsize=12, labelpad=6)
fig.savefig(HERE / "density-bounds.png", dpi=180, facecolor="white",
            metadata={"Title": "Logarithmic time above one sixth"})
plt.close(fig)
