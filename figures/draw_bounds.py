"""Draw density-bounds.png with Matplotlib. Run with uv run --with matplotlib."""

from decimal import Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import FormatStrFormatter


# Percentages from the two rational endpoints in lean/FinalOrder26.lean.
upper = Decimal("3.804748297350487884022329")
lower = Decimal("4.259078236292462337")
gap_floor = (lower - upper).quantize(Decimal("0.001"), rounding="ROUND_FLOOR")
assert lower - upper > gap_floor

ink, muted = "#182831", "#405662"
blue, orange = "#085C83", "#983D0C"
fig, ax = plt.subplots(figsize=(8, 3.55))
fig.subplots_adjust(left=.08, right=.92, top=.73, bottom=.21)
fig.text(.055, .91, "Logarithmic time above one sixth",
         fontsize=22, fontweight="bold", color=ink)
fig.text(.055, .80, "Assuming GRH for the four L-functions",
         fontsize=14, color=muted)

ax.set_xlim(3.35, 4.65)
ax.set_ylim(0, 1)
ax.set_yticks([])
for side in ("top", "left", "right"):
    ax.spines[side].set_visible(False)
ax.spines["bottom"].set_color("#8E9AA0")
ax.set_xticks([3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6])
ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
ax.tick_params(axis="x", colors=muted, labelsize=12, length=4)
ax.set_xlabel("Share of logarithmic time (%)", color=ink, fontsize=14)

level = .56
for bound, outer, label, color, marker in [
    (upper, 3.37, "−23 upper density", blue, "o"),
    (lower, 4.63, "−83 lower density", orange, "D"),
]:
    x = float(bound)
    ax.add_patch(FancyArrowPatch(
        (x, level), (outer, level), arrowstyle="-|>", mutation_scale=21,
        lw=3.7, color=color, shrinkA=0, shrinkB=0, zorder=2,
    ))
    ax.plot(x, level, marker=marker, markersize=9, color=color, zorder=3)
    label_x = (x + outer) / 2
    ax.text(label_x, .90, label, ha="center", va="center", color=color,
            fontsize=15, fontweight="bold")
    ax.text(label_x, .72, f"bound ≈ {bound:.3f}%", ha="center", va="center",
            fontsize=14, color=ink)

left, right = float(upper), float(lower)
ax.plot([left, left, right, right], [.44, .37, .37, .44], color=muted, lw=1.4)
ax.text((left + right) / 2, .20, f"Gap > {gap_floor} percentage points",
        ha="center", va="center", fontsize=14, color=ink)

fig.savefig(Path(__file__).with_name("density-bounds.png"), dpi=180,
            facecolor="white", metadata={"Title": "Logarithmic time above one sixth"})
plt.close(fig)
