import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(8.4, 9.6))
ax.set_xlim(0, 10); ax.set_ylim(0, 14); ax.axis("off")

def box(x, y, w, h, text, fc="#e3ecf5", ec="#33506e", fs=9.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.03,rounding_size=0.08",
                 linewidth=1.2, edgecolor=ec, facecolor=fc))
    ax.text(x+w/2, y+h/2, text, ha="center", va="center", fontsize=fs, color="#1a1a1a")

def arr(x1, y1, x2, y2, color="#33506e"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                 mutation_scale=15, lw=1.3, color=color, shrinkA=0, shrinkB=0))

# A  (y 12.4-13.8)
box(1.0, 12.4, 8.0, 1.4,
    "FAERS quarterly data files, 2014Q3-2026Q1 (47 quarters)\n"
    "De-duplicated individual case safety reports\n"
    "(latest fda_dt per CASEID)\n"
    r"$\mathbf{n = 15{,}901{,}334}$", fs=9.0)

arr(5.0, 12.4, 5.0, 10.62)

# exclusion (right, in gap above cohort)
arr(5.0, 11.35, 6.48, 11.35, color="#8a5a5a")
box(6.5, 10.75, 3.4, 1.2,
    "Excluded: reports not mentioning\nany analysis drug (CHEI,\n"
    "memantine, or negative-control\ndrugs)   " r"$n = 15{,}112{,}519$", fc="#f6efef", ec="#8a5a5a", fs=8.0)

# cohort (y 9.2-10.6)
box(1.3, 9.2, 7.4, 1.4,
    "Analysis cohort (reports mentioning >=1 analysis drug)\n"
    r"$\mathbf{n = 788{,}815}$" "\n"
    "(dementia exposure/comparator + drug negative controls)", fs=9.0)

# cohort -> bus -> 3 arms (centers 1.8 / 5.0 / 8.2 ; gap 0.6)
arr(5.0, 9.2, 5.0, 8.02)
ax.plot([1.8, 8.2], [8.0, 8.0], color="#33506e", lw=1.3)
arr(1.8, 8.0, 1.8, 7.42)
arr(5.0, 8.0, 5.0, 7.42)
arr(8.2, 8.0, 8.2, 7.42)

# arms  w=2.6, x = 0.5 / 3.7 / 6.9  -> gaps 0.6
box(0.5, 5.5, 2.6, 1.9,
    "Exposure - CHEI\n(within-class)\n\n"
    "donepezil  32,482\nrivastigmine  17,362\ngalantamine  3,810", fc="#e8f1ea", ec="#3f6b4f", fs=8.2)
box(3.7, 5.5, 2.6, 1.9,
    "Active comparator\n\nmemantine\n21,093\n\n(within-class\nNMDA antagonist)", fc="#fbf3e2", ec="#8a6d2f", fs=8.2)
box(6.9, 5.5, 2.6, 1.9,
    "Drug negative\ncontrols\n\nmetformin\natorvastatin\n\n(each vs\nmemantine)", fc="#eee9f3", ec="#5d4a7a", fs=8.2)

ax.text(5.0, 4.9,
    "Arms are not mutually exclusive partitions of the cohort; co-reported cases were assigned to\n"
    "the exposure arm (exposure and comparator kept mutually exclusive). Endpoint (17 MedDRA PTs)\n"
    "and 2x2 contingency counts per comparison are in Tables 1-3 and Supplementary Tables S1-S4.",
    ha="center", va="top", fontsize=7.1, color="#444444", style="italic")

import os as _os
_out_dir = _os.environ.get("FAERS_FIG_DIR", _os.path.dirname(_os.path.abspath(__file__)))
_d = _os.path.join(_out_dir, "Figure1_participant_flow")
fig.savefig(_d+".png", dpi=600, bbox_inches="tight", facecolor="white")
fig.savefig(_d+".pdf", bbox_inches="tight", facecolor="white")
fig.savefig(_d+".eps", bbox_inches="tight", facecolor="white")
try:
    fig.savefig(_d+".tiff", dpi=600, bbox_inches="tight", facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    print("tiff OK")
except Exception as e:
    print("tiff FAILED:", e)
print("wrote %s.{png,pdf,eps%s}" % (_d, ",tiff" if _os.path.exists(_d + ".tiff") else ""))
