"""Shared figure style for the mortality plots (imported by the plot scripts through snakemake.scriptdir)."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

# Categorical palette in fixed order (validated: adjacent CVD and normal-vision separation pass)
PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TEXT, TEXT2, GRID, REFERENCE = "#191919", "#666666", "#e6e6e6", "#9c9c9c"
# Fixed colour per region, used by every regional figure (user choice 2026-12-04)
REGION_COLOURS = {"North": "#8AC926", "Northeast": "#FF595E", "Center-West": "#FFCA3A",
                  "Southeast": "#1982C4", "South": "#6A4C93"}
# Diverging heatmap colours (user choice 2026-12-04): data minimum, zero, data maximum
HEATMAP = ["#1207A3", "#FFFEFE", "#BB0103"]
HEATMAP_NA = "#d9d9d9"   # cells without a value (not white: white means 0)
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]

# Resolution of every saved figure (PNG); project default 300 dpi (user decision 2026-12-05, was 600)
DPI = 300

THOUSANDS = FuncFormatter(lambda v, _: f"{v:,.0f}")


def apply():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "text.color": TEXT,
        "axes.labelcolor": TEXT2, "xtick.color": TEXT2, "ytick.color": TEXT2,
        "axes.edgecolor": "#bdbdbd", "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "axes.grid.axis": "y", "grid.color": GRID, "grid.linewidth": 0.8,
        "axes.titleweight": "bold", "axes.titlesize": 12, "axes.titlelocation": "left",
    })


def title(ax, text, subtitle):
    """Bold title with a grey subtitle line under it."""
    ax.set_title(text, pad=22)
    ax.text(0, 1.01, subtitle, transform=ax.transAxes, fontsize=9, color=TEXT2, va="bottom")
