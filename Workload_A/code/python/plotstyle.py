"""Shared plot style: matches the dark MATLAB figures used in the mid deck."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = {"amf": "#3A9AE8", "kelly": "#E2702A", "rao": "#E8D35A",
     "cv": "#D8D8D8", "th": "#FFFFFF", "grey": "#8A8A8A",
     "c4": "#7EC850", "c5": "#C77DDB"}
TEST_COLORS = [C["amf"], C["kelly"], C["rao"]]
TEST_NAMES = ["AMF (Wald)", "Kelly (GLRT)", "Rao"]
BG = "#121212"


def setup():
    plt.rcParams.update({
        "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG,
        "axes.edgecolor": "#BBBBBB", "axes.labelcolor": "#E6E6E6",
        "xtick.color": "#CCCCCC", "ytick.color": "#CCCCCC", "text.color": "#E6E6E6",
        "axes.grid": True, "grid.color": "#3A3A3A", "grid.linewidth": 0.6,
        "grid.linestyle": "-", "axes.titlesize": 11, "axes.labelsize": 11,
        "xtick.labelsize": 9.5, "ytick.labelsize": 9.5,
        "legend.facecolor": "#1C1C1C", "legend.edgecolor": "#555555",
        "legend.fontsize": 8.5, "legend.labelcolor": "#E6E6E6",
        "lines.linewidth": 1.6, "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
    })


def save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
