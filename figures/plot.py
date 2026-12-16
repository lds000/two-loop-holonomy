"""Draw the marked spectral fiber and the predicted response of the two networks."""

from pathlib import Path
import csv
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
NAVY, TEAL, RUST, GREY = "#102F48", "#007570", "#B4441D", "#466578"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": NAVY,
        "axes.labelcolor": NAVY,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#A8BAC2",
        "pdf.fonttype": 42,
    }
)


def save(fig, name):
    for ext in ("pdf", "png"):
        metadata = (
            {"CreationDate": None, "Creator": "Matplotlib"} if ext == "pdf" else {}
        )
        fig.savefig(
            HERE / f"{name}.{ext}",
            dpi=220,
            bbox_inches="tight",
            pad_inches=0.09,
            facecolor="white",
            metadata=metadata,
        )
    plt.close(fig)


def fiber():
    fig, (g, ax) = plt.subplots(
        1,
        2,
        figsize=(8.0, 2.55),
        gridspec_kw={"width_ratios": [0.82, 1.18], "wspace": 0.35},
    )
    g.set_title(
        "A   The marked graph", loc="left", color=NAVY, weight="bold", size=11, pad=12
    )
    g.set_xlim(-1.38, 1.38)
    g.set_ylim(-1.2, 1.2)
    g.axis("off")
    xy = np.array([(0, 0), (-1, 0.78), (-1, -0.78), (1, 0.78), (1, -0.78)])
    for i, j, k in [
        (0, 1, GREY),
        (1, 2, GREY),
        (2, 0, TEAL),
        (0, 3, GREY),
        (3, 4, GREY),
        (4, 0, RUST),
    ]:
        g.plot(*xy[[i, j]].T, color=k, lw=1.8)
        a, b = xy[i], xy[j]
        g.annotate(
            "",
            a + 0.59 * (b - a),
            a + 0.40 * (b - a),
            arrowprops={
                "arrowstyle": "-|>",
                "color": k,
                "lw": 1.6,
                "mutation_scale": 12,
            },
        )
    for j, (a, b) in enumerate(xy):
        g.scatter([a], [b], s=295, color=NAVY, edgecolors="white", zorder=4)
        g.text(
            a,
            b,
            str(j),
            ha="center",
            va="center",
            color="white",
            size=9,
            weight="bold",
            zorder=5,
        )
    for x, label, color in [(-0.45, "$A$", TEAL), (0.45, "$B$", RUST)]:
        g.text(x, -0.73, label, color=color, ha="center", size=15)
    g.text(
        0, 1.08, "Identity on the four gray links", ha="center", size=8.8, color=GREY
    )
    ax.set_title(
        "B   One spectrum, a circle of pairs",
        loc="left",
        size=11,
        weight="bold",
        pad=12,
    )
    x = np.linspace(0.5, 1, 451)
    ax.plot(x, 1 - 4 * (1 - x) * (x - 0.5), color=TEAL, lw=2.35)
    ax.plot(x, np.ones_like(x), color=TEAL, lw=2.35)
    ax.scatter([0.5, 1], [1, 1], color=NAVY, marker="s", s=42, zorder=4)
    ax.scatter([0.75, 0.75], [1, 0.75], color=RUST, marker="D", s=56, zorder=4)
    ax.scatter([0.6], [1], color="white", edgecolor=TEAL, s=42, lw=1.6, zorder=5)
    ax.text(0.6, 1.027, "Dense example", ha="center", color=TEAL, size=8.6)
    ax.text(
        0.75, 0.902, "Every other point", ha="center", color=TEAL, size=9, weight="bold"
    )
    ax.text(0.75, 0.873, "generates a dense group", ha="center", color=TEAL, size=8.5)
    for a in (0.5, 1):
        ax.text(a, 0.939, "8", ha="center", color=NAVY, weight="bold")
    for b in (1.023, 0.783):
        ax.text(0.75, b, "12", ha="center", color=RUST, weight="bold")
    ax.set(
        ylim=(0.712, 1.072),
        xlim=(0.465, 1.035),
        xticks=[0.5, 0.6, 0.75, 0.9, 1],
        yticks=[0.75, 0.875, 1],
    )
    ax.set_yticklabels(["0.75", "0.875", "1"])
    ax.set_xticklabels(["0.5", "0.6", "0.75", "0.9", "1"])
    ax.set_xlabel(r"Loss $x=P_A$")
    ax.set_ylabel(r"Loss $z=P_{BA}$", labelpad=1)
    ax.tick_params(labelsize=8.6)
    save(fig, "fiber")


def modes():
    with (HERE.parent / "lab" / "ideal_modes.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    fig, axes = plt.subplots(
        1, 2, figsize=(8.0, 2.45), sharey=True, gridspec_kw={"wspace": 0.18}
    )
    for i, ax in enumerate(axes):
        ax.set_title(
            ("A   Equal weights", "B   Left weights doubled")[i],
            weight="bold",
            size=11,
            loc="left",
            pad=9,
        )
        for k, color, marker in [("finite", RUST, "o"), ("dense", TEAL, "x")]:
            e = [
                float(v["lambda"])
                for v in rows
                if v["network"] == k and int(v["left_weight"]) == i + 1
            ]
            assert len(e) == 20
            ax.plot(
                range(1, 21),
                e,
                color=color,
                marker=marker,
                ms=6.6 if marker == "o" else 4.5,
                markerfacecolor="none",
                markeredgewidth=1.35,
                linestyle="none",
                label="Order 12" if k == "finite" else "Dense",
            )
        ax.set_xticks([1, 5, 10, 13, 16, 20])
        ax.set_xlim(0.15, 20.85)
        ax.grid(axis="y", color="#DEE8ED", lw=0.7)
        ax.set_xlabel("Index including multiplicities", size=9)
        ax.tick_params(labelsize=8.5)
    axes[0].set_ylabel(r"Eigenvalue $\lambda$")
    axes[0].legend(
        frameon=False,
        loc="upper left",
        fontsize=9,
        ncol=2,
        handletextpad=0.15,
        columnspacing=0.7,
    )
    axes[1].annotate(
        r"$\Delta\lambda_{13}=0.32824$",
        xy=(13, 4.6),
        xytext=(1, 6.9),
        fontsize=9.3,
        arrowprops={"arrowstyle": "->", "color": GREY},
    )
    save(fig, "response")


if __name__ == "__main__":
    fiber()
    modes()
