"""Illustration of lower and upper transfer comparisons; lines are numerical."""

from modal import modal
import numpy as np
import matplotlib.pyplot as plt

navy, teal, rust = "#152f4b", "#057568", "#ad4721"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": navy,
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "axes.edgecolor": "#bccece",
    }
)
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4))
for i, (low, high, eta, label) in enumerate(
    [
        (449, 450, 0, "A    Matched bulk thresholds"),
        (488, 492, 1 / 40000, "B    Small positive detuning"),
    ]
):
    ax = axes[i]
    a = np.linspace(low - 3, high + 3, 140)
    y = np.array([[0.3 * modal(t, 40, eta, 16, hi) for t in a] for hi in [False, True]])
    ax.fill_between(a, y[0], y[1], color="#c4e6e1")
    ax.plot(a, y[0], color=teal, lw=1.8)
    ax.plot(a, y[1], color=teal, lw=1.8)
    ax.axhline(1, color=navy, ls="--", lw=1)
    ax.annotate(
        "Odd mode", xy=(0.04, 0.85), xycoords="axes fraction", color=teal, weight="bold"
    )
    ax.annotate(
        "No odd mode",
        xy=(0.65, 0.10),
        xycoords="axes fraction",
        color=rust,
        weight="bold",
    )
    for z, hi, col in [(low, True, rust), (high, False, teal)]:
        t = 0.3 * modal(z, 40, eta, 16, hi)
        ax.scatter(z, t, color=col, edgecolors="white", zorder=5, s=60)
        ax.annotate(
            str(z),
            xy=(z, t),
            xytext=(5, -28) if hi else (-23, 26),
            textcoords="offset points",
            color=col,
            weight="bold",
        )
    ax.set_title(label, loc="left", color=navy, fontsize=13, weight="bold", pad=12)
    ax.set_xlim(a[0], a[-1])
    ax.ticklabel_format(axis="y", useOffset=False)
    ax.set_xlabel("Scaled half-width  a")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylim(0.994, 1.006)
    ax.set_yticks([0.994, 0.997, 1, 1.003, 1.006])
axes[0].set_ylabel("Odd-mode test")
fig.tight_layout(pad=1.45)
fig.savefig("width.png", dpi=180)
