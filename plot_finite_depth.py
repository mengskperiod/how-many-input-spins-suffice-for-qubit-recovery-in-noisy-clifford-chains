from pathlib import Path
import csv

from finite_depth import canonical_column

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

BASE = Path(__file__).resolve().parent
SERIES = {
    "U_H_1": (r"$U_{H}$, one site (optimal)", "#333B43", (0, (4.8, 2.2)), "o"),
    "U_HS_1": (r"$U_{HS}$, one site (optimal)", "#006A99", "-", "D"),
    "U_H_3": (r"$U_{H}$, three sites (code)", "#A94618", (0, (5.4, 1.6, 1.15, 1.6)), "s"),
}


def read_results(name, coordinate):
    with (BASE / name).open(newline="") as src:
        reader = csv.DictReader(src)
        reader.fieldnames = [canonical_column(name) for name in reader.fieldnames]
        rows = list(reader)
    return ([int(row[coordinate]) for row in rows],
            {key: [float(row[key]) for row in rows] for key in SERIES})


def curves(ax, x, ys):
    lines = []
    for key, (label, color, pattern, marker) in SERIES.items():
        line, = ax.plot(x, ys[key], label=label, color=color, linestyle=pattern,
                        linewidth=1.65, solid_capstyle="round", zorder=3)
        lines.append(line)
    ax.axhline(0.5, color="#747B80", linestyle=(0, (1.4, 2.3)),
               linewidth=0.85, zorder=1)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#677178")
    ax.tick_params(axis="both", length=3, width=0.65, color="#677178",
                   pad=3, labelsize=8)
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    return lines


def draw():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
                         "mathtext.fontset": "dejavusans", "axes.linewidth": .7,
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    t, moderate = read_results("moderate.csv", "t")
    n, dyadic = read_results("dyadic.csv", "n")
    assert t == list(range(64, 128)) and n == list(range(1, 321))
    band = [step for i, step in enumerate(t) if moderate["U_H_1"][i] <= .5
            and min(moderate["U_HS_1"][i], moderate["U_H_3"][i]) > .5]
    assert band == list(range(77, 83))
    witness = next(i for i in range(len(n)) if dyadic["U_H_1"][i] <= .5
                   and min(dyadic["U_HS_1"][i], dyadic["U_H_3"][i]) > .5)
    assert n[witness] == 278

    fig, (left, right) = plt.subplots(1, 2, figsize=(7.0, 2.68))
    fig.subplots_adjust(left=.089, right=.985, bottom=.178, top=.79, wspace=.24)
    handles = curves(left, t, moderate)
    curves(right, n, dyadic)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.53, 1.005),
               ncol=3, frameon=False, fontsize=8.4, handlelength=2.75,
               handletextpad=.55, columnspacing=1.65)
    left.set_title(r"(a)  Fixed noise, $T=64$, $c=1/32$", loc="left",
                   fontsize=9, pad=6)
    right.set_title(r"(b)  Dyadic depths, $c=1$", loc="left",
                    fontsize=9, pad=6)
    left.set_xlabel(r"Depth $t$")
    right.set_xlabel(r"Dyadic exponent $n$  ($t=T=2^n$)")
    left.set_ylabel("Bell fidelity")
    left.set_xlim(64, 127)
    left.set_xticks([64, 80, 96, 112, 127])
    # The band spans the integer bins that satisfy the three-way inequality.
    left.axvspan(band[0]-.5, band[-1]+.5, color="#E2E8DF", linewidth=0, zorder=0)
    left.set_ylim(.235, max(.71, max(y[0] for y in moderate.values())+.035))
    left.set_yticks([.25, .35, .50, .65])
    i = t.index(80)
    for key, (_, color, _, marker) in SERIES.items():
        left.plot(80, moderate[key][i], marker=marker, linestyle="none", ms=4.3,
                  markeredgewidth=.65, markeredgecolor="white", color=color, zorder=4)

    right.set_xlim(0, 320)
    right.set_xticks([1, 64, 128, 192, 256, 320])
    right.set_ylim(.235, 1.025)
    right.set_yticks([.25, .50, .75, 1])
    x, y = n[witness], dyadic["U_HS_1"][witness]
    right.plot(x, y, color=SERIES["U_HS_1"][1], marker="D", linestyle="none",
               ms=4.3, markeredgewidth=.65, markeredgecolor="white", zorder=4)
    right.annotate(r"$n=278$", xy=(x, y), xytext=(241, .715),
                   ha="center", va="center", size=8, color=SERIES["U_HS_1"][1],
                   arrowprops={"arrowstyle": "-", "color": SERIES["U_HS_1"][1],
                               "lw": .7, "shrinkA": 2, "shrinkB": 3})
    fig.savefig(BASE / "finite-depth.pdf", metadata={"CreationDate": None,
                                                    "ModDate": None})
    fig.savefig(BASE / "finite-depth-preview.png", dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    draw()

