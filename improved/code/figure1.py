"""Figure 1 of the paper (page 12) from Proposition 1, and the page 11 ratio of Nash to cooperative automation."""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def rates(N, s, l, k):
    """Proposition 1 (pages 9 and 10): Nash and cooperative automation rates."""
    a_ne = np.clip((s - l / N) / k, 0.0, 1.0)
    a_co = np.clip((s - l) / k, 0.0, 1.0)
    return a_ne, a_co


def _f(v):
    return float(v) if v not in ("", None) else None


def read_spec(spec_path):
    with open(spec_path, newline="") as f:
        return {r["panel"]: r for r in csv.DictReader(f, delimiter="\t")}


def panel(r, key, NN, YY):
    """s, l, k, the wedge and the y label of one panel of Figure 1 on the grid (NN, YY)."""
    w, k = _f(r["w"]), _f(r["k"])
    if key == "a":
        lam, eta = _f(r["lambda"]), _f(r["eta"])
        s, l = YY, lam * (1 - eta) * w + 0 * YY
        ylabel = "Per-task cost saving s"
    elif key == "b":
        c = _f(r["c"])
        s, l = (w - c) + 0 * YY, YY
        ylabel = "Demand loss l"
    else:
        c, lam = _f(r["c"]), _f(r["lambda"])
        s, l = (w - c) + 0 * YY, lam * (1 - YY) * w
        ylabel = "Income replacement eta"
    a_ne, a_co = rates(NN, s, l, k)
    return s, l, k, a_ne - a_co, ylabel


def run(spec_path, out_dir):
    spec = read_spec(spec_path)
    Ns = np.linspace(1.0, 7.0, 601)
    ys = np.linspace(0.0, 1.0, 501)
    NN, YY = np.meshgrid(Ns, ys)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for ax, key in zip(axes, ("a", "b", "c")):
        s, l, k, wedge, ylabel = panel(spec[key], key, NN, YY)
        ax.imshow(wedge, origin="lower", extent=(1, 7, 0, 1), aspect="auto", cmap="Greys", vmin=0, vmax=0.5)
        with np.errstate(divide="ignore", invalid="ignore"):
            nstar = np.where(s[:, 0] > 0, l[:, 0] / s[:, 0], np.inf)
        keep = (nstar >= 1) & (nstar <= 7)
        ax.plot(nstar[keep], ys[keep], "k--", lw=1.2, label="N = N*")
        ax.set_xlim(1, 7); ax.set_ylim(0, 1)
        ax.set_xlabel("Number of firms N"); ax.set_ylabel(ylabel); ax.set_title(f"({key})")
        ax.legend(loc="upper right", fontsize=8)
    fig.suptitle("Over-automation wedge aNE - aCO, redrawn from Proposition 1 (white 0, black 0.50 or more)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "figure1.png"), dpi=130)
    plt.close(fig)

    r = spec["twice"]
    w, c, lam, eta, k = (_f(r[x]) for x in ("w", "c", "lambda", "eta", "k"))
    s, l = w - c, lam * (1 - eta) * w
    a_ne, a_co = rates(1e9, s, l, k)
    return float(a_ne / a_co)
