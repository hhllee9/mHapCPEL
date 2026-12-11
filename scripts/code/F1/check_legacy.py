"""Errors of the mHapCPEL closed-form functions behind Figure 1 (Stat_para/Statistics_Parameters.py) against
the exact values, on the grid of Figure 1: value of mHapCPEL minus exact value for each metric, for the
version of 2026-07-01 (72e636a) and the current one (6d8e3eb); third row, only if <res>/march_draft_digitized.npz
exists: the values drawn in the March 2026 draft (read back from its pixel colours by an internal script,
not included, as the draft is not public) minus the exact values, per pixel.

Inputs: <res>/exact_grid.npz, <res>/legacy_72e636a.npz, <res>/legacy_6d8e3eb.npz (landscape.py)
Usage (from scripts/, env cpel): python code/F1/check_legacy.py results/F1_landscape <out_prefix>
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import Normalize, SymLogNorm  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import f1lib  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "pdf.fonttype": 42})
NAMES = ["MML", "PDR", "CHALM", "NME", "MCR"]
TAGS = [("72e636a", "mHapCPEL 72e636a (2026-07-01)"), ("6d8e3eb", "mHapCPEL 6d8e3eb (current)")]


def main(res, prefix):
    ex = np.load(os.path.join(res, "exact_grid.npz"))
    dig_path = os.path.join(res, "march_draft_digitized.npz")
    nrow = 3 if os.path.exists(dig_path) else 2
    fig, axes = plt.subplots(nrow, 5, figsize=(7.2, 1.65 * nrow), constrained_layout=True)
    norm = SymLogNorm(linthresh=1e-6, vmin=-0.1, vmax=0.1, base=10)
    for r, (tag, label) in enumerate(TAGS):
        lg = np.load(os.path.join(res, f"legacy_{tag}.npz"))
        A, B = np.meshgrid(lg["alpha"], lg["beta"])
        exact = {k: np.empty_like(A) for k in NAMES}       # float64 (exact_grid.npz is stored as float32)
        for i0 in range(0, A.shape[0], 200):
            m = f1lib.exact_metrics(A[i0:i0 + 200], B[i0:i0 + 200])
            for k in NAMES:
                exact[k][i0:i0 + 200] = m[k]
        for c, k in enumerate(NAMES):
            err = lg[k] - exact[k]
            ax = axes[r, c]
            im1 = ax.imshow(err, origin="lower", extent=(-8, 8, -8, 8), cmap="RdBu_r", norm=norm,
                           interpolation="nearest", rasterized=True)
            ax.set_xticks(range(-8, 9, 4))
            ax.set_yticks(range(-8, 9, 4))
            ax.tick_params(length=2, pad=1.5, labelsize=6)
            if r == 0:
                ax.set_title(k, fontsize=8)
            if r == nrow - 1:
                ax.set_xlabel(r"$\alpha$", labelpad=1)
            if c == 0:
                ax.set_ylabel(f"{label}\n" + r"$\beta$", labelpad=1, fontsize=6.5)
            ax.text(0.03, 0.03, f"max |err| {np.nanmax(np.abs(err)):.1e}", transform=ax.transAxes, fontsize=5.5,
                    color="black", va="bottom", ha="left",
                    bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.8))
    if nrow == 3:
        dg = np.load(dig_path)
        for c, k in enumerate(NAMES):
            ax = axes[2, c]
            err = dg[k]
            im3 = ax.imshow(err, origin="upper", extent=(dg["alpha"][0], dg["alpha"][-1], dg["beta"][-1], dg["beta"][0]),
                            cmap="RdBu_r", norm=Normalize(-0.1, 0.1), interpolation="nearest", rasterized=True)
            ax.set_xlim(-8, 8)
            ax.set_ylim(-8, 8)
            ax.set_xticks(range(-8, 9, 4))
            ax.set_yticks(range(-8, 9, 4))
            ax.tick_params(length=2, pad=1.5, labelsize=6)
            ax.set_xlabel(r"$\alpha$", labelpad=1)
            if c == 0:
                ax.set_ylabel("March 2026 draft, digitized\n" + r"$\beta$", labelpad=1, fontsize=6.5)
            ax.text(0.03, 0.03, f"max |err| {np.nanmax(np.abs(err)):.2f}", transform=ax.transAxes, fontsize=5.5,
                    va="bottom", ha="left", bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.8))
    cb = fig.colorbar(im1, ax=axes[:2], shrink=0.8, ticks=[-0.1, -1e-3, -1e-5, 0, 1e-5, 1e-3, 0.1])
    cb.set_label("computed minus exact\n(symmetric log scale)", fontsize=6.5)
    cb.ax.tick_params(labelsize=6)
    if nrow == 3:
        cb3 = fig.colorbar(im3, ax=axes[2], shrink=0.9, ticks=[-0.1, -0.05, 0, 0.05, 0.1])
        cb3.set_label("drawn minus exact\n(linear scale)", fontsize=6.5)
        cb3.ax.tick_params(labelsize=6)
    fig.savefig(f"{prefix}.pdf", dpi=300)
    fig.savefig(f"{prefix}.png", dpi=300)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
