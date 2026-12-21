"""Figures from observations and post-processing tables. No external data access."""

import os

os.environ.setdefault("MPLBACKEND", "Agg")
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.ticker import NullLocator

root = Path(__file__).resolve().parents[1]
D = root / "data"
F = root / "figures"
F.mkdir(exist_ok=True)
T = root / "tables"


def read(name, source=T):
    return pd.read_csv(source / (name + ".csv"))


def obj(name, source=T):
    return json.loads((source / (name + ".json")).read_text())


ink = "#16364b"
grey = "#50697c"
dim = "#8397a3"
border = "#c1cfd6"
grid = "#dfe7ea"
teal = "#007b72"
orange = "#b24c19"
blue = "#3169a6"
plum = "#8a547b"
pale = "#edf6f5"
cols = [blue, orange, teal]
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.35,
        "axes.labelcolor": ink,
        "axes.labelpad": 3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": ink,
        "axes.linewidth": 0.65,
        "axes.edgecolor": dim,
        "axes.axisbelow": True,
        "xtick.color": grey,
        "ytick.color": grey,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "axes.grid": False,
        "legend.fontsize": 7.65,
        "legend.frameon": False,
        "legend.handletextpad": 0.45,
        "legend.handlelength": 1.35,
        "legend.columnspacing": 1.45,
        "legend.borderpad": 0.15,
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "pdf.compression": 9,
        "lines.linewidth": 1.25,
        "lines.markersize": 4.7,
        "savefig.dpi": 360,
    }
)


def panel(a, letter, title, side=-0.165, dy=1.052):
    a.text(side, dy, letter, transform=a.transAxes, fontweight="bold", size=10.5, va="baseline")
    a.text(0.00, dy, title, transform=a.transAxes, fontweight="bold", size=8.9, va="baseline")
    a.grid(axis="y", color=grid, lw=0.55)


def save(f, name):
    f.savefig(F / (name + ".pdf"), metadata={"Title": name, "CreationDate": None})
    plt.close(f)


def tag(ax, x, y, text, dx, dy, color=ink):
    ax.annotate(
        text,
        (x, y),
        xytext=(dx, dy),
        textcoords="offset points",
        size=7.35,
        ha="left" if dx > 0 else "right",
        va="center",
        color=color,
        arrowprops=dict(arrowstyle="-", color=color, lw=0.6, shrinkA=1, shrinkB=3),
    )


def points(ax, x, y, chosen, legend=True):
    for mask, m, c, lab, size in [
        (~chosen, "o", dim, "Other pairs", 24),
        (chosen, "D", teal, "Both meet residual limits", 36),
    ]:
        ax.scatter(
            x[mask],
            y[mask],
            s=size,
            marker=m,
            color=c,
            edgecolors="white",
            linewidths=0.45,
            label=lab,
            zorder=3 + int(mask is chosen),
        )
    if legend:
        ax.legend(loc="lower left")


def overview():
    s = read("decisions")
    v = read("legacy", D).query("old_pass")
    h = obj("historical_counts")
    f, aa = plt.subplots(2, 2, figsize=(7.08, 5.18))
    f.subplots_adjust(left=0.09, right=0.987, top=0.917, bottom=0.119, hspace=0.65, wspace=0.33)
    a, b, c, d = aa.ravel()
    panel(a, "a", "Earlier positive labels  ·  15")
    for j, (_, r) in enumerate(v.sort_values("legacy_D").iterrows()):
        xx = np.array([0, 1]) + (j - 7) * 0.0105
        a.plot(
            xx,
            [r.legacy_D, r["one_0.20"]],
            "-o",
            ms=3.1,
            lw=0.79,
            color=blue if r.min_offset_eV > 0.4 else orange,
            alpha=0.80,
        )
    a.axhline(13, color=grey, ls="--", lw=0.85)
    a.text(
        0.99, 13.5, "13", ha="right", size=7.3, color=grey, transform=a.get_yaxis_transform()
    )
    a.set(
        ylabel="Response (eV Å$^{-1}$)",
        ylim=(0, 20),
        xlim=(-0.32, 1.32),
        xticks=[0, 1],
        xticklabels=["Γ splitting", "Mesh RMS"],
    )
    a.text(0.13, 17.2, "16.61", color=ink, weight="bold")
    a.text(0.55, 3.0, "5.05", color=ink, weight="bold")
    panel(b, "b", "First recorded hold  ·  89", side=-0.18)
    reasons = h["late_first_stops"]
    val = [reasons[x] for x in ("novelty", "budget", "products", "cost_review")] + [
        sum(reasons[x] for x in ("gate0_clock", "coordination", "COD"))
    ]
    labels = ["Novelty", "Budget", "Products", "Cost review", "Other"]
    b.grid(False)
    b.tick_params(left=False)
    b.barh(np.arange(5), val, color=[teal, blue, dim, dim, dim], height=0.63)
    for i, (n, lab) in enumerate(zip(val, labels)):
        b.text(-1, i, lab, ha="right", va="center", size=7.5)
        b.text(n + 1, i, str(n), va="center", size=8)
    b.set(
        xlim=(-21, 49),
        xticks=[0, 10, 20, 30, 40],
        yticks=[],
        xlabel="Plans without a candidate launch",
    )
    b.set_ylim(4.6, -0.6)
    b.spines["left"].set_visible(False)
    b.spines["bottom"].set_bounds(0, 43)
    panel(c, "c", "Later screen  ·  66 static matches")
    c.set_yscale("log")
    c.yaxis.set_minor_locator(NullLocator())
    c.axvspan(55, 120, color=pale)
    c.axvline(180, ls=":", lw=1, color=grey)
    c.axhline(0.03, ls="--", lw=0.95, color=grey)
    c.set(
        xlim=(52, 390),
        ylim=(0.001, 1.95),
        xticks=[80, 120, 180, 240, 300, 360],
        yticks=[0.001, 0.01, 0.1, 1],
        yticklabels=[".001", ".01", ".1", "1"],
        xlabel=r"Archived $\Delta F$ (meV atom$^{-1}$)",
        ylabel=r"Max. force (eV Å$^{-1}$)",
    )
    for n, m, color, sz, lab in [
        (0, "x", dim, 19, "Held"),
        (1, "o", teal, 19, "Stage A"),
        (2, "D", orange, 31, "Stage B"),
    ]:
        sub = s[(s.passed_A + s.passed_B) == n].dropna(subset=["force"])
        c.scatter(
            sub.F_meV_atom,
            sub.force,
            marker=m,
            color=color,
            s=sz,
            edgecolors="white" if n else None,
            linewidths=0.5 if n else 1,
            zorder=3 + n,
            label=lab,
        )
    for key, offset in [("T674", (12, 2)), ("T670", (-10, 32)), ("T723", (15, -7))]:
        row = s[s.id == key].iloc[0]
        tag(c, row.F_meV_atom, row.force, key, *offset, orange)
    c.legend(loc="lower right", fontsize=7, borderaxespad=0.2)
    panel(d, "d", "Solver time  ·  67 designs", side=-0.18)
    x = np.arange(len(s)) + 1
    y = s.attempt_sum_s / 60
    d.bar(
        x,
        y,
        width=0.86,
        color=np.select([s.passed_B == 1, s.passed_A == 1], [orange, teal], dim),
    )
    d.axhline(y.median(), color=ink, ls="--", lw=0.85)
    d.set(
        xlim=(-0.2, 68.6),
        ylim=(0, 192),
        xticks=[1, 12, 24, 36, 48, 60, 67],
        xlabel="Design in launch order",
        ylabel="Sum of attempts (min)",
    )
    d.text(
        0.025,
        0.92,
        "Median 31.0 min",
        transform=d.transAxes,
        fontsize=7.55,
        va="top",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8},
    )
    save(f, "screen")


def controls():
    f, (a, b) = plt.subplots(1, 2, figsize=(7.08, 2.9))
    f.subplots_adjust(left=0.095, right=0.976, top=0.865, bottom=0.269, wspace=0.36)
    p = read("control_DOS")
    q = p.passes_both == 1
    panel(a, "a", "In-plane response", side=-0.195)
    panel(b, "b", "Electronic response", side=-0.19)
    x = p["delta_0.005"]
    y = p["delta_0.015"]
    a.axhline(0, color=ink, lw=0.85, ls="--")
    a.axvline(0, color=ink, lw=0.65)
    points(a, p.delta_a_pct, x, q, False)
    a.set(
        xlim=(-2.48, 0.11),
        ylim=(-0.82, 0.75),
        xlabel=r"Equivalent length change (%)",
        ylabel=r"$\Delta N$ at 0.005 Ry",
        xticks=[-2, -1.5, -1, -0.5, 0],
    )
    b.fill_between([-0.78, 0], [0, 0], [0.28, 0.28], color="#fbefe7", zorder=-2)
    b.fill_between([0, 0.58], [-0.25, -0.25], [0, 0], color="#fbefe7", zorder=-2)
    b.axhline(0, color=grey, lw=0.8)
    b.axvline(0, color=grey, lw=0.8)
    points(b, x, y, q, False)
    b.set(
        xlim=(-0.78, 0.58),
        ylim=(-0.25, 0.28),
        xlabel=r"$\Delta N$ at 0.005 Ry",
        ylabel=r"$\Delta N$ at 0.015 Ry",
    )
    for key, xy in [("T674", (19, -13)), ("T689", (-19, 7)), ("T696", (-41, 14))]:
        mask = p.id == key
        tag(b, x[mask].iloc[0], y[mask].iloc[0], key, *xy)
    handles, labels = a.get_legend_handles_labels()
    f.legend(
        handles + [Patch(color="#fbe9dd")],
        labels + ["Sign change"],
        loc="lower center",
        ncols=3,
        bbox_to_anchor=(0.5, 0.006),
    )
    save(f, "controls")


def smearing():
    f = plt.figure(figsize=(7.08, 4.95))
    a = f.add_axes([0.092, 0.562, 0.39, 0.347])
    b = f.add_axes([0.588, 0.562, 0.39, 0.347])
    c = f.add_axes([0.092, 0.13, 0.886, 0.247])
    panel(a, "a", "Maximum by structure  ·  27", side=-0.176)
    panel(b, "b", "T723  ·  axial rank pair", side=-0.195)
    panel(c, "c", "T723  ·  contribution of the axial splitting", side=-0.078, dy=1.098)
    maxima = read("candidate_maxima")
    a.plot([2, 9], [2, 9], ls=":", color=grey, lw=0.95)
    for v in (a.axvline, a.axhline):
        v(7, ls="--", color=orange, lw=0.85)
    a.set(
        xlim=(2, 9),
        ylim=(2, 9),
        xlabel=r"$D_{\rm max}$ at 0.005 Ry",
        ylabel=r"$D_{\rm max}$ at 0.015 Ry",
        xticks=[2, 4, 6, 7, 9],
        yticks=[2, 4, 6, 7, 9],
    )
    for i, r in maxima.iterrows():
        a.scatter(
            r.narrow_max,
            r.broad_max,
            s=32 if r.id == "T723" else 22,
            marker="D" if r.id == "T723" else "o",
            facecolor=orange
            if r.id == "T723"
            else (teal if r.narrow_key == r.broad_key else "white"),
            zorder=3,
            edgecolors=orange if r.id == "T723" else teal,
            lw=0.85,
        )
        if r.id in ("T723", "T722"):
            tag(
                a, r.narrow_max, r.broad_max, r.id, *((-5, 16) if r.id == "T723" else (-16, 16))
            )
    data = np.load(D / "spectra.npz")
    E = data["T723_01_E"][:, 0, :]
    assert np.linalg.norm(data["T723_01_kw"][0, :2]) < 1e-6
    for idx, j in enumerate([2, 0, 1]):
        for band, color in [(20, blue), (21, orange), (22, dim)]:
            if idx == 1 and band == 21:
                continue
            b.plot(
                [idx - 0.245, idx + 0.245],
                [E[j, band]] * 2,
                color=teal if idx == 1 and band == 20 else color,
                lw=2.3,
                solid_capstyle="butt",
            )
    b.axhline(0, ls="--", lw=0.8, color=ink)
    b.text(1, 0.014, r"$E_{\rm F}$", ha="center", size=7.5)
    b.text(1, -0.135, "−99.5 meV", ha="center", va="top", color=teal, size=7.6)
    b.text(1, 0.148, "rank 23", ha="center", size=7.4, color=grey)
    b.annotate(
        "",
        xy=(2, -0.023),
        xytext=(2, -0.276),
        arrowprops=dict(arrowstyle="<->", color=grey, lw=0.9),
    )
    b.set(
        xticks=[0, 1, 2],
        xticklabels=[r"$-h$", "Neutral", r"$+h$"],
        ylabel="Energy (eV)",
        yticks=[-0.3, -0.2, -0.1, 0, 0.1, 0.2],
        ylim=(-0.32, 0.236),
        xlim=(-0.45, 2.45),
        xlabel="Frozen displacement",
    )
    sweep = read("axial_sweep").query("width_Ry>=0.002")
    c.set(
        ylim=(0, 14.6),
        ylabel=r"$D_{\rm axial}$ (eV Å$^{-1}$)",
        xlabel="Fermi derivative width (mRy)",
        xlim=(1.8, 25.2),
        xticks=[2, 5, 10, 15, 20, 25],
    )
    c.axhline(7, color=orange, ls="--", lw=0.8)
    c.plot(sweep.width_Ry * 1000, sweep.D_contribution, color=teal, lw=1.65)
    for w, offset in [(5, (9, 10)), (15, (8, 9))]:
        y = sweep[np.isclose(sweep.width_Ry, w / 1000)].D_contribution.iloc[0]
        c.plot(w, y, "o", color=teal, ms=5.4)
        c.vlines(w, 0, y, ls=":", color=grey, lw=0.8)
        tag(c, w, y, f"{y:.2f}", *offset)
    c.text(
        0.985,
        0.87,
        "Fixed spectra and chemical potential",
        va="top",
        ha="right",
        transform=c.transAxes,
        color=grey,
        size=7.6,
    )
    save(f, "smearing")


def phonons():
    f, (a, b, c) = plt.subplots(
        1, 3, figsize=(7.08, 2.78), gridspec_kw={"width_ratios": [1.1, 1, 0.87]}
    )
    f.subplots_adjust(left=0.101, right=0.983, top=0.836, bottom=0.294, wspace=0.50)
    panel(a, "a", r"B$_4$ stack at $M$", side=-0.33, dy=1.121)
    panel(b, "b", "T724  ·  stress", side=-0.29, dy=1.121)
    panel(c, "c", r"T724  ·  $Z$ path", side=-0.31, dy=1.121)
    modes = obj("mode_checks")
    xs = np.arange(3)
    freq = [modes[k]["nu"] for k in ["W_old", "W_alt", "W_M2"]]
    v = [modes[k]["nearest_wn"] for k in ["W_old", "W_alt"]]
    a.axhline(0, lw=0.83, color=grey)
    a.vlines(xs[:2], freq[:2], v, color=dim, lw=1.1)
    a.plot(xs[:2], freq[:2], "o", mec=blue, mfc="white", mew=1.2, ms=5.3, label="Lowest")
    a.scatter(xs[:2], v, c=teal, marker="D", s=20, label="Matched", zorder=4)
    a.scatter([2], freq[2], marker="D", color=orange, s=26)
    a.set(
        ylabel=r"Signed frequency (cm$^{-1}$)",
        xticks=xs,
        xticklabels=["PBE\n6×6×2", "PBEsol\n6×6×2", "PBE\n8×8×2"],
        ylim=(-175, 280),
        xlim=(-0.49, 2.49),
        yticks=[-100, 0, 100, 200],
    )
    a.tick_params(axis="x", labelsize=7.1)
    a.legend(loc="lower left", fontsize=6.85, handletextpad=0.2, borderaxespad=0.1)
    g = read("grid_checks")
    g = g[g.run.str.contains("ktest|phbase_662")].copy()
    g["m"] = g.mesh.str.split().str[0].astype(int)
    g = g.sort_values("m")
    b.set(
        xlim=(4.9, 13),
        ylim=(0, 0.87),
        xticks=g.m,
        yticks=[0, 0.2, 0.4, 0.6, 0.8],
        xlabel=r"$m$ in $m\!\times\!m\!\times\!2$",
        ylabel="Max. stress (GPa)",
    )
    b.axhline(0.3, ls="--", lw=0.85, color=grey)
    b.bar(g.m, g.max_stress, color=np.where(g.max_stress > 0.30, orange, teal), width=0.73)
    b.annotate(
        "0.008",
        xy=(8, g[g.m == 8].max_stress.iloc[0]),
        xytext=(7.54, 0.105),
        ha="center",
        color=teal,
        fontsize=7.45,
    )
    z = obj("Z_projections")
    u = np.array([0] + [v["u_A"] for v in z.values()])
    E = np.array([0] + [v["energy_meV_24atoms"] for v in z.values()])
    xx = np.linspace(0, 0.101)
    c.plot(xx, E[1] * (xx / u[1]) ** 2, color=blue, ls="--", lw=0.95)
    c.scatter(u, E, marker="o", s=24, c=teal, zorder=3)
    c.set(
        xticks=[0, 0.04, 0.1],
        xticklabels=["0", "0.04", "0.10"],
        xlabel=r"Step $u$ (Å)",
        ylabel=r"$\Delta F$ (meV per cell)",
        xlim=(-0.009, 0.112),
        ylim=(-2.5, 55),
    )
    c.text(0.071, 46, "48.03", ha="center", color=ink, size=7.45)
    c.text(0.031, 13, "7.77", ha="center", color=ink, size=7.45)
    save(f, "phonons")


def temperatures():
    f, (a, b) = plt.subplots(1, 2, figsize=(7.08, 3.42))
    f.subplots_adjust(left=0.088, right=0.984, top=0.878, bottom=0.29, wspace=0.258)
    d = read("harmonic_estimates")
    panel(a, "a", "Mode sum", side=-0.17)
    panel(b, "b", "Allen–Dynes estimate", side=-0.174)
    for k, title, mark, col, ls in [
        ("S2_PBE", "LiMg S2  ·  PBE", "o", teal, "-"),
        ("S2_PBEsol", "LiMg S2  ·  PBEsol", "s", teal, "--"),
        ("O3_PBEsol", "NaMg O3  ·  PBEsol", "^", orange, "-"),
        ("BC_PBE", "BC  ·  PBE", "D", blue, "-"),
    ]:
        s = d[d.system == k]
        xx = s.width_Ry * 1000
        a.plot(
            xx,
            s.lam,
            marker=mark,
            color=col,
            ls=ls,
            lw=1.06,
            ms=4.7,
            mfc="white" if mark == "s" else col,
            label=title,
        )
        b.fill_between(
            xx.to_numpy(), s.Tc10.to_numpy(), s.Tc13.to_numpy(), alpha=0.13, color=col, lw=0
        )
        b.plot(
            xx,
            s.Tc12,
            marker=mark,
            color=col,
            ls=ls,
            lw=1.06,
            ms=4.7,
            mfc="white" if mark == "s" else col,
        )
    for ax in (a, b):
        ax.axvline(15, color=grey, ls=":", lw=0.8)
        ax.set(
            xticks=[5, 10, 15, 20, 25, 30], xlabel="Summation width (mRy)", xlim=(3.95, 31.05)
        )
        ax.set_ylim(bottom=0)
    a.set_ylabel(r"$\lambda$")
    b.set_ylabel(r"$T_{\rm c}$ (K)")
    f.legend(
        *a.get_legend_handles_labels(),
        loc="lower center",
        ncols=2,
        bbox_to_anchor=(0.5, 0.009),
        fontsize=8.2,
    )
    save(f, "temperature")


def sensitivity():
    # Percentages are avoided because the last block has only seven members.
    f, (a, b) = plt.subplots(1, 2, figsize=(7.08, 3.01))
    f.subplots_adjust(left=0.08, right=0.982, top=0.837, bottom=0.25, wspace=0.285)
    panel(a, "a", "Chronological groups", side=-0.155, dy=1.085)
    panel(b, "b", "Residual force criterion", side=-0.156, dy=1.085)
    p = read("group_summary")
    a.bar(p.group, p.entries, width=0.727, color="#e2e9ed", label="Launched")
    a.bar(p.group, p.records, width=0.727, color=blue, label="Stage A")
    a.bar(p.group, p.R, width=0.727, color=teal, label="Stage A + residuals")
    a.set(
        yticks=[0, 3, 6, 9, 12],
        ylabel="Structures",
        xlabel="Group in launch order",
        ylim=(0, 13),
        xticks=p.group,
    )
    sen = read("residual_sensitivity")
    for val, m, k in [(0.3, "o", teal), (0.1, "s", orange)]:
        w = sen[sen.stress == val]
        b.plot(
            1000 * w.force,
            w.number,
            lw=1.3,
            marker=m,
            ms=4,
            label=f"{val:.1f} GPa",
            color=k,
            ls="-" if val == 0.3 else "--",
        )
    b.axvline(30, ls=":", color=grey, lw=0.86)
    b.set(
        ylim=(0, 40),
        ylabel="Stage A + residuals",
        xticks=[10, 30, 50, 100, 150],
        xlabel=r"Force cutoff (meV Å$^{-1}$)",
    )
    b.legend(loc="lower right")
    f.legend(
        *a.get_legend_handles_labels(), loc="lower center", ncols=3, bbox_to_anchor=(0.5, 0.001)
    )
    save(f, "residuals")


def sampling():
    a0 = read("energy_sampling").query("series == 'screen'")
    c = read("paired_refilling")
    f, (a, b) = plt.subplots(1, 2, figsize=(7.35, 3.12))
    f.subplots_adjust(left=0.085, right=0.976, top=0.84, bottom=0.203, wspace=0.41)
    panel(a, "a", "Energy coverage of 27 designs", side=-0.17)
    panel(b, "b", "Al / Ga contrasts at 15 mRy", side=-0.195)
    a.set(
        xlim=(0, 140),
        ylim=(-1.0, 28),
        xticks=np.arange(0, 141, 20),
        yticks=[0, 5, 10, 15, 20, 25],
        xlabel=r"Distance from $E_\mathrm{F}$ (meV)",
        ylabel="Designs with no sample inside",
    )
    for x, label, y in [
        (a0.scale_meV.iloc[0], r"$\delta$", 26),
        (a0.half_width_meV.iloc[0], "Half-max.", 19.3),
    ]:
        a.axvline(x, ymax=.68 if y!=26 else 1, lw=0.9, ls=":", c=grey)
        a.text(
            x + 2 if y == 26 else x - 2,
            y,
            label,
            fontsize=7.3,
            color=grey,
            ha="left" if y == 26 else "right",
            va="center",
        )
    for var, col, txt, ls in [
        ("nearest_span_meV", orange, "Spanning ranks", "-"),
        ("nearest_meV", blue, "All ranks", "--"),
    ]:
        vals = np.sort(a0[var].values)
        a.step(
            np.r_[0, vals, 140],
            np.r_[len(vals), np.arange(len(vals) - 1, -1, -1), 0],
            label=txt,
            where="post",
            color=col,
            linestyle=ls,
            lw=1.45,
        )
    a.legend(loc="upper right", bbox_to_anchor=(1.035, 1.005), fontsize=6.9, handlelength=1.6)
    a.scatter(
        [68.028, 68.028], [6, 7], s=17, c=[blue, orange], edgecolors="white", lw=0.45, zorder=5
    )
    tag(a, 68.028, 7, "7", 10, 13, orange)
    tag(a, 68.028, 6, "6", -11, -16, blue)
    a.yaxis.set_minor_locator(NullLocator())
    lim = (-0.195, 0.27)
    b.set(
        xlim=lim,
        ylim=(-0.165, 0.169),
        yticks=[-0.15, -0.10, -0.05, 0, 0.05, 0.10, 0.15],
        xticks=[-0.15, -0.05, 0.05, 0.15, 0.25],
        xlabel=r"$\Delta N$ at fixed chemical potentials",
        ylabel=r"$\Delta N$ at fixed electron counts",
    )
    b.axhline(0, color=grey, lw=0.82)
    b.axvline(0, color=grey, lw=0.82)
    b.plot(lim, lim, lw=0.9, ls="--", color=grey)
    flips = c.reversal_fixed != c.reversal_refilled
    b.scatter(
        c.delta15[~flips],
        c.delta15_refilled[~flips],
        s=24,
        c=teal,
        edgecolors="white",
        lw=0.52,
        zorder=3,
    )
    b.scatter(
        c.delta15[flips],
        c.delta15_refilled[flips],
        s=34,
        marker="D",
        c=orange,
        edgecolors="white",
        lw=0.55,
        zorder=4,
    )
    for q in c[flips].itertuples():
        tag(b, q.delta15, q.delta15_refilled, q.id, -8, 12 if q.id == "T689" else -13, orange)
    b.text(0.033, 0.92, "33 pairs", transform=b.transAxes, size=7.55, color=grey)
    save(f, "sampling")


if __name__ == "__main__":
    overview()
    controls()
    smearing()
    phonons()
    temperatures()
    sensitivity()
    sampling()
    print("Seven statistical figures created from the portable tables.")
