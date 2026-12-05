# -*- coding: utf-8 -*-
"""
Fig. 1 (English version): Comparison of decoherence rates for the parameters
of the Kovachy experiment (87Rb, Delta x = 0.54 m).

DSW channels (de Sitter and Rindler) lie >=158 orders of magnitude below the
eta_max limit; at eta = 1 our channel is excluded by 24 orders of magnitude.

Numerical inputs (paper v10.3, Sec. 7.3, Table 2):
  Gamma = eta * n_ev * Delta x^2,  n_ev = 5.0e24 m^-3 s^-1,  Delta x = 0.54 m
    eta = 1        -> Gamma = 1.5e24 s^-1   (excluded, 24 orders)
    eta = eta_max  -> Gamma ~ 1  s^-1      (survival limit, eta_max = 6.8e-25)
  DSW Rindler (a = g, eq. 3.34 [13]):  Gamma = 1.7e-104 s^-1
  DSW de Sitter (eq. 4.10 [13]):       Gamma = 9.1e-159  s^-1

Output: Fig1_decoherence_channels_EN_v2.png (300 dpi, tight bbox,
so the left labels are never cropped).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

XMIN, XMAX = -170.0, 27.0

bars = [
    (r"Our channel, $\eta = 1$" + "\n" + r"(excluded by 24 orders)", 1.5e24, "#d62728"),
    (r"Our channel, $\eta = \eta_{\mathrm{max}} = 6.8\times10^{-25}$" + "\n" + r"(survival limit)", 1.0, "#1f77b4"),
    (r"DSW Rindler, $a = g$" + "\n" + r"(eq. 3.34 [13])", 1.7e-104, "#2ca02c"),
    (r"DSW de Sitter" + "\n" + r"(eq. 4.10 [13])", 9.1e-159, "#ff7f0e"),
]
n = len(bars)
ys = [n - 1 - i for i in range(n)]

fig, ax = plt.subplots(figsize=(11.0, 5.6))

for (label, val, color), y in zip(bars, ys):
    x_end = np.log10(val)
    ax.barh(y, x_end - XMIN, left=XMIN, height=0.55, color=color,
            edgecolor="black", linewidth=0.5, zorder=3)
    if val == 1.0:
        txt = r"$\Gamma \approx 1\ \mathrm{s}^{-1}$"
    else:
        mant, exp = f"{val:.1e}".split("e")
        txt = rf"$\Gamma = {mant}\times10^{{{int(exp)}}}\ \mathrm{{s}}^{{-1}}$"
    ax.annotate(txt, xy=(x_end, y), xytext=(7, 0), textcoords="offset points",
                ha="left", va="center", fontsize=10.5, color="black", zorder=6)

ax.axvline(0.0, color="gray", linestyle="--", linewidth=1.4, zorder=2)
ax.text(0.0, n - 0.35, r"Kovachy sensitivity $1/T = 1\ \mathrm{s}^{-1}$",
        ha="center", va="bottom", fontsize=9.5, color="dimgray")

ax.annotate("", xy=(np.log10(9.1e-159), -0.68), xytext=(0.0, -0.68),
            arrowprops=dict(arrowstyle="<->", color="black", lw=1.1))
ax.text(-79, -1.02, r"$\geq 158$ orders of magnitude", ha="center", fontsize=10.5)

ticks = [-168, -144, -120, -96, -72, -48, -24, 0, 24]
ax.set_xticks(ticks)
ax.set_xticklabels([rf"$10^{{{t}}}$" if t != 0 else r"$1$" for t in ticks])
ax.set_xlim(XMIN, XMAX)
ax.set_ylim(-1.35, n - 0.25)
ax.set_yticks(ys)
ax.set_yticklabels([b[0] for b in bars], fontsize=10)
ax.set_xlabel(r"Decoherence rate $\Gamma$, $\mathrm{s}^{-1}$ (log scale)", fontsize=11)
ax.set_title(r"Comparison of decoherence channels: DSW vs. universal channel"
             "\n" r"($\mathrm{Rb}$, $\Delta x = 0.54\ \mathrm{m}$)", fontsize=12)

for s in ("top", "right"):
    ax.spines[s].set_visible(False)

plt.savefig("Fig1_decoherence_channels_EN_v2.png", dpi=300,
            bbox_inches="tight", pad_inches=0.25)
print("saved Fig1_decoherence_channels_EN_v2.png")
