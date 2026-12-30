#!/usr/bin/env python3
"""Generate publication-quality figures for PC-852:
  1. figures/phase_diagram.png — (eta_A, eta_B) in [0.48, 1.0]^2 showing exact
     local-model inner regions, one-use role-exchange curves, Bell-inequality
     outer hyperbolas (BGSS I_3322, MPRG 2002, Eberhard/CHSH, I_{3x10}), and
     all published / community point bounds (#305, #410, #653, #1060/#1299).
  2. figures/werner_visibility.png — Werner-state critical visibility upper
     bounds v*(eta, eta) and v*(eta, 1) for CHSH/Eberhard, I_3322, and I_{3x10}.
"""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGDIR = os.path.join(ROOT, "figures")
os.makedirs(FIGDIR, exist_ok=True)

def main():
    s2 = math.sqrt(2.0)
    s3 = math.sqrt(3.0)
    t4_path = os.path.join(ROOT, "data", "results_t4.json")
    t4 = json.load(open(t4_path)) if os.path.isfile(t4_path) else None

    # ---- Figure 1: (eta_A, eta_B) phase diagram ----
    fig, ax = plt.subplots(figsize=(7.6, 6.4), dpi=160)
    a = np.linspace(0.48, 1.0, 600)

    def plot_sym_hyp(Q, pA, pB, L, label, color, ls="-", lw=1.7, fill=False, alpha=0.06):
        # eta_B = (L + pA*a)/(Q*a - pB) and symmetric swap
        with np.errstate(divide="ignore", invalid="ignore"):
            b1 = np.where(Q*a - pB > 0, (L + pA*a)/(Q*a - pB), np.nan)
            b2 = np.where(Q*a - pA > 0, (L + pB*a)/(Q*a - pA), np.nan)
        bmin = np.fmin(b1, b2)
        bmin = np.where((bmin >= 0.48) & (bmin <= 1.02), bmin, np.nan)
        ax.plot(a, bmin, color=color, linestyle=ls, linewidth=lw, label=label)
        if fill:
            ax.fill_between(a, np.clip(bmin, 0.48, 1.0), 1.0, where=~np.isnan(bmin),
                            color=color, alpha=alpha)

    def plot_conv(theta, label, color, ls="--", lw=1.5, fill=False, alpha=0.08):
        b = np.where(a <= theta, 1.0, (theta*a)/((1.0+theta)*a - theta))
        ax.plot(a, b, color=color, linestyle=ls, linewidth=lw, label=label)
        if fill:
            ax.fill_between(a, 0.48, np.clip(b, 0.48, 1.0), color=color, alpha=alpha)

    # Inner local-model curves
    plot_conv(0.5, "GG 1999 role-exchange ($\\theta=1/2$)", "#4c78a8", ":", 1.3)
    plot_conv(5000/9057, "Pirinen 2026 ($\\theta=5000/9057$)", "#2b5c8f", "-.", 1.4)
    plot_conv(0.616147899036, "One-use hull from PCR-653 ($\\theta=0.61615$)", "#1b7837", "-", 1.8, fill=True, alpha=0.10)
    plot_conv(0.623723878097, "One-use cap from #1060/#1299 ($\\theta<0.62372$)", "#762a83", "--", 1.3)

    # Outer Bell exclusion hyperbolas
    plot_sym_hyp((1+s2)/2, 0.5, 0.5, 0.0, "Eberhard/CHSH (exact 2-orth $\\eta_{\\mathrm{eq}}$)", "#bdbdbd", ":", 1.3)
    plot_sym_hyp(9/4, 3/2, 1/2, 0.0, "BGSS 2007 $I_{3322}$ ($\\eta_{\\mathrm{one}}=2/3$)", "#e69f00", "-.", 1.5)
    plot_sym_hyp(6*s2+4*s3, 6.0, 0.0, 6.0, "$I_{3\\times 10}$ (Thm 1a, exact 3-orth $\\eta_{\\mathrm{one}}$)", "#d55e00", "-", 1.8, fill=True, alpha=0.07)

    # Point benchmarks
    ax.plot([0.6520288514069, 1.0], [1.0, 0.6520288514069], "s", color="#999999", ms=5.5, label="A44 (#410: $0.65203$)")
    ax.plot([0.635092078055, 1.0], [1.0, 0.635092078055], "^", color="#cc79a7", ms=6, label="6-ico (#305: $0.63509$)")
    ax.plot([0.623723878097, 1.0], [1.0, 0.623723878097], "v", color="#762a83", ms=6.5, label="One-perf upper (#1060/#1299: $0.62372$)")
    ax.plot([0.769362571549], [0.769362571549], "o", color="#006d2c", ms=7.5, zorder=6, label="Equal lower (PCR-653: $0.76936$)")
    ax.plot([0.799219899955], [0.799219899955], "D", color="#b2182b", ms=6.5, zorder=6, label="Equal upper (PCR-653: $0.79922$)")
    ax.plot([math.sqrt(2/3)], [math.sqrt(2/3)], "*", color="#000000", ms=9, zorder=6, label="MPRG 2002 ($\\sqrt{2/3}=0.81650$)")
    if t4 and t4.get("new_equal_upper"):
        ne = float(t4["new_equal_upper"]["eta_hi"])
        ax.plot([ne], [ne], "P", color="#d7301f", ms=9, zorder=7, label=f"This work equal upper ($<{ne:.5f}$)")
    if t4 and t4.get("new_one_lower"):
        nl = float(t4["new_one_lower"]["eta_lo"])
        ax.plot([nl, 1.0], [1.0, nl], "X", color="#00441b", ms=8, zorder=7, label=f"This work one-perf lower ($\\ge {nl:.5f}$)")

    ax.plot([0.48, 1.0], [0.48, 1.0], color="#444444", lw=0.8, ls="--", alpha=0.5)
    ax.set_xlim(0.48, 1.0)
    ax.set_ylim(0.48, 1.0)
    ax.set_xlabel("$\\eta_A$ (Alice detection efficiency)", fontsize=11)
    ax.set_ylabel("$\\eta_B$ (Bob detection efficiency)", fontsize=11)
    ax.set_title("PC-852 Spin-Singlet Detection Efficiency Phase Diagram", fontsize=12, fontweight="bold")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.92, ncol=1)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "phase_diagram.png"))
    plt.close(fig)

    # ---- Figure 2: Werner-state critical visibility v*(eta) ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.4), dpi=160, sharey=True)
    e1 = np.linspace(0.638, 1.0, 400)
    # One-perfect: (eta, 1)
    v1_chsh = (e1 + 1 - e1) / (s2 * e1)  # = 1/(sqrt(2)*e1)
    v1_i3322 = (6*e1 + 2 - 4*e1) / (5*e1)
    v1_i3x10 = 6*(1 + e1) / ((6*s2 + 4*s3)*e1)
    ax1.plot(e1, np.clip(v1_chsh, 0, 1.05), color="#1f77b4", lw=1.8, label="CHSH/Eberhard")
    ax1.plot(e1, np.clip(v1_i3322, 0, 1.05), color="#e69f00", lw=1.8, ls="-.", label="$I_{3322}$ (BGSS 2007)")
    ax1.plot(e1, np.clip(v1_i3x10, 0, 1.05), color="#d55e00", lw=2.0, label="$I_{3\\times 10}$ (Thm 1a)")
    ax1.axhline(1.0, color="#333333", lw=0.8, ls="--")
    ax1.set_xlim(0.62, 1.0)
    ax1.set_ylim(0.66, 1.04)
    ax1.set_xlabel("$\\eta$ in $(\\eta, 1)$ (one perfect detector)", fontsize=10.5)
    ax1.set_ylabel("Critical visibility upper bound $v^*$", fontsize=10.5)
    ax1.set_title("One Perfect Detector: $v^*(\\eta, 1)$", fontsize=11, fontweight="bold")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper right", fontsize=8.5)

    # Equal: (eta, eta)
    e2 = np.linspace(0.828, 1.0, 400)
    v2_chsh = (2 - e2) / (s2 * e2)
    v2_i3322 = (8 - 4*e2) / (5*e2)
    v2_i3x10 = 6*(1 + e2) / ((6*s2 + 4*s3)*e2*e2)
    ax2.plot(e2, np.clip(v2_chsh, 0, 1.05), color="#1f77b4", lw=1.8, label="CHSH/Eberhard ($\\eta=2(\\sqrt{2}-1)$)")
    ax2.plot(e2, np.clip(v2_i3322, 0, 1.05), color="#e69f00", lw=1.8, ls="-.", label="$I_{3322}$ ($\\eta=8/9$)")
    ax2.plot(e2, np.clip(v2_i3x10, 0, 1.05), color="#d55e00", lw=2.0, label="$I_{3\\times 10}$ (3-orth)")
    ax2.axvline(math.sqrt(2/3), color="#000000", lw=1.0, ls=":", label="MPRG $\\sqrt{2/3}$")
    ax2.axhline(1.0, color="#333333", lw=0.8, ls="--")
    ax2.set_xlim(0.79, 1.0)
    ax2.set_xlabel("$\\eta$ in $(\\eta, \\eta)$ (two equal detectors)", fontsize=10.5)
    ax2.set_title("Two Equal Detectors: $v^*(\\eta, \\eta)$", fontsize=11, fontweight="bold")
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper right", fontsize=8.0)

    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "werner_visibility.png"))
    plt.close(fig)
    print("FIGURES GENERATED: phase_diagram.png, werner_visibility.png")

if __name__ == "__main__":
    main()
