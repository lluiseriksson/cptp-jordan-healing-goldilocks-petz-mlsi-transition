#!/usr/bin/env python3
"""
generate_figures.py — Publication-grade figures for Cycle 30 (ARR-2026-3DZBMDE76W9P1ADE).
Generates:
  - paper/fig1_jordan_healing_and_goldilocks.{pdf,png}
  - paper/fig2_mixed_mlsi_phase_transition.{pdf,png}
Run on OVH Limburgo with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1.
"""

import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reproduce_numerics import eval_finite_omega, compute_exact_C0_C1, global_mlsi_N3, c_rev

OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "paper"))
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10.5,
    "axes.titlesize": 11.5,
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.8,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9), constrained_layout=True)

    # --- Panel (a): CPTP Jordan Healing & Codimension-2 Stability (N=3, H=diag(0,1,2)) ---
    Oms = np.linspace(1.0, 35.0, 60)
    k_heal_pure = [eval_finite_omega([0, 1, 2], om, 1.0, 0.0, 0.5, 0.5, "BKM")[1] for om in Oms]
    k_heal_th = [eval_finite_omega([0, 1, 2], om, 0.7, 0.3, 0.5, 0.5, "BKM")[1] for om in Oms]
    k_detuned = [eval_finite_omega([0, 1, 2], om, 1.0, 0.0, 0.5, 0.55, "BKM")[1] for om in Oms]
    k_obstr = [eval_finite_omega([0, 1, 2], om, 1.0, 0.0, 0.5, 0.0, "BKM")[1] for om in Oms]

    ax1.axhline(0.0, color="#333333", lw=1.0, ls="-", alpha=0.6)
    ax1.axhspan(-14.0, 0.0, color="#fdecea", alpha=0.45, zorder=0)
    ax1.plot(Oms, k_heal_th, color="#00796b", lw=2.2, ls="--", label=r"Healed thermal ($\gamma_\downarrow=0.7, \gamma_\uparrow=0.3$): $\to +1.390$")
    ax1.plot(Oms, k_heal_pure, color="#1b5e20", lw=2.4, ls="-", label=r"Healed pure ($w_{\mathrm{d}}=w_\perp=\frac{1}{2}$): $\to +1.000$")
    ax1.plot(Oms, k_detuned, color="#e65100", lw=2.0, ls="-.", label=r"Detuned ($w_{\mathrm{d}}=0.50, w_\perp=0.55$): $O(|\Omega|)$ turnover")
    ax1.plot(Oms, k_obstr, color="#b71c1c", lw=2.2, ls=":", label=r"Cone-obstructed ($w_\perp=0$): linear Jordan collapse")

    ax1.set_xlim(1.0, 35.0)
    ax1.set_ylim(-14.0, 2.5)
    ax1.set_xlabel(r"Driving strength $\Omega / \gamma$")
    ax1.set_ylabel(r"BKM entropic Ricci curvature $\kappa_{\mathrm{BKM}}(\Omega)/\gamma$")
    ax1.set_title(r"(a) Universal CPTP Jordan Healing ($N=3, H=\mathrm{diag}(0,1,2)$)")
    ax1.legend(loc="lower left", framealpha=0.95, edgecolor="#cccccc")

    # --- Panel (b): Exact Second-Order Affine Petz Curvature & Rational Goldilocks Optimum ---
    f2_grid = np.linspace(-0.5, 0.0, 401)
    C0_3, C1_3 = compute_exact_C0_C1([0, 1, 2])
    C0_10, C1_10 = compute_exact_C0_C1([0, 1, 10])
    C0_4, C1_4 = compute_exact_C0_C1([0, 1, 2, 3])

    k3 = [np.linalg.eigvalsh(C0_3 + fv * C1_3)[0] for fv in f2_grid]
    k10 = [np.linalg.eigvalsh(C0_10 + fv * C1_10)[0] for fv in f2_grid]
    k4 = [np.linalg.eigvalsh(C0_4 + fv * C1_4)[0] for fv in f2_grid]

    ax2.axhline(0.0, color="#333333", lw=1.0, ls="-", alpha=0.6)
    ax2.axhspan(-0.30, 0.0, color="#fdecea", alpha=0.45, zorder=0)
    ax2.plot(f2_grid, k4, color="#00695c", lw=2.2, ls="--", label=r"$N=4, H=(0,1,2,3)$ (max $1.473$ at $f''(1)\approx -0.307$)")
    ax2.plot(f2_grid, k3, color="#1565c0", lw=2.4, ls="-", label=r"$N=3, H=(0,1,2)$ (exact max $\frac{12}{11}$ at $-\frac{23}{66}$)")
    ax2.plot(f2_grid, k10, color="#6a1b9a", lw=2.2, ls="-.", label=r"$N=3, H=(0,1,10)$ (SLD $< 0 <$ BKM, KMS, Goldilocks)")

    # Mark exact rational Goldilocks star (-23/66, 12/11) cleanly in the open center band
    ax2.scatter([-23.0 / 66.0], [12.0 / 11.0], s=120, marker="*", color="#d32f2f", zorder=6)
    ax2.annotate(
        r"Goldilocks $\left(-\frac{23}{66},\frac{12}{11}\right)$",
        xy=(-23.0 / 66.0, 12.0 / 11.0),
        xytext=(-0.31, 0.68),
        fontsize=9.0,
        color="#b71c1c",
        arrowprops=dict(arrowstyle="->", color="#b71c1c", lw=1.1),
    )

    # Vertical ticks for the 5 classical Petz metrics
    for name, fv in [("HARM", -0.5), ("KMS", -0.25), ("BKM", -1.0 / 6.0), ("WY", -0.125), ("SLD", 0.0)]:
        ax2.axvline(fv, color="#888888", lw=0.75, ls=":", alpha=0.7)
        ax2.text(fv, -0.26 + (0.08 if name == "WY" else 0.0), name, ha="center", va="bottom", fontsize=7.6, color="#444444")

    ax2.set_xlim(-0.538, 0.038)
    ax2.set_ylim(-0.28, 1.98)
    ax2.set_xlabel(r"Petz second derivative $f''(1) \in [-\frac{1}{2}, 0]$")
    ax2.set_ylabel(r"Asymptotic curvature $\kappa_f(\infty)/\gamma$")
    ax2.set_title(r"(b) Second-Order Affine Petz Law & Goldilocks Metric Inversion")
    ax2.legend(loc="upper right", framealpha=0.95, edgecolor="#cccccc")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"fig1_jordan_healing_and_goldilocks.{ext}"), dpi=220)
    plt.close(fig)


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9), constrained_layout=True)

    # --- Panel (a): Three-Regime Mixed-Target Global MLSI Phase Diagram ---
    from scipy.optimize import minimize_scalar
    etas = np.linspace(0.0, 1.0, 101)
    def n2_alpha_glob(e):
        if e <= 1e-12:
            return 1.0
        if e >= 1.0 - 1e-12:
            return 1.0 / (2.0 * np.log(2.0))
        def r2(p0):
            p1 = 1.0 - p0
            Df = np.log(2.0) + p0 * np.log(p0) + p1 * np.log(p1)
            if Df < 1e-14:
                return 1.0
            Dr = -np.log(2.0) - 0.5 * (np.log(p0) + np.log(p1))
            pen = 2.0 * p0 - 1.0 - np.log(2.0 * p0)
            return (Df + (1.0 - e) * Dr + e * pen) / (2.0 * Df)
        res = minimize_scalar(r2, bounds=(0.5 + 1e-7, 1.0 - 1e-11), method="bounded", options={"xatol": 1e-13})
        return min(1.0, res.fun)

    # Ratio alpha_glob / beta(eta), where beta(eta) = (1 - eta/2) = alpha_loc for all N >= 3!
    r_n2 = np.array([n2_alpha_glob(e) / (1.0 - 0.5 * e) for e in etas])
    r_n3 = np.array([global_mlsi_N3(e)[0] / (1.0 - 0.5 * e) for e in etas])

    cr3, _ = c_rev(3)
    cr4, _ = c_rev(4)
    cr5, _ = c_rev(5)
    r_n4_ub = (0.5 + 0.5 * (1.0 - etas) * cr3) / (1.0 - 0.5 * etas)
    r_n5_ub = (0.5 + 0.5 * (1.0 - etas) * cr4) / (1.0 - 0.5 * etas)
    r_n6_ub = (0.5 + 0.5 * (1.0 - etas) * cr5) / (1.0 - 0.5 * etas)

    ax1.axhline(1.0, color="#333333", lw=0.9, ls="-", alpha=0.6)
    ax1.axvline(1.0 / 9.0, color="#c62828", lw=1.3, ls="--", alpha=0.85)
    ax1.axvspan(0.0, 1.0 / 9.0, color="#fff3e0", alpha=0.55, zorder=0)
    ax1.plot(etas, r_n2, color="#2e7d32", lw=2.2, ls="-", label=r"$N=2$: $\alpha_{\mathrm{glob}}/\beta(\eta) \geq 1$ ($\eta_c=0$, clipped above $1.04$)")
    ax1.plot(etas, r_n3, color="#1565c0", lw=2.4, ls="-", label=r"$N=3$: exact transition at $\eta_c(3)=\frac{1}{9}$")
    ax1.plot(etas, r_n4_ub, color="#6a1b9a", lw=2.0, ls="--", label=r"$N=4$ slice upper bound ($c_{\mathrm{rev}}(3)=0.9616$)")
    ax1.plot(etas, r_n5_ub, color="#d84315", lw=1.9, ls="-.", label=r"$N=5$ slice upper bound ($c_{\mathrm{rev}}(4)=0.9094$)")
    ax1.plot(etas, r_n6_ub, color="#4e342e", lw=1.9, ls=":", label=r"$N=6$ slice upper bound ($c_{\mathrm{rev}}(5)=0.8637$)")

    ax1.annotate(
        r"$\eta_c(3)=\frac{1}{9}$",
        xy=(1.0 / 9.0, 0.997),
        xytext=(0.24, 0.972),
        fontsize=9.2,
        color="#b71c1c",
        arrowprops=dict(arrowstyle="->", color="#b71c1c", lw=1.0),
    )

    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.925, 1.042)
    ax1.set_xlabel(r"Target purity bias $\eta \in [0, 1]$")
    ax1.set_ylabel(r"Ratio $\alpha_{\mathrm{MLSI}}^{\mathrm{glob}}(\infty) / \beta(\eta)$, $\beta(\eta)=(1-\frac{\eta}{2})\gamma$")
    ax1.set_title(r"(a) Three-Regime Global MLSI Phase Diagram ($N=2, 3, \geq 4$)")
    ax1.legend(loc="lower right", framealpha=0.95, edgecolor="#cccccc")

    # --- Panel (b): Continuous Second-Order Landau Bifurcation in N=3 ---
    etas_b = np.linspace(0.0, 0.16, 81)
    p0s, p1s, p2s = [], [], []
    for e in etas_b:
        _, p = global_mlsi_N3(e)
        p0s.append(p[0])
        p1s.append(p[1])
        p2s.append(p[2])

    ax2.axvline(1.0 / 9.0, color="#c62828", lw=1.4, ls="--", alpha=0.85, label=r"Critical bias $\eta_c(3)=\frac{1}{9}$")
    ax2.axhline(1.0 / 3.0, color="#555555", lw=0.9, ls=":", alpha=0.7)
    ax2.axvspan(1.0 / 9.0, 0.16, color="#e8f5e9", alpha=0.45, zorder=0)
    ax2.plot(etas_b, p1s, color="#1565c0", lw=2.3, ls="-", label=r"Orthogonal spike $p_1^*(\eta)$")
    ax2.plot(etas_b, p0s, color="#d84315", lw=2.3, ls="-.", label=r"Target component $p_0^*(\eta) = \langle\psi|\rho_*|\psi\rangle$")
    ax2.plot(etas_b, p2s, color="#6a1b9a", lw=2.1, ls="--", label=r"Orthogonal trough $p_2^*(\eta)$")

    ax2.text(0.135, 0.455, "Exact local\nregime\n" + r"($\alpha_{\mathrm{glob}}=\alpha_{\mathrm{loc}}$)", ha="center", va="center", fontsize=8.8, color="#1b5e20",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#81c784", alpha=0.9))

    ax2.set_xlim(0.0, 0.16)
    ax2.set_ylim(0.22, 0.53)
    ax2.set_xlabel(r"Target purity bias $\eta$")
    ax2.set_ylabel(r"Minimizer spectrum $p^*(\eta) = (p_0^*, p_1^*, p_2^*)$")
    ax2.set_title(r"(b) Continuous Second-Order Landau Bifurcation in $N=3$")
    ax2.legend(loc="lower right", framealpha=0.95, edgecolor="#cccccc")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"fig2_mixed_mlsi_phase_transition.{ext}"), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Generated fig1 and fig2 in", OUT_DIR)
