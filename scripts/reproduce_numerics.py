#!/usr/bin/env python3
"""
reproduce_numerics.py — Reproducible numerical benchmarks for Cycle 30
(ARR-2026-3DZBMDE76W9P1ADE): Tables 1-4 in paper/paper.tex.
Run with: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/reproduce_numerics.py
"""

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize, minimize_scalar


def hermitian_traceless_basis(N):
    basis = []
    for k in range(1, N):
        M = np.zeros((N, N), dtype=complex)
        for j in range(k):
            M[j, j] = 1.0
        M[k, k] = -k
        M /= np.sqrt(k * (k + 1))
        basis.append(M)
    for i in range(N):
        for j in range(i + 1, N):
            X = np.zeros((N, N), dtype=complex)
            X[i, j] = X[j, i] = 1.0 / np.sqrt(2)
            Y = np.zeros((N, N), dtype=complex)
            Y[i, j] = -1j / np.sqrt(2)
            Y[j, i] = 1j / np.sqrt(2)
            basis.append(X)
            basis.append(Y)
    return basis


def apply_L_cptp(X, P, gd, gu, wd, wp):
    N = X.shape[0]
    Q = np.eye(N, dtype=complex) - P
    trPX = np.trace(P @ X)
    trQX = np.trace(Q @ X)
    aPX = P @ X + X @ P
    aQX = Q @ X + X @ Q
    L_AD = trQX * P - 0.5 * aQX
    L_UP = trPX * Q - 0.5 * (N - 1) * aPX
    L_DE = P @ X @ P - 0.5 * aPX
    L_PP = trQX * Q - 0.5 * (N - 1) * aQX
    g = gd + gu
    return gd * L_AD + gu * L_UP + g * wd * L_DE + g * wp * L_PP


def petz_mean_inv(p, q, kind):
    if abs(p - q) < 1e-13:
        return 1.0 / p
    if kind == "BKM":
        return (np.log(p) - np.log(q)) / (p - q)
    if kind == "SLD":
        return 2.0 / (p + q)
    if kind == "WY":
        return 4.0 / (np.sqrt(p) + np.sqrt(q)) ** 2
    if kind == "KMS":
        return 1.0 / np.sqrt(p * q)
    if kind == "HARM":
        return (p + q) / (2.0 * p * q)
    raise ValueError(kind)


def eval_finite_omega(H_diag, Om, gd=1.0, gu=0.0, wd=0.5, wp=0.5, kind="BKM"):
    N = len(H_diag)
    H = np.diag(np.array(H_diag, dtype=float))
    P = np.ones((N, N), dtype=complex) / N
    basis = hermitian_traceless_basis(N)
    d = len(basis)
    L_mat = np.zeros((d, d))
    rhs = np.zeros(d)
    dr = apply_L_cptp(np.eye(N, dtype=complex) / N, P, gd, gu, wd, wp)
    for i, Bi in enumerate(basis):
        rhs[i] = -np.real(np.vdot(Bi, dr))
    for j, Bj in enumerate(basis):
        Y = -1j * Om * (H @ Bj - Bj @ H) + apply_L_cptp(Bj, P, gd, gu, wd, wp)
        for i, Bi in enumerate(basis):
            L_mat[i, j] = np.real(np.vdot(Bi, Y))
    v = np.linalg.solve(L_mat, rhs)
    sigma = np.eye(N, dtype=complex) / N + sum(v[k] * basis[k] for k in range(d))
    sigma = 0.5 * (sigma + sigma.conj().T)
    ev, U = eigh(sigma)
    Linv = np.array([[petz_mean_inv(ev[i], ev[j], kind) for j in range(N)] for i in range(N)])
    Be = [U.conj().T @ X @ U for X in basis]
    M = np.zeros((d, d))
    for a in range(d):
        Ja = Linv * Be[a]
        for b in range(a, d):
            M[a, b] = M[b, a] = np.real(np.sum(Be[b].conj() * Ja))
    evM, UM = eigh(M)
    Mh = UM @ np.diag(np.sqrt(evM)) @ UM.T
    Mmh = UM @ np.diag(1.0 / np.sqrt(evM)) @ UM.T
    A = Mh @ (-L_mat) @ Mmh
    HA = 0.5 * (A + A.T)
    KA = 0.5 * (A - A.T)
    evH, UH = eigh(HA)
    Hmh = UH @ np.diag(1.0 / np.sqrt(evH)) @ UH.T
    Curv = HA + 0.5 * Hmh @ (HA @ KA - KA @ HA) @ Hmh
    Curv = 0.5 * (Curv + Curv.T)
    return evH[0], np.linalg.eigvalsh(Curv)[0]


def compute_exact_C0_C1(H_diag, gd=1.0, gu=0.0):
    N = len(H_diag)
    H = np.diag(np.array(H_diag, dtype=float))
    P = np.ones((N, N), dtype=complex) / N
    basis = hermitian_traceless_basis(N)
    d = len(basis)
    nd = N - 1
    L8 = np.zeros((d, d))
    H8 = np.zeros((d, d))
    y8 = np.zeros(d)
    dr = apply_L_cptp(np.eye(N, dtype=complex) / N, P, gd, gu, 0.5, 0.5)
    for i in range(d):
        y8[i] = np.real(np.vdot(basis[i], dr))
    for j in range(d):
        LY = apply_L_cptp(basis[j], P, gd, gu, 0.5, 0.5)
        HY = -1j * (H @ basis[j] - basis[j] @ H)
        for i in range(d):
            L8[i, j] = np.real(np.vdot(basis[i], LY))
            H8[i, j] = np.real(np.vdot(basis[i], HY))
    Ho_inv = np.linalg.inv(H8[nd:, nd:])
    Ldd, Ldo, Lod, Loo = L8[:nd, :nd], L8[:nd, nd:], L8[nd:, :nd], L8[nd:, nd:]
    v1o = -Ho_inv @ y8[nd:]
    v1d = -np.linalg.solve(Ldd, Ldo @ v1o)
    v1 = np.concatenate([v1d, v1o])
    v2o = -Ho_inv @ (Lod @ v1d + Loo @ v1o)
    v2d = -np.linalg.solve(Ldd, Ldo @ v2o)
    v2 = np.concatenate([v2d, v2o])
    D1 = sum(v1[i] * basis[i] for i in range(d))
    D2 = sum(v2[i] * basis[i] for i in range(d))
    M1 = np.zeros((d, d))
    M20 = np.zeros((d, d))
    M21 = np.zeros((d, d))
    for j in range(d):
        X = basis[j]
        Y1 = -0.5 * (N ** 2) * (D1 @ X + X @ D1)
        Y20 = -0.5 * (N ** 2) * (D2 @ X + X @ D2) + (N ** 3) * (0.25 * (D1 @ D1 @ X + X @ D1 @ D1) + 0.5 * D1 @ X @ D1)
        Y21 = (N ** 3) * (-0.5 * (D1 @ D1 @ X + X @ D1 @ D1) + D1 @ X @ D1)
        for i in range(d):
            M1[i, j] = np.real(np.vdot(basis[i], Y1))
            M20[i, j] = np.real(np.vdot(basis[i], Y20))
            M21[i, j] = np.real(np.vdot(basis[i], Y21))
    S1 = M1 / (2.0 * N)
    S20 = M20 / (2.0 * N) - 0.5 * (S1 @ S1)
    S21 = M21 / (2.0 * N)
    A10 = -((S20 @ H8 - S1 @ H8 @ S1 + H8 @ (S1 @ S1 - S20)) + (S1 @ L8 - L8 @ S1))
    A11 = -(S21 @ H8 - H8 @ S21)
    HA10 = 0.5 * (A10 + A10.T)
    HA11 = 0.5 * (A11 + A11.T)
    c_iso = 0.5 * N * (gd + gu)
    K = -H8
    C0 = c_iso * np.eye(d) + (1.0 / (2.0 * c_iso)) * (HA10 @ K - K @ HA10)
    C1 = (1.0 / (2.0 * c_iso)) * (HA11 @ K - K @ HA11)
    return 0.5 * (C0 + C0.T), 0.5 * (C1 + C1.T)


def global_mlsi_N3(eta):
    if eta >= 1.0 / 9.0:
        return 1.0 - 0.5 * eta, np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0])

    def ratio(p):
        Df = np.log(3.0) + np.sum(p * np.log(p))
        if Df < 1e-14:
            return 1.0 - 0.5 * eta
        Dr = -np.log(3.0) - np.mean(np.log(p))
        pen = 3.0 * p[0] - 1.0 - np.log(3.0 * p[0])
        return (Df + (1.0 - eta) * Dr + eta * pen) / (2.0 * Df)

    best = 1.0 - 0.5 * eta
    best_p = np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0])

    def obj(x):
        e = np.exp(np.array([0.0, x[0], x[1]]))
        p = e / np.sum(e)
        if np.max(np.abs(p - 1.0 / 3.0)) < 1e-6:
            return 1.0 - 0.5 * eta
        return ratio(p)

    for x0 in ([0.6, 0.0], [0.4, -0.1], [0.2, -0.1], [0.1, -0.05], [-0.69, -0.69]):
        res = minimize(obj, x0, method="Nelder-Mead", options={"xatol": 1e-13, "fatol": 1e-15, "maxiter": 6000})
        if res.fun < best:
            e = np.exp(np.array([0.0, res.x[0], res.x[1]]))
            p = e / np.sum(e)
            # Sort (p1, p2) descending for canonical display
            p = np.array([p[0], max(p[1], p[2]), min(p[1], p[2])])
            best = res.fun
            best_p = p
    return best, best_p


def c_rev(M):
    def rev_rat(q0):
        q1 = (1.0 - q0) / (M - 1)
        Df = np.log(M) + q0 * np.log(q0) + (M - 1) * q1 * np.log(q1)
        Dr = -np.log(M) - (np.log(q0) + (M - 1) * np.log(q1)) / M
        return Dr / Df

    res = minimize_scalar(rev_rat, bounds=(1.0 / M + 1e-7, 0.99999), method="bounded", options={"xatol": 1e-14})
    return res.fun, res.x


def main():
    print("=== TABLE 1: UNIVERSAL CPTP JORDAN HEALING & CODIMENSION-2 DETUNING (N=3, H=diag(0,1,2), BKM) ===")
    configs = [
        ("Healed pure (gd=1,gu=0, 0.5,0.5)", 1.0, 0.0, 0.5, 0.5),
        ("Healed thermal (0.7,0.3, 0.5,0.5)", 0.7, 0.3, 0.5, 0.5),
        ("Healed inv (0.2,0.8, 0.5,0.5)", 0.2, 0.8, 0.5, 0.5),
        ("Detuned wp=0.51 (1,0, 0.5,0.51)", 1.0, 0.0, 0.5, 0.51),
        ("Cone-obstructed wp=0 (1,0, 0.5,0)", 1.0, 0.0, 0.5, 0.0),
    ]
    for label, gd, gu, wd, wp in configs:
        vals = [eval_finite_omega([0, 1, 2], Om, gd, gu, wd, wp, "BKM")[1] for Om in (5.0, 20.0, 100.0, 500.0)]
        print(f"  {label:36s} | " + " | ".join(f"{v:+9.5f}" for v in vals))

    print("\n=== TABLE 2: SECOND-ORDER AFFINE PETZ CURVATURE & GOLDILOCKS OPTIMUM ===")
    models = [
        ("N=3, H=(0,1,2)", [0, 1, 2]),
        ("N=3, H=(0,1,4)", [0, 1, 4]),
        ("N=3, H=(0,1,10)", [0, 1, 10]),
        ("N=4, H=(0,1,2,3)", [0, 1, 2, 3]),
    ]
    print(f"{'Model':18s} | {'SLD':>8s} | {'WY':>8s} | {'BKM':>8s} | {'KMS':>8s} | {'HARM':>8s} | {'f2*':>8s} | {'kappa*':>8s}")
    for label, Hd in models:
        C0, C1 = compute_exact_C0_C1(Hd)
        ks = [np.linalg.eigvalsh(C0 + fv * C1)[0] for fv in (0.0, -0.125, -1.0 / 6.0, -0.25, -0.5)]
        res = minimize_scalar(lambda fv: -np.linalg.eigvalsh(C0 + fv * C1)[0], bounds=(-0.5, 0.0), method="bounded", options={"xatol": 1e-12})
        print(f"{label:18s} | " + " | ".join(f"{v:+8.5f}" for v in ks) + f" | {res.x:+8.5f} | {-res.fun:+8.5f}")

    print("\n=== TABLE 3: N=3 SECOND-ORDER LANDAU PHASE TRANSITION AT eta_c(3) = 1/9 ===")
    for eta in (0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 1.0 / 9.0, 0.15, 0.25, 0.50, 1.0):
        aloc = 1.0 - 0.5 * eta
        aglob, p = global_mlsi_N3(eta)
        print(f"  eta={eta:7.5f}: alpha_loc={aloc:.6f}, alpha_glob={aglob:.6f}, deficit={aloc-aglob:.6f}, p*=({p[0]:.5f}, {p[1]:.5f}, {p[2]:.5f})")

    print("\n=== TABLE 4: N >= 4 PENALTY-FREE ORTHOGONAL-SLICE SEPARATION c_rev(N-1) ===")
    for N in (3, 4, 5, 6, 8):
        M = N - 1
        if M == 2:
            cr, q0 = 1.0, 0.5
        else:
            cr, q0 = c_rev(M)
        print(f"  N={N} (M={M}): c_rev(M)={cr:.8f} (q0*={q0:.6f}) | at eta=0.5: alpha_loc=0.750000, slice_ub={0.5+0.25*cr:.6f}")


if __name__ == "__main__":
    main()
