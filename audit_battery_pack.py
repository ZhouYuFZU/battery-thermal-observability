#!/usr/bin/env python3
"""
Battery Pack Thermal Observability Audit Tool (1-Second 3-Step Physical Screen)
===============================================================================
Companion open-source engineering script for:
  "Physical limits of thermal sensing in large-format batteries"

Computes the three governing dimensionless criteria directly from cell geometry,
jellyroll thermal properties, cooling-stack resistance, chemistry ARC trigger T2,
and BMS warning horizon tau using a converged conservative separable finite-volume
solver (64^3 Cartesian or 64x64 axisymmetric cylindrical):

  1. Through-plane Biot number:    Bi_perp = h_eff * a / k_perp
  2. Warning-window Fourier number: Fo_tau = alpha_perp * tau / a^2 = tau / tau_D
  3. Fault observability ratio:    Pi_fault = P_min(tau, sigma_T) / P_crit(T2, r0)

Examples
--------
  # Run built-in presets:
  python audit_battery_pack.py --preset 280ah-liquid
  python audit_battery_pack.py --preset 280ah-air
  python audit_battery_pack.py --preset 21700
  python audit_battery_pack.py --preset 587ah

  # Audit a custom prismatic cell with explicit TIM + contact resistance stack:
  python audit_battery_pack.py --form box --Lx_mm 71 --Ly_mm 174 --Lz_mm 207 \\
      --k_perp 0.80 --k_para 24.0 --rho_cp 2.35e6 \\
      --h_cool 1200 --t_tim_mm 1.5 --k_tim 1.5 --R_cont 5e-4 \\
      --T2_C 188.2 --tau_s 300 --sigma_T 0.5
"""
import argparse
import json
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.stats import norm


# Built-in reference presets matching the manuscript's 22-cell conditional design map
PRESETS = {
    "21700": dict(
        label="LG M50 21700 (NMC811, air/side cooled)",
        form="cyl", R_mm=10.5, H_mm=70.0,
        k_perp=0.80, k_para=25.0, rho_cp=2.50e6, h_eff=60.0, T2_C=126.3
    ),
    "blade138": dict(
        label="BYD Blade 138 Ah (LFP, thin prismatic liquid cooled)",
        form="box", Lx_mm=13.5, Ly_mm=960.0, Lz_mm=90.0,
        k_perp=0.75, k_para=20.0, rho_cp=2.20e6, h_eff=350.0, T2_C=198.4
    ),
    "4680": dict(
        label="Tesla 4680 Tabless (NMC811, base/side liquid cooled)",
        form="cyl", R_mm=23.0, H_mm=80.0,
        k_perp=0.90, k_para=28.0, rho_cp=2.60e6, h_eff=250.0, T2_C=126.3
    ),
    "4680-immersion": dict(
        label="Tesla 4680 Tabless (NMC811, dielectric immersion)",
        form="cyl", R_mm=23.0, H_mm=80.0,
        k_perp=0.90, k_para=28.0, rho_cp=2.60e6, h_eff=1200.0, T2_C=126.3
    ),
    "280ah-air": dict(
        label="EVE LF280K 280 Ah BESS (LFP, forced air cooled)",
        form="box", Lx_mm=71.0, Ly_mm=173.0, Lz_mm=207.0,
        k_perp=0.80, k_para=22.0, rho_cp=2.20e6, h_eff=15.0, T2_C=198.4
    ),
    "280ah-liquid": dict(
        label="EVE LF280K 280 Ah BESS (LFP, dual-side liquid plate)",
        form="box", Lx_mm=71.0, Ly_mm=173.0, Lz_mm=207.0,
        k_perp=0.80, k_para=22.0, rho_cp=2.20e6, h_eff=400.0, T2_C=198.4
    ),
    "314ah": dict(
        label="CATL 314 Ah BESS (LFP, dual-side liquid plate)",
        form="box", Lx_mm=71.0, Ly_mm=174.0, Lz_mm=207.0,
        k_perp=0.78, k_para=22.0, rho_cp=2.20e6, h_eff=800.0, T2_C=198.4
    ),
    "587ah": dict(
        label="Next-Gen 587 Ah BESS (LFP, dual-side liquid plate)",
        form="box", Lx_mm=95.0, Ly_mm=200.0, Lz_mm=260.0,
        k_perp=0.75, k_para=22.0, rho_cp=2.20e6, h_eff=800.0, T2_C=198.4
    ),
    "100ah-ssb": dict(
        label="Thick Solid-State 100 Ah (NMC, liquid cooled)",
        form="box", Lx_mm=45.0, Ly_mm=160.0, Lz_mm=200.0,
        k_perp=0.55, k_para=18.0, rho_cp=2.50e6, h_eff=600.0, T2_C=138.8
    ),
}


def compute_finite_domain_hotspot_rise(
    form, tau_s, k_perp, k_para, rho_cp, h_eff, r0,
    Lx=0.071, Ly=0.174, Lz=0.207, R=0.023, H=0.080, n_quad=300
):
    """
    Exact finite-domain Robin FVM core hotspot rise [K/W] for a centered 3D Gaussian
    defect of std r0 using identical geometry and Robin boundary conditions as P_min,
    evaluated via 1D separable eigenfunction quadrature over s in [0, tau_s].
    """
    u = np.linspace(-13.0, 0.0, n_quad)
    s = tau_s * np.exp(u)
    trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    if form == "box":
        Nx = min(max(128, int(np.ceil(Lx / (r0 / 2.5)))), 400)
        Ny = min(max(128, int(np.ceil(Ly / (r0 / 2.5)))), 800)
        Nz = min(max(128, int(np.ceil(Lz / (r0 / 2.5)))), 400)
        ex, Vx, xc, dx, _, cx = build_1d_cart_fvm(Lx, k_perp, h_eff, h_eff, Nx)
        ey, Vy, yc, dy, _, cy = build_1d_cart_fvm(Ly, k_para, 15.0, 15.0, Ny)
        ez, Vz, zc, dz, _, cz = build_1d_cart_fvm(Lz, k_para, 15.0, 15.0, Nz)
        gx = np.exp(-0.5 * ((xc - 0.5 * Lx) / r0) ** 2); gx /= (np.sum(gx) * dx)
        gy = np.exp(-0.5 * ((yc - 0.5 * Ly) / r0) ** 2); gy /= (np.sum(gy) * dy)
        gz = np.exp(-0.5 * ((zc - 0.5 * Lz) / r0) ** 2); gz /= (np.sum(gz) * dz)
        wx = cx * (Vx.T @ gx); wy = cy * (Vy.T @ gy); wz = cz * (Vz.T @ gz)
        Gx = np.exp(-np.outer(ex / rho_cp, s)).T @ wx
        Gy = np.exp(-np.outer(ey / rho_cp, s)).T @ wy
        Gz = np.exp(-np.outer(ez / rho_cp, s)).T @ wz
        G0 = float(np.sum(wx) * np.sum(wy) * np.sum(wz))
        return float((G0 * s[0] + trap(Gx * Gy * Gz * s, u)) / rho_cp)
    else:
        Nr = min(max(128, int(np.ceil(R / (r0 / 3.0)))), 256)
        Nz = min(max(128, int(np.ceil(H / (r0 / 2.5)))), 400)
        er, Phir, rc, Avol, _ = build_1d_radial_fvm(R, k_perp, h_eff, Nr)
        ez, Vz, zc, dz, _, cz = build_1d_cart_fvm(H, k_para, 15.0, 15.0, Nz)
        gr = np.exp(-0.5 * (rc / r0) ** 2); gr /= np.sum(gr * Avol)
        gz = np.exp(-0.5 * ((zc - 0.5 * H) / r0) ** 2); gz /= (np.sum(gz) * dz)
        wr = Phir[0, :] * (Phir.T @ (Avol * gr))
        wz = cz * (Vz.T @ gz)
        Gr = np.exp(-np.outer(er / rho_cp, s)).T @ wr
        Gz = np.exp(-np.outer(ez / rho_cp, s)).T @ wz
        G0 = float(np.sum(wr) * np.sum(wz))
        return float((G0 * s[0] + trap(Gr * Gz * s, u)) / rho_cp)


def build_1d_cart_fvm(L, k, h0, hL, N):
    dx = L / N
    xc = (np.arange(N) + 0.5) * dx
    g_int = k / dx
    g0 = 0.0 if h0 <= 0.0 else 1.0 / (0.5 * dx / k + 1.0 / h0)
    gL = 0.0 if hL <= 0.0 else 1.0 / (0.5 * dx / k + 1.0 / hL)
    diag = np.full(N, 2.0 * g_int / dx)
    diag[0] = (g_int + g0) / dx
    diag[-1] = (g_int + gL) / dx
    off = np.full(N - 1, -g_int / dx)
    evals, V = eigh_tridiagonal(diag, off)
    evals = np.maximum(0.0, evals)
    f0 = (1.0 / (1.0 + h0 * dx / (2.0 * k))) * V[0, :]
    mid_idx = N // 2
    w_mid = np.zeros(N)
    if N % 2 == 0:
        w_mid[mid_idx - 1] = 0.5
        w_mid[mid_idx] = 0.5
    else:
        w_mid[mid_idx] = 1.0
    c_mid = V.T @ w_mid
    return evals, V, xc, dx, f0, c_mid


def build_1d_radial_fvm(R, k_r, h_r, Nr):
    dr = R / Nr
    r_e = np.linspace(0.0, R, Nr + 1)
    r_c = 0.5 * (r_e[:-1] + r_e[1:])
    A_vol = np.pi * (r_e[1:] ** 2 - r_e[:-1] ** 2)
    G_int = 2.0 * np.pi * r_e[1:-1] * k_r / dr
    G_out = 0.0 if h_r <= 0.0 else (2.0 * np.pi * R) / (0.5 * dr / k_r + 1.0 / h_r)
    diag_K = np.zeros(Nr)
    diag_K[:-1] += G_int
    diag_K[1:] += G_int
    diag_K[-1] += G_out
    inv_sA = 1.0 / np.sqrt(A_vol)
    diag_sym = diag_K * (inv_sA ** 2)
    off_sym = -G_int * inv_sA[:-1] * inv_sA[1:]
    evals, U = eigh_tridiagonal(diag_sym, off_sym)
    evals = np.maximum(0.0, evals)
    Phi = inv_sA[:, None] * U
    f_R = (1.0 / (1.0 + h_r * dr / (2.0 * k_r))) * Phi[-1, :]
    return evals, Phi, r_c, A_vol, f_R


def audit_pack(
    form, k_perp, k_para, rho_cp, h_eff, T2_C,
    Lx_mm=71.0, Ly_mm=174.0, Lz_mm=207.0, R_mm=23.0, H_mm=80.0,
    T_op_C=40.0, tau_s=300.0, dt_s=5.0, sigma_T=0.5, r0_mm=2.5,
    P_FA=1e-4, P_D=0.99, q_nom=3.0e4, nuis_q_std=0.15, nuis_Tinf_std=0.50,
    N_grid=64
):
    r0 = r0_mm * 1e-3
    t_grid = np.arange(0.0, tau_s + 0.5 * dt_s, dt_s)
    T_len = len(t_grid)

    if form == "box":
        Lx, Ly, Lz = Lx_mm * 1e-3, Ly_mm * 1e-3, Lz_mm * 1e-3
        a = 0.5 * Lx
        Bi_perp = h_eff * a / k_perp
        steady_surf_ratio = 1.0 / (1.0 + 0.5 * Bi_perp)
        ex, Vx, xc, dx, f0x, _ = build_1d_cart_fvm(Lx, k_perp, h_eff, h_eff, N_grid)
        ey, Vy, yc, dy, _, c_ymid = build_1d_cart_fvm(Ly, k_para, 15.0, 15.0, N_grid)
        ez, Vz, zc, dz, _, c_zmid = build_1d_cart_fvm(Lz, k_para, 15.0, 15.0, N_grid)
        gx = np.exp(-0.5 * ((xc - 0.5 * Lx) / r0) ** 2); gx /= (np.sum(gx) * dx)
        gy = np.exp(-0.5 * ((yc - 0.5 * Ly) / r0) ** 2); gy /= (np.sum(gy) * dy)
        gz = np.exp(-0.5 * ((zc - 0.5 * Lz) / r0) ** 2); gz /= (np.sum(gz) * dz)
        sx, sy, sz = Vx.T @ gx, Vy.T @ gy, Vz.T @ gz
        ux, uy, uz = Vx.T @ np.ones(N_grid), Vy.T @ np.ones(N_grid), Vz.T @ np.ones(N_grid)
        lam = ((ex[:, None, None] + ey[None, :, None] + ez[None, None, :]) / rho_cp).ravel()
        wf0 = np.einsum("i,j,k->ijk", f0x * sx, c_ymid * sy, c_zmid * sz).ravel() / rho_cp
        wu0 = np.einsum("i,j,k->ijk", f0x * ux, c_ymid * uy, c_zmid * uz).ravel() * (q_nom / rho_cp)
        S_1 = np.zeros(T_len); Y_1 = np.zeros(T_len)
        for ti, tau in enumerate(t_grid):
            if tau <= 0.0:
                continue
            lt = lam * tau
            sf = np.where(lt > 1e-10, -np.expm1(-lt) / lam, tau * (1.0 - 0.5 * lt))
            S_1[ti] = np.dot(wf0, sf)
            Y_1[ti] = np.dot(wu0, sf)
        S_mat = np.column_stack([S_1, S_1])
        Y_mat = np.column_stack([Y_1, Y_1])
    elif form == "cyl":
        R, H = R_mm * 1e-3, H_mm * 1e-3
        a = R
        Bi_perp = h_eff * R / k_perp
        steady_surf_ratio = 1.0 / (1.0 + 0.5 * Bi_perp)
        er, Phir, r_c, A_vol, f_R = build_1d_radial_fvm(R, k_perp, h_eff, N_grid)
        ez, Vz, zc, dz, _, c_zmid = build_1d_cart_fvm(H, k_para, 15.0, 15.0, N_grid)
        gr = np.exp(-0.5 * (r_c / r0) ** 2); gr /= np.sum(gr * A_vol)
        gz = np.exp(-0.5 * ((zc - 0.5 * H) / r0) ** 2); gz /= (np.sum(gz) * dz)
        sr, sz = Phir.T @ (A_vol * gr), Vz.T @ gz
        ur, uz = Phir.T @ A_vol, Vz.T @ np.ones(N_grid)
        lam = ((er[:, None] + ez[None, :]) / rho_cp).ravel()
        wf0 = np.einsum("i,j->ij", f_R * sr, c_zmid * sz).ravel() / rho_cp
        wu0 = np.einsum("i,j->ij", f_R * ur, c_zmid * uz).ravel() * (q_nom / rho_cp)
        S_1 = np.zeros(T_len); Y_1 = np.zeros(T_len)
        for ti, tau in enumerate(t_grid):
            if tau <= 0.0:
                continue
            lt = lam * tau
            sf = np.where(lt > 1e-10, -np.expm1(-lt) / lam, tau * (1.0 - 0.5 * lt))
            S_1[ti] = np.dot(wf0, sf)
            Y_1[ti] = np.dot(wu0, sf)
        S_mat = S_1[:, None]
        Y_mat = Y_1[:, None]
    else:
        raise ValueError(f"Unsupported form '{form}'; expected 'box' or 'cyl'.")

    # Exact Woodbury Fisher information (clean & with background q + T_inf drift)
    s_vec = S_mat.ravel()
    H_mat = np.column_stack([Y_mat.ravel(), np.ones_like(s_vec)])
    inv_R = 1.0 / (sigma_T ** 2)
    info_clean = float(inv_R * np.dot(s_vec, s_vec))
    Sig_inv = np.diag([1.0 / (nuis_q_std ** 2), 1.0 / (nuis_Tinf_std ** 2)])
    Ht_Rinv_H = inv_R * (H_mat.T @ H_mat)
    Ht_Rinv_s = inv_R * (H_mat.T @ s_vec)
    info_nuis = float(max(1e-24, info_clean - Ht_Rinv_s @ np.linalg.solve(Sig_inv + Ht_Rinv_H, Ht_Rinv_s)))

    z_req = float(norm.isf(P_FA) + norm.ppf(P_D))
    Pmin_clean = z_req / np.sqrt(max(info_clean, 1e-30))
    Pmin_nuis = z_req / np.sqrt(max(info_nuis, 1e-30))

    dT_hot_per_W = compute_finite_domain_hotspot_rise(
        form, tau_s, k_perp, k_para, rho_cp, h_eff, r0=r0,
        Lx=Lx_mm * 1e-3, Ly=Ly_mm * 1e-3, Lz=Lz_mm * 1e-3, R=R_mm * 1e-3, H=H_mm * 1e-3
    )
    P_crit = (T2_C - T_op_C) / max(dT_hot_per_W, 1e-9)

    alpha_perp = k_perp / rho_cp
    tau_D = a ** 2 / alpha_perp
    Fo_tau = alpha_perp * tau_s / (a ** 2)
    Pi_clean = Pmin_clean / P_crit
    Pi_nuis = Pmin_nuis / P_crit

    def _phase(bi, pi):
        if pi >= 1.0:
            return "Phase III"
        elif bi >= 2.0 or pi >= 0.45:
            return "Phase II"
        return "Phase I"

    phase_clean = _phase(Bi_perp, Pi_clean)
    phase_nuis = _phase(Bi_perp, Pi_nuis)

    if phase_nuis == "Phase III":
        if Fo_tau < 0.15 and Bi_perp < 2.0:
            mechanism = "Diffusion-limited (low Fo_tau): heat cannot cross thick jellyroll within warning window"
        elif Fo_tau < 0.15 and Bi_perp >= 2.0:
            mechanism = "Dual-locked (high Bi_perp AND low Fo_tau): both boundary pinning and diffusive wall active"
        else:
            mechanism = "Cooling-pinned (high Bi_perp): intense boundary heat removal masks surface signal"
        recommendation = (
            "Surface temperature CANNOT guarantee pre-runaway micro-ISC detection. "
            "Decouple sensing: (1) bulk core thermometry via high-frequency EIS + parabolic closure "
            "(valid for Fo >= 0.8), AND (2) localized fault bypass via high-rate (>=100-500 Hz) cell voltage, "
            "venting gas/pressure, or distributed strain/optical sensing; avoid mounting primary NTCs on cold plates."
        )
    elif phase_nuis == "Phase II":
        mechanism = "Transitional boundary attenuation (Bi_perp >= 2 or elevated Pi_fault)"
        recommendation = (
            "Pure surface thermometry is vulnerable to cooling-flow shifts and TIM resistance drops. "
            "Pair surface NTCs (mounted on thermally isolated cell faces/tabs, not cold plates) with "
            "high-frequency EIS for cooling-invariant bulk core tracking and voltage-anomaly monitoring."
        )
    else:
        mechanism = "Observable regime (low Bi_perp and high Fo_tau)"
        recommendation = (
            "Conventional external surface thermometry with a physics-informed observer provides reliable "
            "bulk core estimation and localized fault visibility within the warning horizon."
        )

    return dict(
        form=form,
        half_thickness_or_radius_mm=round(a * 1e3, 2),
        h_eff_W_m2K=round(h_eff, 2),
        Bi_perp=round(Bi_perp, 3),
        steady_surface_over_core_ratio=round(steady_surf_ratio, 4),
        tau_D_s=round(tau_D, 1),
        Fo_tau=round(Fo_tau, 4),
        P_min_clean_W=round(Pmin_clean, 2),
        P_min_nuis_W=round(Pmin_nuis, 2),
        P_crit_W=round(P_crit, 2),
        Pi_fault_clean=round(Pi_clean, 3),
        Pi_fault_nuis=round(Pi_nuis, 3),
        phase_clean=phase_clean,
        phase_nuis=phase_nuis,
        dominant_mechanism=mechanism,
        bms_recommendation=recommendation,
    )


def main():
    p = argparse.ArgumentParser(description="1-Second 3-Step Battery Pack Thermal Observability Audit")
    p.add_argument("--preset", choices=sorted(PRESETS.keys()), help="Use a built-in commercial cell preset")
    p.add_argument("--form", choices=["box", "cyl"], default="box", help="Cell geometry: box (prismatic/pouch) or cyl")
    p.add_argument("--Lx_mm", type=float, default=71.0, help="Box thickness [mm]")
    p.add_argument("--Ly_mm", type=float, default=174.0, help="Box width [mm]")
    p.add_argument("--Lz_mm", type=float, default=207.0, help="Box height [mm]")
    p.add_argument("--R_mm", type=float, default=23.0, help="Cylinder radius [mm]")
    p.add_argument("--H_mm", type=float, default=80.0, help="Cylinder height [mm]")
    p.add_argument("--k_perp", type=float, default=0.80, help="Through-plane thermal conductivity [W/(m K)]")
    p.add_argument("--k_para", type=float, default=24.0, help="In-plane thermal conductivity [W/(m K)]")
    p.add_argument("--rho_cp", type=float, default=2.35e6, help="Volumetric heat capacity [J/(m^3 K)]")
    p.add_argument("--h_eff", type=float, default=None, help="Effective boundary heat transfer coeff [W/(m^2 K)]")
    p.add_argument("--h_cool", type=float, default=None, help="Coolant-side convection h [W/(m^2 K)] (optional stack calc)")
    p.add_argument("--t_tim_mm", type=float, default=0.0, help="TIM pad thickness [mm] (if using --h_cool)")
    p.add_argument("--k_tim", type=float, default=1.5, help="TIM thermal conductivity [W/(m K)]")
    p.add_argument("--R_cont", type=float, default=0.0, help="Interfacial contact resistance [m^2 K/W]")
    p.add_argument("--T2_C", type=float, default=188.2, help="ARC self-heating trigger T2 (1 C/min) [deg C]")
    p.add_argument("--T_op_C", type=float, default=40.0, help="Nominal operating temperature [deg C]")
    p.add_argument("--tau_s", type=float, default=300.0, help="Required BMS pre-runaway warning horizon [s]")
    p.add_argument("--sigma_T", type=float, default=0.5, help="Surface sensor noise std [K]")
    p.add_argument("--r0_mm", type=float, default=2.5, help="Characteristic micro-ISC defect radius [mm]")
    p.add_argument("--json", action="store_true", help="Output machine-readable JSON")
    args = p.parse_args()

    label = "Custom Battery Pack"
    if args.preset:
        cfg = PRESETS[args.preset]
        label = cfg["label"]
        form = cfg["form"]
        Lx_mm = cfg.get("Lx_mm", args.Lx_mm)
        Ly_mm = cfg.get("Ly_mm", args.Ly_mm)
        Lz_mm = cfg.get("Lz_mm", args.Lz_mm)
        R_mm = cfg.get("R_mm", args.R_mm)
        H_mm = cfg.get("H_mm", args.H_mm)
        k_perp, k_para, rho_cp = cfg["k_perp"], cfg["k_para"], cfg["rho_cp"]
        h_eff = args.h_eff if args.h_eff is not None else cfg["h_eff"]
        T2_C = cfg["T2_C"]
    else:
        form = args.form
        Lx_mm, Ly_mm, Lz_mm, R_mm, H_mm = args.Lx_mm, args.Ly_mm, args.Lz_mm, args.R_mm, args.H_mm
        k_perp, k_para, rho_cp, T2_C = args.k_perp, args.k_para, args.rho_cp, args.T2_C
        if args.h_cool is not None:
            R_tot = (1.0 / args.h_cool) + (args.t_tim_mm * 1e-3 / args.k_tim) + args.R_cont
            h_eff = 1.0 / R_tot
        else:
            h_eff = 400.0 if args.h_eff is None else args.h_eff

    res = audit_pack(
        form=form, k_perp=k_perp, k_para=k_para, rho_cp=rho_cp, h_eff=h_eff, T2_C=T2_C,
        Lx_mm=Lx_mm, Ly_mm=Ly_mm, Lz_mm=Lz_mm, R_mm=R_mm, H_mm=H_mm,
        T_op_C=args.T_op_C, tau_s=args.tau_s, sigma_T=args.sigma_T, r0_mm=args.r0_mm
    )
    res["pack_label"] = label

    if args.json:
        print(json.dumps(res, indent=2))
        return

    print("=" * 76)
    print(f" BATTERY PACK THERMAL OBSERVABILITY AUDIT : {label}")
    print("=" * 76)
    print(f"  [Step 1] Spatial Boundary Lock")
    print(f"           Effective cooling h_eff      = {res['h_eff_W_m2K']:.1f} W/(m^2 K)")
    print(f"           Through-plane Biot (Bi_perp) = {res['Bi_perp']:.3f}  "
          f"(steady surf/core ~ {100*res['steady_surface_over_core_ratio']:.1f}%)")
    print(f"  [Step 2] Temporal Diffusive Wall (horizon tau = {args.tau_s:.0f} s)")
    print(f"           Thermal diffusion time tau_D = {res['tau_D_s']:.1f} s ({res['tau_D_s']/60:.1f} min)")
    print(f"           Warning Fourier num (Fo_tau) = {res['Fo_tau']:.4f}  "
          f"{'[LOW Fo WALL < 0.15!]' if res['Fo_tau'] < 0.15 else '[diffusively reachable]'}")
    print(f"  [Step 3] Fault Observability-to-Safety Ratio (r0 = {args.r0_mm:.1f} mm, sigma_T = {args.sigma_T:.2f} K)")
    print(f"           Min detectable P_min (clean) = {res['P_min_clean_W']:.2f} W")
    print(f"           Min detectable P_min (drift) = {res['P_min_nuis_W']:.2f} W")
    print(f"           Runaway trigger power P_crit = {res['P_crit_W']:.2f} W (T2 = {T2_C:.1f} deg C)")
    print(f"           Observability ratio Pi_fault = {res['Pi_fault_clean']:.3f} (clean) / {res['Pi_fault_nuis']:.3f} (with drift)")
    print("-" * 76)
    print(f"  VERDICT   : {res['phase_clean']} (clean)  |  {res['phase_nuis']} (drift-aware)")
    print(f"  MECHANISM : {res['dominant_mechanism']}")
    print(f"  ACTION    : {res['bms_recommendation']}")
    print("=" * 76)


if __name__ == "__main__":
    main()
