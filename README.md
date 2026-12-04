# Open-source pack-audit tool

**Live Web App:** https://zhouyufzu.github.io/battery-thermal-observability/

Browser and CLI companion to:
> **Physical limits of thermal sensing in large-format batteries**

## Browser interface (zero-install, client-side)

Open the tool directly in any desktop or mobile browser at **[zhouyufzu.github.io/battery-thermal-observability](https://zhouyufzu.github.io/battery-thermal-observability/)**:

- **Finite-domain 3D Robin FVM**: Computes $P_{\min}(\tau)$ and chemistry-calibrated $P_{\mathrm{crit}}(T_2)$ and displays the 22-cell reference partition (7 Phase I, 9 Phase II, 6 Phase III).
- **Interactive $(Bi_\perp, Fo_\tau, \Pi_{\mathrm{fault}})$ Design Map & A/B Comparison**: Pin any baseline design (**A**) and adjust geometry, cooling stack (`h_cool + TIM + R_cont`), or chemistry to visualize the live **A → B** trajectory vector across the 22 reference cells.
- **1-Page 16:9 Engineering Audit Report Card**: One-click export of a `3200 × 1800 px` Retina PNG (or A4 landscape PDF) combining the high-res phase map, 2×2 physical diagnostics scorecard, 3 BMS co-design rules, and an offline-generated QR code linking straight back to the exact cell configuration.
- **Shareable Deep Links, Bilingual EN / 中文 Toggle & BibTeX Citation**: Every custom parameter change syncs automatically into a shareable URL.

## CLI (`audit_battery_pack.py`)

```bash
pip install -r requirements.txt

# Audit built-in commercial & next-generation presets
python audit_battery_pack.py --preset 280ah-liquid
python audit_battery_pack.py --preset 280ah-air
python audit_battery_pack.py --preset 4680-immersion
python audit_battery_pack.py --preset 587ah

# Audit a custom prismatic pack with explicit TIM and contact resistance
python audit_battery_pack.py --form box --Lx_mm 71 --Ly_mm 174 --Lz_mm 207 \
    --k_perp 0.80 --k_para 24.0 --rho_cp 2.35e6 \
    --h_cool 1200 --t_tim_mm 1.5 --k_tim 1.5 --R_cont 5e-4 \
    --T2_C 198.4 --tau_s 300 --sigma_T 0.5
```

## Solver scope

The browser and CLI versions use a separable 3D Robin finite-volume model of homogeneous anisotropic cells with series-lumped effective cooling h_eff. Detection uses a default 64³ Cartesian or 64 × 64 axisymmetric grid. Hotspot thresholds use finer grids. For the hotspot calculation, the browser caps in-plane box dimensions and cylinder height at 360 mm. Solver time varies with the case and device. The browser reports its solver time for each audit. The manuscript verification separately uses heterogeneous 3D FVM (aluminum can, thermal interface material, and copper busbars) and multi-region MATLAB FEM with Arrhenius kinetics.

## Governing Physical Laws

1. **Cooling boundary lock (Theorem 1)**: $\Delta T_{\mathrm{surf}}/\Delta T_{\mathrm{core}} = (1 + Bi_\perp/2)^{-1}$, with asymptotic boundary Fisher information $I_{\mathrm{surf}} \propto Bi_\perp^{-2}$ at strongly cooled monitored boundaries under fixed noise.
2. **Diffusive thickness wall (Theorem 2)**: For a sustained step fault in the short-time regime ($Fo_\tau \ll 1$),
   $$P_{\min}(\tau) \propto \frac{1 + 2Bi_\perp Fo_\tau}{a\sqrt{\tau}\,Fo_\tau^{2}}\exp\!\left(\frac{1}{4Fo_\tau}\right),$$
   which reduces to $(1 + 2Bi_\perp Fo_\tau)Fo_\tau^{-5/2}\exp(1/(4Fo_\tau))$ at fixed half-thickness $a$, and to $(1 + 2Bi_\perp Fo_\tau)Fo_\tau^{-3/2}\exp(1/(4Fo_\tau))$ at fixed warning window $\tau$.
3. **Cooling-invariant bulk EIS closure (Theorem 4)**: $T_{\mathrm{core}} = (1 + d/2)T_{\mathrm{EIS}} - (d/2)T_{\mathrm{surf}}$ ($d = 1$ slab, $d = 2$ cylinder), holding within `< 0.8%` transient error in the step-heating quasi-steady window ($Fo \ge 0.8$).
4. **Universal safety observability ratio**: $\Pi_{\mathrm{fault}} \equiv P_{\min}(\tau)/P_{\mathrm{crit}}(T_2) \ge 1$ defines Phase III surface blindness under the unified finite-domain Robin protocol ($\tau = 300\text{ s}$, $r_0 = 2.5\text{ mm}$, $P_{\mathrm{FA}} = 10^{-4}$, $P_D = 0.99$).

## License

MIT License — see `LICENSE`.
