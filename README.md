# Battery Thermal Observability Auditor



> **Live Interactive Web Tool (No Install Required):** [Launch Battery Thermal Observability Auditor](https://zhouyufzu.github.io/battery-thermal-observability/)

Companion open-source web app and 1-second CLI audit tool for:
> **Physical limits of thermal sensing in large-format batteries**

## Interactive Web App (GitHub Pages)

Once GitHub Pages is enabled for this repository (`Settings -> Pages -> Deploy from a branch -> main / (root)`), readers can open the interactive auditor directly in any browser with zero installation:

- **100% client-side 3D finite-volume solver** (`64³` Cartesian / `64×64` axisymmetric cylindrical) verified against `audit_battery_pack.py` across all 9 commercial & next-generation presets (`< 0.02%` numerical difference, ~60 ms runtime).
- Real-time **$(Bi_\perp, Fo_\tau, \Pi_{\mathrm{fault}})$** screening, heat crossing time $\tau_D$, and interactive **22-cell Universal Design Map** with bilingual **EN / 中文** toggle.
- Supports both direct `h_eff` and full cooling-stack resistance (`h_cool + TIM + R_cont`) including cold-plate sensor attenuation multipliers.

## Command-Line Tool (`audit_battery_pack.py`)

```bash
pip install -r requirements.txt

# Audit built-in commercial presets
python audit_battery_pack.py --preset 280ah-liquid
python audit_battery_pack.py --preset 280ah-air
python audit_battery_pack.py --preset 587ah

# Audit a custom prismatic pack with explicit TIM and contact resistance
python audit_battery_pack.py --form box --Lx_mm 71 --Ly_mm 174 --Lz_mm 207 \
    --k_perp 0.80 --k_para 24.0 --rho_cp 2.35e6 \
    --h_cool 1200 --t_tim_mm 1.5 --k_tim 1.5 --R_cont 5e-4 \
    --T2_C 198.4 --tau_s 300 --sigma_T 0.5
```

## Governing Physical Laws

1. **Cooling boundary lock**: $\Delta T_{\mathrm{surf}}/\Delta T_{\mathrm{core}} = (1 + Bi_\perp/2)^{-1}$, boundary Fisher information $I_{\mathrm{surf}} \propto Bi_\perp^{-2}$.
2. **Diffusive thickness wall**: $P_{\min}(\tau) \propto (1 + Bi_\perp)\exp(1/(4Fo_\tau))$ for $Fo_\tau \ll 1$.
3. **Cooling-invariant bulk EIS closure**: $T_{\mathrm{core}} = (1 + d/2)T_{\mathrm{EIS}} - (d/2)T_{\mathrm{surf}}$ ($Fo \ge 0.8$).
4. **Universal safety observability ratio**: $\Pi_{\mathrm{fault}} = P_{\min}(\tau)/P_{\mathrm{crit}}(T_2) \ge 1$ defines Phase III surface blindness.

## License

MIT License — see `LICENSE`.
