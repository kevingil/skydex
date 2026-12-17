#!/usr/bin/env python3
"""Reproduce exact 95% CL surface-density and UVLF upper limits from summary.json."""
import json
from pathlib import Path

d = json.loads((Path(__file__).parent / "summary.json").read_text(encoding="utf-8"))
g = d["geometry_and_uvlf"]
print(f"Deduplicated 8-band A_eff = {g['A_eff_all_deg2']:.4f} deg^2 ({g['A_eff_all_arcmin2']:.1f} arcmin^2)")
print(f"95% CL surface density limit (0 survivors): < {3.00 / g['A_eff_all_arcmin2']:.5f} arcmin^-2")
print("\nTier A (z ~ 15.0-17.2, F184-dropout / F213-only) 95% CL UVLF limits:")
for row in g["tier_a_uvlf"]:
    if row["M_UV"] <= -23.0:
        print(f"  M_UV={row['M_UV']:5.1f} | C_peak={row['peak_comp']*100:4.1f}% @ z={row['z_peak']} | V_eff={row['V_eff_Mpc3']:10,.0f} Mpc^3 | phi_95% < {3.00/row['V_eff_Mpc3']:.2e}")
print("\nTier B (z ~ 13.3-15.0, F158-dropout / F184+F213) 95% CL UVLF limits:")
for row in g["tier_b_uvlf"]:
    if row["M_UV"] <= -22.5:
        print(f"  M_UV={row['M_UV']:5.1f} | C_peak={row['peak_comp']*100:4.1f}% @ z={row['z_peak']} | V_eff={row['V_eff_Mpc3']:10,.0f} Mpc^3 | phi_95% < {3.00/row['V_eff_Mpc3']:.2e}")
print(f"\nRaw L3 F158 refutations: {len(d['tier_b_f158_dropout_raw_l3_refutations_all18'])}/18 detected at +3.8s to +32.4s")
