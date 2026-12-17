---
id: "roman-1023-8band-f213-z15-frontier-null"
name: "Eight-Band (F062–F213) NASA Roman Program 1023 z = 13.3–17.2 Galaxy Frontier Null"
short_description: "First 8-band Roman F213 search (0.46 deg², 309 cells) yields 0 vetted z>13.5 galaxies (<0.00181/arcmin²)"
claim: "An eight-band (F062–F213) search across 309 valid NASA Roman Program 1023 sky cells (deduplicated A_eff = 0.4606 deg² = 1,658.1 arcmin², median F213 5σ = 25.58 AB) yields 0 vetted z = 13.3–17.2 dropout galaxies after multi-visit, optical, Gaia bright-star, and 18/18 raw L3 F158 pixel forced-aperture vetting."
hunt: redshift-frontier-z14
topic: extragalactic
kind: high-redshift-null-constraint
status: finding
discoverer: "Wilson Ching Wai Fung (@wilsoncwfung)"
discovered: "2026-12-17"
survey: "NASA Roman Space Telescope WFI"
data_release: "NASA Roman Public Commissioning Program 1023 (L3/L4, 205p50 + 209p50)"
known_check: "2026-12-17 · Skydex jwst-dja-roman-p1084-z14-frontier-null, jwst-38-fields-z14-frontier-null, jwst-published-z14-candidates-audit, Naidu+2025 MoM-z14, Pan-STARRS1 DR2, Legacy Surveys DR9 North, Gaia DR3 · 100% disjoint from prior Roman P1084 NEP search (which lacked F213) and all JWST fields; first wide-field Roman F213 (2.13 μm) search extending past z = 14.44 into z = 15.0–17.2."
ra: 206.702325
dec: 49.071802
coordinates_note: "Coordinates of empirical recovery control ROMAN-1023-ODG1 (P1023-C3) inside the 0.4606 deg² Roman Program 1023 field (RA 206.1–207.2 deg, Dec +48.6–+50.0 deg)."
identifiers:
  - "ROMAN-1023-ODG1"
uat:
  - "High-redshift galaxies"
  - "Lyman-break galaxies"
  - "Luminosity function"
reported_to: "Skydex (primary open release; Zenodo archival DOI pending)"
reproduce:
  command: "python findings/code/roman-1023-8band-f213-z15-frontier-null/reproduce_uvlf_limits.py"
  files:
    - "findings/code/roman-1023-8band-f213-z15-frontier-null/summary.json"
    - "findings/code/roman-1023-8band-f213-z15-frontier-null/reproduce_uvlf_limits.py"
assets:
  - path: "findings/assets/roman-1023-8band-f213-z15-frontier-null/figure.webp"
    caption: "Top-left: Monte Carlo completeness C(z) for Tier B (F158-drop, z=13.3–15.0) and Tier A (F184-drop/F213-only, z=15.0–17.2) vs MoM-z14 (z=14.44). Top-right: Raw L3 F158 forced-aperture S/N (+3.8σ to +32.4σ) refuting 18/18 clean multi-visit L4 dropouts, with 3-band cutouts of S07 (+21.2σ in F158). Bottom-left: Eight-band raw L3 cutouts of empirical recovery control ROMAN-1023-ODG1 (F062/F087/F129 blank; 10–15σ across F146–F213). Bottom-right: Calibrated 95% CL UVLF limits vs JWST DPL trends and MoM-z14."
code:
  - path: "findings/code/roman-1023-8band-f213-z15-frontier-null/summary.json"
    description: "Exact deduplicated area audit, per-cell 8-band depths, 18/18 raw L3 F158 refutations, Tier A bright-star/single-visit ledger, control photometry, and Monte Carlo UVLF limits."
  - path: "findings/code/roman-1023-8band-f213-z15-frontier-null/reproduce_uvlf_limits.py"
    description: "Self-contained script reproducing all 95% CL surface-density and comoving UVLF upper limits from summary.json."
summary:
  - label: "Effective 8-band area"
    value: "0.4606 deg² (1,658.1 arcmin²; 309 valid cells, 0 overlap)"
  - label: "Median 5σ AB depths"
    value: "F146=27.19, F158=26.46, F184=26.23, F213=25.58 (0.2 arcsec aper)"
  - label: "Tier A (z ~ 15.0–17.2)"
    value: "0 survivors (<0.00181/arcmin²; φ_95% < 1.12e-6 at M_UV=-24.5)"
  - label: "Tier B (z ~ 13.3–15.0)"
    value: "0 survivors (18/18 refuted at +3.8σ to +32.4σ on raw L3 F158)"
  - label: "Empirical control"
    value: "ROMAN-1023-ODG1 (F213=24.81, +14.5σ; F062/F087/F129 < 1σ)"
---

## Overview

Prior wide-field NASA Roman searches past `MoM-z14` (`z = 14.44`; Naidu et al. 2025) used Program 1084 (NEP), which lacked `F213` (`1.95–2.30 μm`) and lost sensitivity past `z = 15`. I present the first complete eight-band (`F062`–`F213`) wide-field Roman frontier search across **Program 1023** (`205p50` + `209p50`, `b ≈ +66°`, `E(B-V) ≈ 0.01`), continuously probing `z = 13.3–15.0` (`F158`-dropouts) and **`z = 15.0–17.2` (`F184`-dropouts / `F213`-only)**.

## Deduplicated Geometry & Depth

Across 309 valid eight-band sky cells (`268` with `>= 2` `F213` visits), equal-area tangent-grid union mapping removes all tile-overlap double-counting (`1.34 deg²` gross bounding-box sum reduces to **`0.4715 deg²` = `1,697.3 arcmin²`** unique union at `20"` grid; `0.4520 deg²` at `15"`, `0.5007 deg²` at `30"`). Masking 450 `G < 14` Gaia DR3 stars (`10"` radius, `2.31%`) leaves **`A_eff = 0.4606 deg²` (`1,658.1 arcmin²`)** full 8-band (`0.4433 deg²` multi-visit `F213`). Median per-cell `0.2"` 5σ depths are `F062=26.72`, `F087=26.50`, `F106=26.42`, `F129=26.45`, `F146=27.19`, `F158=26.46`, `F184=26.23`, and `F213=25.58 AB`.

## Forensic Vetting & Control Recovery

- **Tier A (`F184`-dropouts / `F213`-only, `z = 15.0–17.2`):** From 153 raw catalog hits (`F213 >= 7σ`), edge masking (`103`) and Pan-STARRS1 + Legacy Surveys DR9 North optical vetting (`31`) left 19 optically-blank candidates. Multi-visit `F213` auditing killed **16/19** as single-visit artifacts; all **3/19** multi-visit hits sit `5.31"–6.72"` from bright Gaia stars (`G = 10.65–13.41`) with diffuse profiles (`aper04/aper02 = 3.1–3.6`), confirming `F213` optical ghosts. **0 survivors.**
- **Tier B (`F158`-dropouts / `F184 + F213`, `z = 13.3–15.0`):** Removing `F146` (`0.93–2.00 μm`) from the blue veto prevented any `z = 13.6–15.4` blind spot. Requiring `>= 2` independent visits in `F184` and `F213` plus zero detections across all visits of `F062`–`F158` eliminated single-visit `v01007` fixed-detector hot pixels (`aper04/aper02 ≈ 1.00`), leaving 23 candidates; Legacy DR9 + Gaia bright-star vetting left **18 clean optically-blank multi-visit candidates**. Direct raw L3 `F158` forced-aperture photometry (`cov = 0.999–1.000`) refuted **18/18 (`100%`)** at **`+3.8σ` to `+32.4σ`** (e.g., `S07`: `F184 = 24.81`, raw L3 `F158 = +21.2σ`). **0 survivors.**
- **Empirical Recovery Control (`ROMAN-1023-ODG1`):** The pipeline recovered an isolated (`>86"` from bright stars), multi-visit (`4` visits, `WFI01+WFI10`) optically-dark edge-on dusty disk (`ell = 0.71`), blank in raw L3 `F062` (`+0.6σ`), `F087` (`-0.4σ`), and `F129` (`+0.7σ`) and rising across `F146=26.14` (`+15.1σ`), `F158=26.09` (`+10.4σ`), `F184=25.34` (`+14.1σ`), and `F213=24.81 AB` (`+14.5σ`).

## Calibrated 95% CL Limits

Monte Carlo completeness over the empirical 309-cell depth table (Planck 2018, `β = -2`, `90%` extraction efficiency) yields `< 0.00181 arcmin⁻²` at `z = 15.0–17.2` and bright-end UVLF upper limits of **`φ_95% < 1.12, 1.41, 2.31, 8.86 × 10⁻⁶ Mpc⁻³ mag⁻¹`** at `M_UV = -24.5, -24.0, -23.5, -23.0` (`z ~ 15.0–17.2`; `V_eff` up to `2.68 × 10⁶ Mpc³`) and **`< 1.31, 1.40, 2.94 × 10⁻⁶ Mpc⁻³ mag⁻¹`** at `M_UV = -23.5, -23.0, -22.5` (`z ~ 13.3–15.0`). Full tables are in `findings/code/roman-1023-8band-f213-z15-frontier-null/summary.json`.
