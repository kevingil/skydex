---
parent: j1019-6713-lens-candidate
id: sie-lens-modeling
title: "SIE+shear lens modeling disfavors a 4-image quad while keeping an A+C double viable"
kind: follow-up
author: "Kevin Gil (@kevingil)"
date: 2026-12-20
summary: "Exact image-plane SIE+shear fits to the Euclid DR1 VIS positions and photometry show that a 4-image quad (A-D) leaves 116-155 mas RMS around G and a 68x-172x cusp flux-ratio deficit at D, whereas a 2-image double (A+C) fits to 0.0 mas with typical lens parameters."
images:
  figure: findings/followups/j1019-6713-lens-candidate/assets/sie-lens-modeling/lens_comparison.webp
  figure_caption: "Left: Exact image-plane SIE+shear quad fit (A, B, C, D) centered on G leaves 116 mas RMS (155 mas pure SIE) and predicts a short-axis cusp where D should be 68x-172x brighter than observed in Euclid VIS. Right: A 2-image double (A+C) centered on G fits to 0.0 mas RMS with mild shear (gamma=0.12), strictly 2 images, and physical deflector mass."
evidence:
  - label: "Euclid VIS flux ratios (relative to A)"
    value: "A = 1.000, B = 0.583, C = 0.452, D = 0.079 (joint 5-component 2D Gaussian fit)"
  - label: "Quad (A, B, C, D) SIE+shear @ G"
    value: "RMS = 116 mas (155 mas pure SIE); predicts |mu/mu_A| = 3.6-5.4 (B, C, D) vs 0.079 observed at D"
  - label: "Double (A+C) SIE+shear @ G"
    value: "RMS = 0.0 mas, strictly 2 images, theta_E = 1.18\", q = 0.93, gamma = 0.118, |mu_C/mu_A| = 1.46"
  - label: "Other 2-image pairs (A+B, A+D)"
    value: "A+B fails as a double (angle AGB = 107 deg forces 4 images); A+D fits pure SIE (0.0 mas) but D is 10x too faint"
reproduce:
  command: "python3 findings/followups/j1019-6713-lens-candidate/code/sie-lens-modeling/lens_audit.py"
  files:
    - path: findings/followups/j1019-6713-lens-candidate/code/sie-lens-modeling/lens_audit.py
      label: "Joint VIS photometry, exact image-plane SIE+shear lens solver, cosmology, and comparison figure"
  data_inputs: "Parent findings/code/j1019-6713-lens-candidate/geometry.json and vis.csv (Euclid DR1 VIS). Python 3, NumPy, SciPy, Matplotlib, Pillow."
---

## Findings

To test which image configurations of **J1019+6713** ($z_s = 2.78384$) are physically consistent with strong gravitational lensing by the central extended source **G**, I measured Euclid DR1 VIS photometry from `vis.csv` via a joint 5-component 2D Gaussian fit and solved the exact image-plane lens equation for Kormann, Schneider & Bartelmann (1994) Singular Isothermal Ellipsoid (SIE) + external shear models.

### 1. The 4-image quad (A + B + C + D) does not hold up

Relative to G, the four compact components sit at:
- **A**: `ΔE = +0.812″, ΔN = +0.378″` (`r = 0.896″`, PA `65.1°`) — **brightest in VIS (`1.000`)**
- **B**: `ΔE = -1.034″, ΔN = +1.157″` (`r = 1.552″`, PA `318.2°`) — VIS/A `0.583` (`Δm = +0.59`)
- **C**: `ΔE = -0.633″, ΔN = -1.402″` (`r = 1.538″`, PA `204.3°`) — VIS/A `0.452` (`Δm = +0.86`)
- **D**: `ΔE = -1.168″, ΔN = -0.307″` (`r = 1.208″`, PA `255.3°`) — VIS/A `0.079` (`Δm = +2.75`)

In any smooth elliptical lens potential, B–D–C forms a **short-axis cusp triplet** opposite the lone interior saddle **A**. Exact image-plane optimization reveals two severe failures:

| Quad Model | Center shift from G | $\theta_E$ | $q$ | $\gamma$ | Img RMS | Pred $\|\mu_B/\mu_A\|$ | Pred $\|\mu_C/\mu_A\|$ | Pred $\|\mu_D/\mu_A\|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| SIE @ G (no shear) | `0.00″` | `1.30″` | `0.50` | `0.00` | **155 mas** | `3.82` | `4.27` | `3.75` |
| SIE + shear @ G ($\gamma \le 0.20$) | `0.00″` | `1.27″` | `0.82` | `0.20` | **116 mas** | `3.56` | `3.91` | `5.37` |
| Free-center SIE + shear (underconstrained) | `0.32″` | `1.30″` | `0.64` | `0.27` | `0.0 mas` | `8.52` | `9.07` | `13.62` |
| **Observed Euclid VIS / A** | — | — | — | — | — | **0.583** | **0.452** | **0.079** |

- **Astrometric tension:** Centered on G, pure SIE leaves **155 mas RMS** (`>1.5` VIS pixels), and SIE + physical shear hits the $\gamma = 0.20$ ceiling while still leaving **116 mas RMS**. Reaching `0 mas` requires shifting the mass centroid `0.324″` off G toward A and invoking high shear ($\gamma = 0.273$) in an underconstrained 9-parameter fit to 8 coordinates.
- **Catastrophic cusp flux-ratio inversion:** Because A is closest to G (interior saddle, $|\mu_A| \approx 0.6\text{–}1.6$) while D is the middle saddle of the cusp triplet, every quad model predicts D to be **47×–172× brighter** relative to A than observed in VIS, and both outer minima B and C to be **6×–20× brighter** than observed. Differential dust extinction in G would dim A *most* (making the discrepancy worse), and microlensing cannot simultaneously suppress all three outer images by 1–2.7 mag relative to the interior saddle.

### 2. A 2-image double (A + C) remains geometrically and physically viable

Testing all 2-image configurations pairing confirmed quasar A (`z = 2.78384`) with a single counterimage around G:
- **Double (A + C) — Viable:** Centered strictly on G (`0.00″` offset), a nearly round SIE ($\theta_E = 1.18″$, $q = 0.93$) with mild external shear ($\gamma = 0.118$) reproduces A and C to **0.0 mas RMS** as a **strictly 2-image double** (source outside the astroid caustic; no unobserved counterimages). It predicts $|\mu_C/\mu_A| = 1.46$, compared to `0.45` in VIS (a milder `3.2×` inversion within the plausible range of microlensing and time-delay variability) and `3.26` in the parent NISP H$\beta$ peak fit (`C = 112 ± 13` vs `A = 34 ± 11`), where C is the strongest counterimage signal. For $z_d = 0.5\text{–}1.0$ (flat $\Lambda$CDM, $H_0 = 70$, $\Omega_m = 0.3$), $\theta_E = 1.18″$ implies a typical massive early-type deflector: $\sigma_v = 243\text{–}297\text{ km/s}$, $M_E = 3.1\text{–}6.1 \times 10^{11}\,M_\odot$, and arrival-time delay $\Delta t_{AC} = 49\text{–}129\text{ days}$.
- **Double (A + B) — Ruled out as a pure double:** The opening angle $\angle AGB = 106.9^\circ$ is too acute; any SIE + physical shear centered on G linking A and B produces a 4-image caustic with two bright unobserved counterimages.
- **Double (A + D) — Geometrically exact, photometrically disfavored:** A and D are nearly collinear across G ($\angle AGD = 190.2^\circ$) and fit a pure SIE ($\theta_E = 1.04″$, $q = 0.93$, $\gamma = 0$) to `0.0 mas`, but D is **10× fainter** in VIS (`0.079`) than predicted (`0.80`).

### Conclusion

This independent lensing audit strongly disfavors the 4-image quad interpretation (consistent with the parent finding's caution that D could be a foreground star) while supporting a **2-image double (A + C)** (or physical quasar pair) as the surviving lens hypothesis. Spatially resolved spectroscopy of C (to test whether its broad emission lines match A without the RGS180 trace-blending systematics that produced the negative peak at G) and a redshift for G remain the decisive tests.

*AI disclosure: Analysis, SIE+shear modeling script, and figure prepared by Kevin Gil (@kevingil) with Antigravity (Gemini).*
