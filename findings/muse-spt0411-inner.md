---
id: muse-spt0411-inner
name: "Two oxygen peaks with different line widths behind SPT J0411"
short_description: "Two patches of gas share a redshift but differ in spectral width."
claim: "Four MUSE nights place two [O II] peaks 6.53″ apart at z ≈ 0.9219. The northwest peak consistently has broader observed lines, including in a cross-night prediction test."
claim_type: candidate
kind: "Candidate association of two gas regions with distinct observed line profiles"
uat: [1558, 584, 670]
moving: false
discoverer: "Kevin (@kevingil)"
discovered_date: "2026-12-16"
coords: {ra_deg: 62.796127, dec_deg: -48.327938}
identifiers: []
viewer: figure
images:
  cutout: findings/assets/muse-spt0411-inner/field.webp
  cutout_label: "VLT/MUSE · [O II] in cyan, nearby continuum in amber · N up, E left"
  fov_arcsec: 22
  scale_label: "22″ field"
  figure: findings/assets/muse-spt0411-inner/spectra.webp
  figure_caption: "Fixed apertures A and B. The oxygen lines are separated by about 5.35 Å. Hydrogen falls near the red edge of the instrument. Each profile is normalized independently."
summary_rows:
  - {label: "Gas redshift", value: "≈ 0.9219"}
  - {label: "Lookback time", value: "7.61 Gyr", dim: "Planck18"}
  - {label: "Aperture separation", value: "6.53″"}
  - {label: "Foreground cluster", value: "z ≈ 0.424"}
  - {label: "Published outer arc", value: "z ≈ 1.771"}
reproduce:
  command: "python3 findings/code/muse-spt0411-inner/verify.py"
  data_inputs: "ESO VLT/MUSE programme 116.28YT.001, blocks 4468252, 4468255, 4468258 and 4468249. Science hashes and raw exposure names in inputs.csv."
  files:
    - {path: findings/code/muse-spt0411-inner/alignment.csv, label: "alignment.csv"}
    - {path: findings/code/muse-spt0411-inner/archive.py, label: "archive.py"}
    - {path: findings/code/muse-spt0411-inner/continuum.csv, label: "continuum.csv"}
    - {path: findings/code/muse-spt0411-inner/controls.csv, label: "controls.csv"}
    - {path: findings/code/muse-spt0411-inner/coordinates.csv, label: "coordinates.csv"}
    - {path: findings/code/muse-spt0411-inner/counter.csv, label: "counter.csv"}
    - {path: findings/code/muse-spt0411-inner/discovery.csv, label: "discovery.csv"}
    - {path: findings/code/muse-spt0411-inner/figure.py, label: "figure.py"}
    - {path: findings/code/muse-spt0411-inner/geometry.csv, label: "geometry.csv"}
    - {path: findings/code/muse-spt0411-inner/geometry.py, label: "geometry.py"}
    - {path: findings/code/muse-spt0411-inner/inputs.csv, label: "inputs.csv"}
    - {path: findings/code/muse-spt0411-inner/lens_cases.csv, label: "lens_cases.csv"}
    - {path: findings/code/muse-spt0411-inner/lens_check.py, label: "lens_check.py"}
    - {path: findings/code/muse-spt0411-inner/methods.txt, label: "Methods, selection and model limitations"}
    - {path: findings/code/muse-spt0411-inner/measure.py, label: "measure.py"}
    - {path: findings/code/muse-spt0411-inner/oxygen.csv, label: "oxygen.csv"}
    - {path: findings/code/muse-spt0411-inner/pairing.csv, label: "pairing.csv"}
    - {path: findings/code/muse-spt0411-inner/parity.csv, label: "parity.csv"}
    - {path: findings/code/muse-spt0411-inner/peaks.csv, label: "peaks.csv"}
    - {path: findings/code/muse-spt0411-inner/requirements.txt, label: "requirements.txt"}
    - {path: findings/code/muse-spt0411-inner/results.csv, label: "results.csv"}
    - {path: findings/code/muse-spt0411-inner/selection.csv, label: "selection.csv"}
    - {path: findings/code/muse-spt0411-inner/sensitivity.csv, label: "sensitivity.csv"}
    - {path: findings/code/muse-spt0411-inner/spectra.csv, label: "spectra.csv"}
    - {path: findings/code/muse-spt0411-inner/verify.py, label: "verify.py"}
    - {path: findings/code/muse-spt0411-inner/profiles.py, label: "profiles.py"}
    - {path: findings/code/muse-spt0411-inner/profiles.csv, label: "profiles.csv"}
    - {path: findings/code/muse-spt0411-inner/apertures.py, label: "apertures.py"}
    - {path: findings/code/muse-spt0411-inner/apertures.csv, label: "apertures.csv"}
credit:
  observed_by: "ESO VLT/MUSE programme 116.28YT.001. Registration against ESA Euclid DR1."
  measured_by: "Kevin (@kevingil), with AI-assisted analysis using OpenAI Codex"
  found_by: "Kevin (@kevingil), with OpenAI Codex. See prior Euclid lens identification below."
data:
  survey: "ESO Science Archive, MUSE integral field spectroscopy"
  release: "Observed 21, 22, 24 and 25 October 2025, released October 2026"
  usage_rules: "Based on observations collected at the European Southern Observatory under ESO programme 116.28YT.001. Credit the original observers and archive. Euclid DR1 catalog used for astrometry."
known_check:
  date: "2026-12-18"
  sources: ["SIMBAD", "NED", "VizieR", "Gaia DR3", "Legacy Surveys DR10", "Euclid Q1 and DR1", "SPT-GMOS", "ESO telbib", "INSPIRE", "arXiv", "SkyDex"]
  result: "The foreground lens, outer arc and northwest spiral were identified previously. SkyDex spt0411-euclid-pair is 43.5″ from A and concerns different positions, redshifts and exposures. We found no previous paired width measurement here. Search coverage is incomplete."
reported_to: "not yet"
---

## Plain-language summary

Two patches of glowing gas behind a galaxy cluster look almost identical in redshift. But one consistently spreads its light over a wider range of wavelengths, a clue for astronomers testing whether the cluster shows us the same source twice.

## Introduction

[Euclid Q1](https://arxiv.org/pdf/2503.15330v1#page=10) flagged a spiral near the northwest patch. The [outer arc](https://arxiv.org/pdf/2611.15891#page=4) and the [previous SkyDex finding](https://skydex.org/spt0411-euclid-pair) concern different sources. We tested whether the oxygen line widths at two inner positions are interchangeable.

## Methods

Across four October 2025 nights, VLT/MUSE recorded the [O II] doublet through the glare of the central galaxy and near the spiral. We measured each width on the first two nights, then fitted the later spectra with either their own predicted width or the other region’s width, allowing redshift, intensities and continuum to vary. We reversed the nights and varied aperture size, centering and sky subtraction.

## Results

The peaks are **6.53″ apart** and their fitted redshifts differ by about 8 km/s, below one spectral pixel. With the widths exchanged, the root mean square residual was 2.76–4.14 times as large on the two later nights in 0.7″ apertures. The direction of the effect persisted in the reverse test.

| Region | ICRS position in degrees | Combined z | Nightly fitted σ |
|---|---|---:|---:|
| A southeast | 62.796127, −48.327938 | 0.921886 | 1.04–1.08 Å |
| B northwest | 62.794372, −48.326549 | 0.921936 | 1.64–1.78 Å |

## Discussion

The closest Gaia DR3 entries lie 20.84″ from A and 24.49″ from B. The widths include instrumental broadening and unresolved gas motions. We recognized the doublet after inspecting all nights, so the comparisons are exploratory. The outer-arc lens model and a model with two gas flows predict the later spectra almost equally well. Finer velocity maps and independent predictions of matching features could test the lens interpretation, which remains open.
