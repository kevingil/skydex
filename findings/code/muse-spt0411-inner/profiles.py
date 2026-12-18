"""Retrospective cross-night comparison of apparent [O II] widths.
Use observed widths throughout. A common width is not a general lens model.
"""
from measure import read, fit, model, least_squares, np
import csv
import sys
from collections import defaultdict


def profile(u, f, width):
    # Refit redshift, both amplitudes and the local continuum for each spectrum.
    window = (u >= 7145) & (u <= 7181) & np.isfinite(f)
    wave, flux = u[window], f[window]
    amp = flux.max() - np.median(flux)

    def residual(p):
        return model(wave, np.insert(p, 1, width)) - flux

    return least_squares(
        residual, [.9219, .7 * amp, amp, np.median(flux), 0],
        bounds=([.920, 0, 0, -np.inf, -np.inf], [.924, np.inf, np.inf, np.inf, np.inf]),
        x_scale="jac"
    ).fun


def comparison():
    s = defaultdict(list)
    for row in read("spectra.csv"):
        if row["line"] == "O2":
            key = (row["region"], row["block"], row["ap"])
            s[key].append((float(row["air"]), float(row["flux"])))
    for aperture in ("fixed", "small", "wide"):
        data = {(r, n): np.asarray(s[r, n, aperture]).T for r in "AB" for n in "0123"}
        for train, test in [("01", "23"), ("23", "01")]:
            widths = {r: fit(*np.mean([data[r, n] for n in train], axis=0))[1] for r in "AB"}
            for n in test:
                for r, other in [("A", "B"), ("B", "A")]:
                    u, f = data[r, n]
                    rms = [np.sqrt(np.mean(profile(u, f, widths[k])**2)) for k in (r, other)]
                    yield dict(aperture=aperture, train=train, test=n, region=r,
                               own_width=round(widths[r], 5), swapped_width=round(widths[other], 5),
                               own_rms=round(rms[0], 5), swapped_rms=round(rms[1], 5),
                               ratio=round(rms[1]/rms[0], 5))


def check():
    rows = list(comparison())
    for a, b in zip(rows, read("profiles.csv"), strict=True):
        for k, v in a.items():
            if isinstance(v, str):
                assert v == b[k]
            else:
                assert np.isclose(v, float(b[k]), atol=0.0001)
    print("Lower residual with own width:", sum(r["ratio"] > 1 for r in rows), "of", len(rows))


if __name__ == "__main__":
    rows = list(comparison())
    w = csv.DictWriter(sys.stdout, rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
