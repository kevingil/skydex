"""Spatial controls on both oxygen lines. No annulus subtraction or spatial filtering."""
from pathlib import Path
import sys
import csv
import hashlib
import numpy as np
from astropy.io import fits
from measure import read, center, mad


def positions():
    # Relative to the strong-line centroid. MUSE 0.2 arcsec/pixel.
    yield "knot", 0., 0.
    for i, theta in enumerate(np.arange(12) * np.pi / 6):
        yield "ring%02d" % i, 8*np.cos(theta), 8*np.sin(theta)
    # Western residual and southeast wide search trial 4. The latter
    # differs by (-27,-30) pixels in the registered wide-field maps.
    for tag, count, dx, dy in [("west", 4, 13.684, -10.462), ("southeast", 8, -27, -30)]:
        for i in range(1, count+1):
            yield tag + str(i), dx*i/count, dy*i/count


def measure(folder):
    align = read("alignment.csv")
    for row in read("inputs.csv"):
        j, band = row["key"].split("-")
        if band not in ["O3", "weak"]:
            continue
        q = align[int(j)]
        with fits.open(folder / (row["key"]+".fits")) as h:
            dat = h["DATA"].data
            assert hashlib.sha256(dat.tobytes()).hexdigest() == row["science_sha"]
            y, x = np.indices(dat.shape[1:])
            x = x - 111.316 - float(q["x"])
            y = y - 118.462 - float(q["y"])
            u = float(row["start"]) + 1.25*np.arange(len(dat)) - center(band)
            side = (abs(u) > 10) & (abs(u) < 42)
            for label, dx, dy in positions():
                a = dat[:, (x-dx)**2 + (y-dy)**2 <= 2.5**2]
                good = np.all(np.isfinite(a), axis=0)
                total = a.shape[1]
                a = a[:, good]
                if good.mean() < .85:
                    raise ValueError((label, row["key"], "incomplete coverage", good.mean()))
                f = a.mean(axis=1)
                resid = f - np.polyval(np.polyfit(u[side], f[side], 1), u)

                def amplitude(v):
                    g = np.exp(-0.5*((u-v)/1.35)**2)
                    return (g@resid)/(g@g)

                ctrl = np.array([amplitude(t) for t in np.r_[-42:-10:2,12:44:2]])
                amp = amplitude(0) - np.median(ctrl)
                yield dict(product=j, line=band, site=label, used=a.shape[1], total=total, west=round(dx*.2, 4),
                           north=round(dy*.2, 4), excess=round(amp, 5),
                           contrast=round(amp/mad(ctrl), 5))


def check(folder=None):
    saved = read("localize.csv")
    if folder is not None:
        for new, old in zip(measure(folder), saved, strict=True):
            for key, v in new.items():
                if isinstance(v, str):
                    assert old[key] == v
                else:
                    assert np.isclose(v, float(old[key]), atol=0.0001)
    for j in "01234":
        for band in ("O3", "weak"):
            values = {r["site"]: float(r["contrast"]) for r in saved
                      if r["line"] == band and r["product"] == j}
            controls = [v for k,v in values.items() if k.startswith("ring")]
            assert len(controls) == 12
            print(j, band, "knot, ring max, west2, southeast2", *(round(v, 2) for v in
                  (values["knot"], max(controls), values["west2"], values["southeast2"])))


if __name__ == "__main__":
    rows = list(measure(Path(sys.argv[1])))
    w = csv.DictWriter(sys.stdout, rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
