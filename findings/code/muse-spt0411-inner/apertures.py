"""Check observed oxygen widths after moving each aperture or omitting local sky."""
from pathlib import Path
import csv
import sys
import hashlib
from measure import np, fits, read, align, fit, points, bell


def compute(folder):
    for t in read("inputs.csv"):
        j, k = t["key"].split("-")
        if k != "O2":
            continue
        q = align[int(j)]
        with fits.open(folder / (j+"-O2.fits")) as h:
            a = h["DATA"].data
            assert hashlib.sha256(a.tobytes()).hexdigest() == t["science_sha"]
            u = float(t["start"]) + 1.25*np.arange(len(a))
            y, x = np.indices(a.shape[1:])
            for region, (px, py) in points.items():
                for dx, dy in [(0,0),(-1,0),(1,0),(0,-1),(0,1)]:
                    r = np.hypot(x-px-float(q["x"])-dx, y-py-float(q["y"])-dy)
                    core = r <= 3.5
                    spec = np.average(a[:, core], axis=1, weights=bell(r[core], 1.6))
                    sky = np.nanmean(a[:, (r >= 5) & (r <= 8)].astype(float), axis=1)
                    for subtract in [0,1]:
                        p = fit(u, spec - subtract*sky)
                        yield dict(night=j, region=region, dx=dx, dy=dy, sky=subtract,
                                   sigma_A=round(p[1], 5), z=round(p[0], 7))


def check(folder=None):
    data = read("apertures.csv")
    if folder is not None:
        for new, old in zip(compute(folder), data, strict=True):
            for key, v in new.items():
                if isinstance(v, str):
                    assert v == old[key]
                else:
                    assert np.isclose(v, float(old[key]), atol=1e-6)
    for j in "0123":
        by_region = [[float(r["sigma_A"]) for r in data if r["night"] == j and
                      r["region"] == region] for region in "AB"]
        a,b = by_region
        assert len(a) == len(b) == 10
        print(j, "width ranges A and B", min(a),max(a),min(b),max(b))


if __name__ == "__main__":
    rows = list(compute(Path(sys.argv[1])))
    w = csv.DictWriter(sys.stdout, rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
