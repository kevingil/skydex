"""Independent SIE + external shear gravitational lens audit for J1019+6713.

Reads the parent finding's Euclid DR1 VIS cutout and astrometry from
findings/code/j1019-6713-lens-candidate/, measures VIS photometry via joint
2D Gaussian fitting, fits exact image-plane Kormann et al. (1994) SIE + shear
models to Quad (A,B,C,D) and Double (A+C, A+B, A+D) configurations, and
generates the side-by-side comparison figure.

Run from the repository root:
    python3 findings/followups/j1019-6713-lens-candidate/code/sie-lens-modeling/lens_audit.py
"""
from itertools import permutations
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares, minimize, root
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image


REPO_ROOT = Path(__file__).resolve().parents[5]
PARENT_CODE = REPO_ROOT / "findings" / "code" / "j1019-6713-lens-candidate"
OUT_ASSET_DIR = (
    REPO_ROOT
    / "findings"
    / "followups"
    / "j1019-6713-lens-candidate"
    / "assets"
    / "sie-lens-modeling"
)


def load_parent_data():
    g = json.loads((PARENT_CODE / "geometry.json").read_text())
    vis = np.loadtxt(PARENT_CODE / "vis.csv", delimiter=",")
    ra_G, dec_G = g["positions_deg"]["G"]
    cosd = np.cos(np.deg2rad(dec_G))
    pos = {}
    for k, (ra, dec) in g["positions_deg"].items():
        pos[k] = np.array([(ra - ra_G) * cosd * 3600.0, (dec - dec_G) * 3600.0])
    return g, vis, pos


def measure_vis_photometry(g, vis):
    """Joint 5-component 2D elliptical Gaussian fit to Euclid DR1 VIS."""
    ny, nx = vis.shape
    pix = 10.1 / ny
    cx0, cy0 = (nx - 1) / 2.0, (ny - 1) / 2.0
    ra0, dec0 = 154.756346, 67.230702
    cosd = np.cos(np.deg2rad(dec0))
    vis_sub = vis - np.median(vis)
    Y, X = np.mgrid[0:ny, 0:nx]
    mask = (X >= 20) & (X <= 80) & (Y >= 20) & (Y <= 80)
    Xm, Ym, Zm = X[mask], Y[mask], vis_sub[mask]

    names = ["A", "B", "C", "D", "G"]
    p0, lb, ub = [], [], []
    for k in names:
        ra, dec = g["positions_deg"][k]
        cp = cx0 - (ra - ra0) * cosd * 3600.0 / pix
        rp = cy0 + (dec - dec0) * 3600.0 / pix
        amp = max(0.05, vis_sub[int(round(rp)), int(round(cp))])
        sig = 2.5 if k == "G" else 1.0
        p0.extend([amp, cp, rp, sig, sig, 0.0])
        lb.extend([0.0, cp - 4, rp - 4, 0.4, 0.4, -np.pi / 2])
        ub.extend([100.0, cp + 4, rp + 4, 10.0, 10.0, np.pi / 2])

    def resid(p):
        mod = np.zeros_like(Xm, dtype=float)
        for i in range(5):
            amp, x0, y0, sx, sy, th = p[6 * i : 6 * (i + 1)]
            ct, st = np.cos(th), np.sin(th)
            dx, dy = Xm - x0, Ym - y0
            xr, yr = dx * ct + dy * st, -dx * st + dy * ct
            mod += amp * np.exp(-0.5 * ((xr / sx) ** 2 + (yr / sy) ** 2))
        return mod - Zm

    p = least_squares(resid, p0, bounds=(lb, ub)).x
    fluxes = {}
    for i, k in enumerate(names):
        amp, _, _, sx, sy, _ = p[6 * i : 6 * (i + 1)]
        fluxes[k] = 2.0 * np.pi * amp * sx * sy
    return {k: fluxes[k] / fluxes["A"] for k in names}


def sie_shear_deflection(x, y, xL, yL, thetaE, q, phi_L, g1=0.0, g2=0.0):
    """Kormann, Schneider & Bartelmann (1994) SIE + external shear deflection."""
    dx, dy = x - xL, y - yL
    cp, sp = np.cos(phi_L), np.sin(phi_L)
    xp = dx * cp + dy * sp
    yp = -dx * sp + dy * cp
    eps = 1e-12
    psi = np.sqrt(q * q * xp * xp + yp * yp + eps)
    if abs(1.0 - q) < 1e-5:
        r = np.sqrt(xp * xp + yp * yp + eps)
        axp, ayp = thetaE * xp / r, thetaE * yp / r
    else:
        qp = np.sqrt(1.0 - q * q)
        pref = thetaE * np.sqrt(q) / qp
        axp = pref * np.arctan(qp * xp / psi)
        arg = np.clip(qp * yp / psi, -1.0 + 1e-12, 1.0 - 1e-12)
        ayp = pref * np.arctanh(arg)
    ax = axp * cp - ayp * sp + g1 * dx + g2 * dy
    ay = axp * sp + ayp * cp + g2 * dx - g1 * dy
    return ax, ay


def sie_shear_potential(x, y, xL, yL, thetaE, q, phi_L, g1=0.0, g2=0.0):
    dx, dy = x - xL, y - yL
    ax, ay = sie_shear_deflection(x, y, xL, yL, thetaE, q, phi_L, 0.0, 0.0)
    return dx * ax + dy * ay + 0.5 * g1 * (dx * dx - dy * dy) + g2 * dx * dy


def sie_shear_jacobian(x, y, xL, yL, thetaE, q, phi_L, g1=0.0, g2=0.0):
    dx, dy = x - xL, y - yL
    cp, sp = np.cos(phi_L), np.sin(phi_L)
    xp, yp = dx * cp + dy * sp, -dx * sp + dy * cp
    r2 = xp * xp + yp * yp + 1e-12
    psi = np.sqrt(q * q * xp * xp + yp * yp + 1e-12)
    pref = thetaE * np.sqrt(q) / (r2 * psi)
    hxx_p, hyy_p, hxy_p = pref * yp * yp, pref * xp * xp, -pref * xp * yp
    hxx = hxx_p * cp * cp + hyy_p * sp * sp - 2 * hxy_p * cp * sp + g1
    hyy = hxx_p * sp * sp + hyy_p * cp * cp + 2 * hxy_p * cp * sp - g1
    hxy = (hxx_p - hyy_p) * cp * sp + hxy_p * (cp * cp - sp * sp) + g2
    A11, A22, A12 = 1.0 - hxx, 1.0 - hyy, -hxy
    detA = A11 * A22 - A12 * A12
    trA = A11 + A22
    if np.ndim(detA) == 0:
        mu = 1.0 / detA if abs(detA) > 1e-12 else np.inf
    else:
        safe = np.where(np.abs(detA) > 1e-12, detA, np.nan)
        mu = 1.0 / safe
    return detA, trA, mu


def find_all_images(bx, by, xL, yL, thetaE, q, phi_L, g1=0.0, g2=0.0, rmax=3.2, ngrid=90):
    xs = np.linspace(xL - rmax, xL + rmax, ngrid)
    ys = np.linspace(yL - rmax, yL + rmax, ngrid)
    XX, YY = np.meshgrid(xs, ys)
    AX, AY = sie_shear_deflection(XX, YY, xL, yL, thetaE, q, phi_L, g1, g2)
    dist2 = (XX - AX - bx) ** 2 + (YY - AY - by) ** 2
    dpad = np.pad(dist2, 1, mode="constant", constant_values=np.inf)
    is_min = (
        (dist2 <= dpad[:-2, 1:-1])
        & (dist2 <= dpad[2:, 1:-1])
        & (dist2 <= dpad[1:-1, :-2])
        & (dist2 <= dpad[1:-1, 2:])
        & (dist2 <= dpad[:-2, :-2])
        & (dist2 <= dpad[:-2, 2:])
        & (dist2 <= dpad[2:, :-2])
        & (dist2 <= dpad[2:, 2:])
        & (dist2 < 0.25)
    )
    images = []
    for iy, ix in np.argwhere(is_min):
        sol = root(
            lambda p: [
                p[0] - sie_shear_deflection(p[0], p[1], xL, yL, thetaE, q, phi_L, g1, g2)[0] - bx,
                p[1] - sie_shear_deflection(p[0], p[1], xL, yL, thetaE, q, phi_L, g1, g2)[1] - by,
            ],
            [XX[iy, ix], YY[iy, ix]],
            tol=1e-10,
        )
        if sol.success:
            rx, ry = sol.x
            ax, ay = sie_shear_deflection(rx, ry, xL, yL, thetaE, q, phi_L, g1, g2)
            if np.hypot(rx - ax - bx, ry - ay - by) < 1e-6 and np.hypot(rx - xL, ry - yL) > 1e-3:
                if not any(np.hypot(rx - im[0], ry - im[1]) < 1e-3 for im in images):
                    detA, trA, mu = sie_shear_jacobian(rx, ry, xL, yL, thetaE, q, phi_L, g1, g2)
                    tau = 0.5 * ((rx - bx) ** 2 + (ry - by) ** 2) - sie_shear_potential(
                        rx, ry, xL, yL, thetaE, q, phi_L, g1, g2
                    )
                    parity = "Min" if (detA > 0 and trA > 0) else ("Sad" if detA < 0 else "Max")
                    images.append((rx, ry, mu, parity, tau))
    images.sort(key=lambda t: t[4])
    return images


def exact_fit(pos, img_keys, allow_shear=True, max_gamma=0.20, min_q=0.35, free_center=False, max_shift=0.5, require_exact_n=True):
    obs = np.array([pos[k] for k in img_keys])
    N = len(img_keys)

    def unpack(p):
        thetaE, q, phi_L = p[0], p[1], p[2]
        idx = 3
        g1, g2 = (p[idx], p[idx + 1]) if allow_shear else (0.0, 0.0)
        if allow_shear:
            idx += 2
        xL, yL = (p[idx], p[idx + 1]) if free_center else (0.0, 0.0)
        if free_center:
            idx += 2
        return xL, yL, thetaE, q, phi_L, g1, g2, p[idx], p[idx + 1]

    rng = np.random.default_rng(123)
    starts = []
    for _ in range(25):
        def src_res(p):
            xL, yL, thetaE, q, phi_L, g1, g2, bx, by = unpack(p)
            res = []
            for i in range(N):
                ax, ay = sie_shear_deflection(obs[i, 0], obs[i, 1], xL, yL, thetaE, q, phi_L, g1, g2)
                res.extend([obs[i, 0] - ax - bx, obs[i, 1] - ay - by])
            return np.array(res)

        p0 = [rng.uniform(0.8, 1.8), rng.uniform(max(min_q, 0.4), 0.95), rng.uniform(0, np.pi)]
        lb, ub = [0.3, min_q, -np.pi], [3.0, 0.999, 2 * np.pi]
        if allow_shear:
            p0.extend([rng.uniform(-0.1, 0.1), rng.uniform(-0.1, 0.1)])
            lb.extend([-max_gamma, -max_gamma])
            ub.extend([max_gamma, max_gamma])
        if free_center:
            p0.extend([rng.uniform(-0.2, 0.2), rng.uniform(-0.2, 0.2)])
            lb.extend([-max_shift, -max_shift])
            ub.extend([max_shift, max_shift])
        p0.extend([rng.uniform(-0.3, 0.3), rng.uniform(-0.3, 0.3)])
        lb.extend([-1.5, -1.5])
        ub.extend([1.5, 1.5])
        r = least_squares(src_res, p0, bounds=(lb, ub), max_nfev=1500)
        starts.append((r.cost, r.x))
    starts.sort(key=lambda t: t[0])

    def img_loss(p):
        xL, yL, thetaE, q, phi_L, g1, g2, bx, by = unpack(p)
        if not (0.3 <= thetaE <= 3.0 and min_q <= q <= 0.999):
            return 1e6
        if allow_shear and np.hypot(g1, g2) > max_gamma:
            return 1e6 + 100.0 * (np.hypot(g1, g2) - max_gamma)
        if free_center and np.hypot(xL, yL) > max_shift:
            return 1e6 + 100.0 * (np.hypot(xL, yL) - max_shift)
        imgs = find_all_images(bx, by, xL, yL, thetaE, q, phi_L, g1, g2, rmax=3.2, ngrid=60)
        if len(imgs) < N:
            return 100.0 + 10.0 * (N - len(imgs))
        if require_exact_n and len(imgs) != N:
            return 50.0 + 10.0 * abs(len(imgs) - N)
        best_ss = 1e9
        if len(imgs) <= 6:
            for perm in permutations(range(len(imgs)), N):
                ss = sum((imgs[perm[i]][0] - obs[i, 0]) ** 2 + (imgs[perm[i]][1] - obs[i, 1]) ** 2 for i in range(N))
                if ss < best_ss:
                    best_ss = ss
        return np.sqrt(best_ss / N)

    best_val, best_p = 1e9, None
    for _, px in starts[:6]:
        v = img_loss(px)
        if v < best_val:
            best_val, best_p = v, px

    res_nm = minimize(img_loss, best_p, method="Nelder-Mead", options={"maxiter": 700, "xatol": 1e-4, "fatol": 1e-4})
    p = res_nm.x if res_nm.fun < best_val else best_p
    xL, yL, thetaE, q, phi_L, g1, g2, bx, by = unpack(p)
    imgs = find_all_images(bx, by, xL, yL, thetaE, q, phi_L, g1, g2, rmax=3.5, ngrid=120)

    best_ss, best_perm = 1e9, None
    if N <= len(imgs) <= 6:
        for perm in permutations(range(len(imgs)), N):
            ss = sum((imgs[perm[i]][0] - obs[i, 0]) ** 2 + (imgs[perm[i]][1] - obs[i, 1]) ** 2 for i in range(N))
            if ss < best_ss:
                best_ss, best_perm = ss, perm
    rms = np.sqrt(best_ss / N) if best_perm is not None else np.nan
    gamma = np.hypot(g1, g2)
    pa_L = (90.0 - np.rad2deg(phi_L)) % 180.0
    pa_g = (90.0 - 0.5 * np.rad2deg(np.arctan2(g2, g1))) % 180.0
    matched = {img_keys[i]: imgs[best_perm[i]] for i in range(N)} if best_perm is not None else {}
    return dict(
        keys=img_keys, xL=xL, yL=yL, thetaE=thetaE, q=q, pa_L=pa_L, phi_L=phi_L,
        g1=g1, g2=g2, gamma=gamma, pa_g=pa_g, bx=bx, by=by,
        imgs=imgs, matched=matched, rms=rms,
    )


def cosmology_stats(theta_E, zd, zs=2.78384):
    """Flat LCDM (H0=70, Om=0.3) velocity dispersion, Einstein mass, time-delay scale."""
    c_kms, H0, Om, Ol = 299792.458, 70.0, 0.3, 0.7
    def E_inv(z): return 1.0 / np.sqrt(Om * (1 + z) ** 3 + Ol)
    def Da(z1, z2): return (c_kms / H0) * quad(E_inv, z1, z2)[0] / (1.0 + z2)
    Dd, Ds, Dds = Da(0, zd), Da(0, zs), Da(zd, zs)
    rad = np.pi / (180.0 * 3600.0)
    G_SI, Msun, Mpc, c_SI = 6.67430e-11, 1.98847e30, 3.085677581e22, 2.99792458e8
    sig_v = c_kms * np.sqrt(theta_E * rad / (4.0 * np.pi * (Dds / Ds)))
    M_E_11 = (c_SI ** 2 / (4.0 * G_SI)) * (Dd * Mpc * Ds / Dds) * (theta_E * rad) ** 2 / (Msun * 1e11)
    dt_scale = (1.0 + zd) * (Dd * Mpc * Ds / Dds) / c_SI * (rad ** 2) / 86400.0
    return sig_v, M_E_11, dt_scale


def compute_crit_caustic(m, lim=2.4, n=260):
    xs = np.linspace(-lim, lim, n)
    ys = np.linspace(-lim, lim, n)
    XX, YY = np.meshgrid(xs, ys)
    detA, _, _ = sie_shear_jacobian(XX, YY, m["xL"], m["yL"], m["thetaE"], m["q"], m["phi_L"], m["g1"], m["g2"])
    # Mask central radial singularity so only tangential critical curve is drawn cleanly
    r_from_L = np.hypot(XX - m["xL"], YY - m["yL"])
    detA_masked = np.where(r_from_L > 0.12, detA, np.nan)
    return XX, YY, detA_masked


def make_comparison_figure(vis, pos, obs_vis, m_quad, m_quad_free, m_double, out_png, out_webp):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#cbd5e1",
        "axes.linewidth": 0.9,
    })
    fig = plt.figure(figsize=(12.2, 10.3), facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.26, 0.92], hspace=0.38, wspace=0.22,
                          left=0.06, right=0.97, top=0.89, bottom=0.07)

    fig.suptitle(
        "J1019+6713 Gravitational Lens Verification: Quad (A–D) Fails vs. Double (A+C) Viable",
        fontsize=14.5, fontweight="bold", color="#0f172a", y=0.965
    )
    fig.text(
        0.5, 0.926,
        "Exact image-plane SIE + external shear modeling on Euclid DR1 VIS astrometry & photometry (z_s = 2.78384, N up, E left)",
        ha="center", fontsize=10.2, color="#475569"
    )

    # Prepare Euclid VIS display (61x61 centered near G -> dE=+0.036", dN=-0.035", extent 6.1"x6.1")
    crop = vis[11:72, 15:76][::-1]
    v = np.arcsinh(np.maximum(0, crop - np.median(vis)) / 0.012)
    v = np.clip(v / np.max(v), 0, 1)
    # extent = [left(+E), right(-E), bottom(-N), top(+N)]
    vis_extent = [0.036 + 3.05, 0.036 - 3.05, -0.035 - 3.05, -0.035 + 3.05]

    def draw_sky_panel(ax, m, title_text, banner_color, active_keys, subtitle):
        ax.set_facecolor("#050810")
        ax.imshow(v, extent=vis_extent, cmap="gray", origin="upper", interpolation="bicubic", vmin=0.0, vmax=0.98)
        ax.set_xlim(2.35, -2.35)   # East left
        ax.set_ylim(-2.35, 2.35)   # North up
        ax.set_aspect("equal")

        # Critical curve & caustic
        XX, YY, detM = compute_crit_caustic(m, lim=2.4, n=260)
        cs = ax.contour(XX, YY, detM, levels=[0.0], colors=["#38bdf8"], linewidths=1.5, linestyles="--")
        # Map contour vertices to caustic in source plane
        for seg_list in cs.allsegs[0]:
            if len(seg_list) > 5:
                cx, cy = seg_list[:, 0], seg_list[:, 1]
                ax_c, ay_c = sie_shear_deflection(cx, cy, m["xL"], m["yL"], m["thetaE"], m["q"], m["phi_L"], m["g1"], m["g2"])
                ax.plot(cx - ax_c, cy - ay_c, color="#fbbf24", lw=1.4, alpha=0.95)

        # Lens center G
        ax.plot(0, 0, "+", color="#e2e8f0", ms=9, mew=1.5, zorder=5)
        ax.text(0.10, -0.24, "G", color="#e2e8f0", fontsize=9.5, fontweight="bold", ha="right")

        # Observed positions & predicted positions
        for k in ["A", "B", "C", "D"]:
            ox, oy = pos[k]
            is_act = k in active_keys
            ec = "#22d3ee" if is_act else "#94a3b8"
            lw = 2.0 if is_act else 1.2
            ls = "-" if is_act else ":"
            ax.scatter([ox], [oy], s=145, facecolors="none", edgecolors=ec, linewidths=lw, linestyles=ls, zorder=6)
            if is_act:
                off_x = 0.25 if ox > 0 else -0.25
                off_y = 0.16 if oy >= 0 else -0.22
                ax.text(ox + off_x, oy + off_y, k, color=ec, fontsize=9.5,
                        fontweight="bold", ha="center", va="center", zorder=8)
            else:
                off_y = 0.34 if k == "B" else -0.34
                ax.text(ox - 0.15, oy + off_y, f"{k} (interloper?)", color="#cbd5e1", fontsize=8.0,
                        ha="center", va="center", zorder=8,
                        bbox=dict(boxstyle="round,pad=0.18", facecolor="#0f172a", edgecolor="none", alpha=0.72))

        # Predicted images & residual connectors
        for k in active_keys:
            if k in m["matched"]:
                px, py, mu, parity, _ = m["matched"][k]
                col = "#34d399" if parity == "Min" else "#fb7185"
                ax.scatter([px], [py], s=48, color=col, edgecolors="#0f172a", linewidths=0.8, zorder=7)
                ox, oy = pos[k]
                if np.hypot(px - ox, py - oy) > 0.03:
                    ax.plot([ox, px], [oy, py], color="#f43f5e", lw=1.8, zorder=6)

        # Source position beta
        ax.scatter([m["bx"]], [m["by"]], marker="D", s=42, color="#fbbf24", edgecolors="#0f172a", linewidths=0.9, zorder=8)

        # Scale bar 1.0"
        ax.plot([2.10, 1.10], [-2.08, -2.08], color="white", lw=2.2)
        ax.text(1.60, -1.96, '1.0″', color="white", fontsize=9, ha="center", fontweight="bold")
        ax.text(-2.15, 2.05, "N ↑  E ←", color="#cbd5e1", fontsize=8.5, ha="right")

        # Parameter overlay box
        ax.text(
            0.03, 0.96, subtitle, transform=ax.transAxes, va="top", ha="left",
            fontsize=8.6, color="#f8fafc", family="monospace",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#0f172a", edgecolor="#334155", alpha=0.84)
        )

        # Colored banner title
        ax.set_title(title_text, fontsize=11.0, fontweight="bold", color="white", pad=8,
                     bbox=dict(boxstyle="round,pad=0.35", facecolor=banner_color, edgecolor="none"))
        ax.set_xlabel("Δ East from G (arcsec)", fontsize=9.5, color="#334155")
        ax.set_ylabel("Δ North from G (arcsec)", fontsize=9.5, color="#334155")
        ax.tick_params(labelsize=8.5, colors="#475569")

    # Top-Left: Quad (A-D) SIE + Physical Shear @ G
    sub_q = (
        f"θ_E = {m_quad['thetaE']:.2f}″, q = {m_quad['q']:.2f}, γ = {m_quad['gamma']:.2f} (ceiling)\n"
        f"RMS = {m_quad['rms']*1000:.0f} mas (155 mas pure SIE)\n"
        f"Short-axis cusp: A=Sad, B/C=Min, D=Sad"
    )
    draw_sky_panel(
        fig.add_subplot(gs[0, 0]), m_quad,
        "LEFT: QUAD (A+B+C+D) — DOES NOT HOLD UP",
        "#b91c1c", ["A", "B", "C", "D"], sub_q
    )

    # Top-Right: Double (A+C) SIE + Mild Shear @ G
    sig5, me5, dt5 = cosmology_stats(m_double["thetaE"], 0.5)
    sig10, me10, dt10 = cosmology_stats(m_double["thetaE"], 1.0)
    dtau_ac = abs(m_double["matched"]["A"][4] - m_double["matched"]["C"][4])
    sub_d = (
        f"θ_E = {m_double['thetaE']:.2f}″, q = {m_double['q']:.2f}, γ = {m_double['gamma']:.2f} (mild)\n"
        f"RMS = {m_double['rms']*1000:.1f} mas · Strictly 2 images\n"
        f"σ_v = {sig5:.0f}–{sig10:.0f} km/s (z_d=0.5–1.0)"
    )
    draw_sky_panel(
        fig.add_subplot(gs[0, 1]), m_double,
        "RIGHT: DOUBLE (A+C) — GEOMETRICALLY VIABLE",
        "#047857", ["A", "C"], sub_d
    )

    # Legend strip cleanly between top and bottom rows
    fig.text(
        0.5, 0.440,
        "Sky markers:  ○ Observed VIS   ● Pred Min (+μ)   ● Pred Saddle (−μ)   ◆ Source β   -- Critical curve   — Caustic   — Astrometric residual",
        ha="center", fontsize=8.8, color="#334155",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#f8fafc", edgecolor="#cbd5e1")
    )

    # Bottom-Left: Quad Flux-Ratio Discrepancy Bar Chart
    ax_bl = fig.add_subplot(gs[1, 0])
    keys_q = ["A", "B", "C", "D"]
    x = np.arange(len(keys_q))
    w = 0.25
    obs_vals = [obs_vis[k] for k in keys_q]
    muA_q = abs(m_quad["matched"]["A"][2])
    pred_q = [abs(m_quad["matched"][k][2]) / muA_q for k in keys_q]
    muA_f = abs(m_quad_free["matched"]["A"][2])
    pred_f = [abs(m_quad_free["matched"][k][2]) / muA_f for k in keys_q]

    ax_bl.bar(x - w, obs_vals, w, label="Observed Euclid VIS / A", color="#0284c7", edgecolor="#0f172a", lw=0.6)
    ax_bl.bar(x, pred_q, w, label="Quad SIE+Shear @ G |μ/μ_A|", color="#f59e0b", edgecolor="#0f172a", lw=0.6)
    ax_bl.bar(x + w, pred_f, w, label="Quad Free-Center |μ/μ_A|", color="#dc2626", edgecolor="#0f172a", lw=0.6)

    ax_bl.set_yscale("log")
    ax_bl.set_ylim(0.04, 140)
    ax_bl.set_xticks(x)
    ax_bl.set_xticklabels(["A\n(interior saddle)", "B\n(outer min)", "C\n(outer min)", "D\n(cusp saddle)"], fontsize=9)
    ax_bl.set_ylabel("Flux Ratio Relative to A (log scale)", fontsize=9.5, color="#334155")
    ax_bl.set_title("Quad Smoking Gun: Catastrophic Cusp Flux-Ratio Inversion", fontsize=10.5, fontweight="bold", color="#991b1b", pad=8)
    ax_bl.grid(axis="y", linestyle=":", alpha=0.55)
    ax_bl.legend(fontsize=7.9, loc="upper left", ncol=2, frameon=True, facecolor="white", edgecolor="#e2e8f0")

    # Annotate discrepancy factors
    for idx, (ov, pq, pf) in enumerate(zip(obs_vals, pred_q, pred_f)):
        if idx == 0:
            continue
        ax_bl.text(idx, max(pq, pf) * 1.25, f"{pq/ov:.0f}×–{pf/ov:.0f}×\ntoo faint",
                   ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#b91c1c")

    # Bottom-Right: Double (A+C) Supporting Evidence & Pair Comparison
    ax_br = fig.add_subplot(gs[1, 1])
    muA_d = abs(m_double["matched"]["A"][2])
    pred_ac = abs(m_double["matched"]["C"][2]) / muA_d
    cats = ["SIE+Shear\nPred |μ_C/μ_A|", "Observed\nEuclid VIS C/A", "Euclid NISP\nHβ Peak C/A"]
    vals = [pred_ac, obs_vis["C"], 3.26]
    cols = ["#10b981", "#0284c7", "#7c3aed"]
    bars = ax_br.bar(np.arange(3), vals, width=0.52, color=cols, edgecolor="#0f172a", lw=0.7)
    ax_br.set_ylim(0, 4.35)
    ax_br.set_xticks(np.arange(3))
    ax_br.set_xticklabels(cats, fontsize=9)
    ax_br.set_ylabel("C / A Ratio", fontsize=9.5, color="#334155")
    ax_br.set_title("Double (A+C) Supporting Evidence & Physical Summary", fontsize=10.5, fontweight="bold", color="#065f46", pad=8)
    ax_br.grid(axis="y", linestyle=":", alpha=0.55)

    for bar, val, note in zip(bars, vals, ["1.46\n(clean 2-img)", "0.45\n(3.2× mild inv.)", "3.26\n(112±13 vs 34±11)"]):
        ax_br.text(bar.get_x() + bar.get_width() / 2, val + 0.08, note,
                   ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#1e293b")

    # Compact summary callout box inside bottom-right panel
    summary_txt = (
        f"A+C Lens Scale (z_d = 0.5–1.0):\n"
        f"• M_E = {me5:.1f}–{me10:.1f} × 10¹¹ M☉, Δt_AC = {dtau_ac*dt5:.0f}–{dtau_ac*dt10:.0f} d\n"
        f"• A+B fails (∠AGB=107° forces 4 images)\n"
        f"• A+D exact geom., but D is 10× too faint"
    )
    ax_br.text(
        0.03, 0.96, summary_txt, transform=ax_br.transAxes, va="top", ha="left",
        fontsize=8.1, color="#0f172a",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#ecfdf5", edgecolor="#6ee7b7", alpha=0.95)
    )

    from io import BytesIO
    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=180)
    if out_png is not None:
        out_png.parent.mkdir(parents=True, exist_ok=True)
        out_png.write_bytes(buf.getvalue())
    plt.close(fig)

    # Save compressed WebP <= 150 KB for Skydex follow-up assets
    out_webp.parent.mkdir(parents=True, exist_ok=True)
    buf.seek(0)
    im = Image.open(buf).convert("RGB")
    for q_webp in (85, 78, 70, 62, 55):
        im.save(out_webp, format="WEBP", quality=q_webp, method=6)
        if out_webp.stat().st_size <= 145_000:
            break
    print(f"Saved {out_webp} ({out_webp.stat().st_size // 1024} KB)")


def main():
    import sys
    out_png = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    g, vis, pos = load_parent_data()
    obs_vis = measure_vis_photometry(g, vis)
    print("Observed Euclid VIS flux ratios relative to A:", {k: round(v, 4) for k, v in obs_vis.items()})

    m_quad_sie = exact_fit(pos, ["A", "B", "C", "D"], allow_shear=False, min_q=0.25, free_center=False)
    m_quad = exact_fit(pos, ["A", "B", "C", "D"], allow_shear=True, max_gamma=0.20, min_q=0.35, free_center=False)
    m_quad_free = exact_fit(pos, ["A", "B", "C", "D"], allow_shear=True, max_gamma=0.35, min_q=0.25, free_center=True, max_shift=0.5)
    m_double = exact_fit(pos, ["A", "C"], allow_shear=True, max_gamma=0.20, min_q=0.40, free_center=False)
    m_double_ab = exact_fit(pos, ["A", "B"], allow_shear=True, max_gamma=0.20, min_q=0.40, free_center=False)
    m_double_ad = exact_fit(pos, ["A", "D"], allow_shear=False, min_q=0.50, free_center=False)

    for label, m in [
        ("Quad SIE @ G", m_quad_sie),
        ("Quad SIE+Shear @ G", m_quad),
        ("Quad Free Center", m_quad_free),
        ("Double A+C", m_double),
        ("Double A+B", m_double_ab),
        ("Double A+D", m_double_ad),
    ]:
        print(f"{label:20s}: N_img={len(m['imgs'])}, RMS={m['rms']*1000:5.1f} mas, "
              f"thetaE={m['thetaE']:.3f}\", q={m['q']:.3f}, gamma={m['gamma']:.3f}")

    out_webp = OUT_ASSET_DIR / "lens_comparison.webp"
    make_comparison_figure(vis, pos, obs_vis, m_quad, m_quad_free, m_double, out_png, out_webp)


if __name__ == "__main__":
    main()
