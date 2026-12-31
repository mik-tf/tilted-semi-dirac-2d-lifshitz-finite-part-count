"""Generate publication figures for the 2D tilted massive semi-Dirac paper."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

from verify import T_z_1d_unit_square, direct_2d_bs, qrq_unit_square_spectrum

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "figures"
INTRO_FIG_DIR = ROOT / "intro" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
INTRO_FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10.5,
    "axes.titlesize": 11.5,
    "axes.labelsize": 10.5,
    "legend.fontsize": 9.5,
    "figure.dpi": 200,
    "savefig.dpi": 220,
})

# Okabe-Ito palette
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_BLACK = "#222222"


def make_fig1_convergence():
    """Figure 1: Convergence of 2D s^{5/2} K_E eigenvalues to 1D T_z^{(4)} as s -> 0^+."""
    s_vals = np.array([0.20, 0.14, 0.10, 0.07, 0.05])
    z = 0.001
    ev_1d = T_z_1d_unit_square(z, Ny=300)
    ev_2d_list = np.array([direct_2d_bs(float(s), z=z, Ny=80)[:4] for s in s_vals])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    # Panel A: Leading eigenvalue mu_1 (ground channel, diverges as z^{-1/4} when z -> 0^+)
    ax1.plot(s_vals, ev_2d_list[:, 0], "o-", color=C_BLUE, lw=2.0, ms=5.5,
             label=r"2D $s^{5/2}\mu_1(K_E)$")
    ax1.axhline(ev_1d[0], color=C_ORANGE, ls="--", lw=1.6,
                label=rf"1D $T_z^{{(4)}}$ limit ({ev_1d[0]:.4f})")
    ax1.set_xlabel(r"Gap parameter $s = \sqrt{1 - t^2}$")
    ax1.set_ylabel(r"Rescaled eigenvalue $s^{5/2}\mu_1$")
    ax1.set_title(r"Leading ground channel ($z = 10^{-3}$)")
    ax1.invert_xaxis()
    ax1.grid(True, alpha=0.25)
    ax1.legend(frameon=True, loc="lower right")

    # Panel B: Excited eigenvalues mu_2, mu_3, mu_4 vs thresholds 1/12 and T_z^{(4)}
    colors = [C_BLUE, C_GREEN, C_PURPLE]
    for j in range(1, 4):
        ax2.plot(s_vals, ev_2d_list[:, j], "o-", color=colors[j - 1], lw=1.8, ms=5.0,
                 label=rf"2D $s^{{5/2}}\mu_{j+1}$")
        ax2.axhline(ev_1d[j], color=colors[j - 1], ls=":", lw=1.3, alpha=0.9)
    ax2.axhline(1.0 / 12.0, color=C_BLACK, ls="--", lw=1.5,
                label=r"Threshold $1/g = 1/12$")
    ax2.annotate(r"$\lambda_2(T_z^{(4)}) > 1/12$",
                 xy=(0.16, ev_1d[1]), xytext=(0.105, 0.089),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.2, shrinkB=0),
                 fontsize=9, color=C_BLUE)
    ax2.set_xlabel(r"Gap parameter $s = \sqrt{1 - t^2}$")
    ax2.set_ylabel(r"Rescaled eigenvalue $s^{5/2}\mu_j$")
    ax2.set_title(r"Excited channels vs. $T_z^{(4)}$ (dotted) at $z = 10^{-3}$")
    ax2.invert_xaxis()
    ax2.set_ylim(0.012, 0.162)
    ax2.grid(True, alpha=0.25)
    ax2.legend(frameon=True, loc="upper left", fontsize=8.4, ncol=2)

    fig.savefig(FIG_DIR / "fig1_bs_convergence.png")
    plt.close(fig)


def make_fig2_qrq_and_rayleigh():
    """Figure 2: Top spectrum of QRQ on [0,1] against 1/g thresholds and Rayleigh witness."""
    ev_qrq, _ = qrq_unit_square_spectrum(600)
    ray = 8.0 * (1.0 - 1.0 / np.sqrt(2.0)) / (15.0 * np.sqrt(np.pi))
    hs = 1.0 / np.sqrt(3.0 * np.pi)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    # Panel A: Spectrum of QRQ + bounds
    idx = np.arange(1, 7)
    ax1.bar(idx, ev_qrq[:6], width=0.58, color=C_BLUE, alpha=0.82, edgecolor=C_BLACK, lw=0.8,
            label=r"$\lambda_k(Q R Q)$")
    ax1.axhline(ray, color=C_GREEN, ls="-.", lw=1.8,
                label=rf"Rayleigh witness ({ray:.4f})")
    ax1.axhline(1.0 / 12.0, color=C_ORANGE, ls="--", lw=1.6,
                label=r"$1/g = 1/12 \approx 0.0833$")
    ax1.axhline(hs, color=C_PURPLE, ls=":", lw=1.8,
                label=rf"$\|R\|_{{\mathrm{{HS}}}} = 1/\sqrt{{3\pi}} \approx {hs:.3f}$")
    ax1.set_xticks(idx)
    ax1.set_xlabel(r"Eigenvalue index $k$ in $h^\perp$")
    ax1.set_ylabel(r"Eigenvalue $\lambda_k(Q R Q)$")
    ax1.set_title(r"Finite-part spectrum on $[0, 1]$ ($D = 1$)")
    ax1.set_ylim(0, 0.52)
    ax1.grid(True, axis="y", alpha=0.25)
    ax1.legend(frameon=True, loc="upper right", fontsize=8.3)

    # Panel B: Asymptotic counting function N(g) = 1 + n_{>1/g}(QRQ)
    gs = np.linspace(0.5, 45.0, 900)
    counts = np.array([1 + int(np.sum(ev_qrq > 1.0 / g)) for g in gs])
    ax2.step(gs, counts, where="post", color=C_BLUE, lw=2.2,
             label=r"$1 + n_{>1/g}(Q R Q)$ (numerical)")
    ax2.plot([1.0], [1.0], "o", color=C_GREEN, ms=7.5, zorder=5,
             label=r"Certified exact $(g=1, N=1)$")
    ax2.plot([12.0], [2.0], "s", color=C_ORANGE, ms=7.5, zorder=5,
             label=r"Certified exact $(g=12, N=2)$")
    ax2.set_xlabel(r"Coupling strength $g = v \, s^{-5/2}$")
    ax2.set_ylabel(r"Limiting upper-gap count $N_{(0, s)}$")
    ax2.set_title(r"Discrete eigenvalue staircase on $[0, 1]^2$")
    ax2.set_yticks([1, 2, 3, 4])
    ax2.set_ylim(0.6, 4.4)
    ax2.grid(True, alpha=0.25)
    ax2.legend(frameon=True, loc="upper left", fontsize=8.8)

    fig.savefig(FIG_DIR / "fig2_qrq_counting.png")
    plt.close(fig)


def make_fig3_intro_dispersion():
    """Figure 3 (also for companion intro): Semi-Dirac dispersion tilt & bound-state emergence."""
    ky = np.linspace(-2.2, 2.2, 400)
    D = 1.0
    t_sub = 0.0
    t_tilt = 0.88
    s_tilt = np.sqrt(1.0 - t_tilt**2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.7), constrained_layout=True)

    # Panel A: Energy bands along ky at kx = 0 for t = 0 and t = 0.88
    ax1.plot(ky, np.sqrt(ky**2 + D**2), ls=":", color="#888888", lw=1.4, label=r"$t = 0$ bands")
    ax1.plot(ky, -np.sqrt(ky**2 + D**2), ls=":", color="#888888", lw=1.4)
    ep = t_tilt * ky + np.sqrt(ky**2 + D**2)
    em = t_tilt * ky - np.sqrt(ky**2 + D**2)
    ax1.plot(ky, ep, color=C_BLUE, lw=2.1, label=rf"$t = {t_tilt}$ upper/lower")
    ax1.plot(ky, em, color=C_BLUE, lw=2.1)
    ax1.axhspan(-D * s_tilt, D * s_tilt, color=C_GREEN, alpha=0.18,
                label=rf"Open gap $(-D s, D s)$")
    ax1.set_xlabel(r"Linear momentum $k_y$ ($k_x = 0$)")
    ax1.set_ylabel(r"Energy $E$")
    ax1.set_title(r"Tilted dispersion and shrinking gap $2 D s$")
    ax1.set_xlim(-2.2, 2.2)
    ax1.set_ylim(-2.5, 3.85)
    ax1.grid(True, alpha=0.25)
    ax1.legend(frameon=True, loc="upper left", fontsize=8.3)

    # Panel B: Anisotropic k_x^4 vs k_y^2 contour and 1/sqrt(|y-y'|) finite part
    z_grid = np.geomspace(1e-4, 0.1, 45)
    J1 = float(mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.pi ** (mp.mpf(3) / 2)))
    ev_z = np.array([T_z_1d_unit_square(float(z), Ny=200)[:3] for z in z_grid])
    ax2.loglog(z_grid, ev_z[:, 0], color=C_ORANGE, lw=2.2, label=r"Ground channel $\propto z^{-1/4}$")
    ax2.loglog(z_grid, ev_z[:, 1], color=C_BLUE, lw=2.0, label=r"2nd channel $\to \lambda_1(Q R Q)$")
    ax2.loglog(z_grid, ev_z[:, 2], color=C_GREEN, lw=2.0, label=r"3rd channel $\to \lambda_2(Q R Q)$")
    ax2.axhline(1.0 / 12.0, color=C_BLACK, ls="--", lw=1.3, label=r"$1/g = 1/12$")
    ax2.set_xlabel(r"Normalized gap distance $z = (D s - E) / s^3$")
    ax2.set_ylabel(r"Eigenvalue of $T_z^{(4)}$")
    ax2.set_title(r"Rank-1 $z^{-1/4}$ divergence vs. finite channels")
    ax2.set_ylim(0.024, 11.0)
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(frameon=True, loc="upper right", fontsize=8.3)

    fig.savefig(FIG_DIR / "fig3_tilt_and_channels.png")
    fig.savefig(INTRO_FIG_DIR / "fig1_tilt_and_channels.png")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1_convergence()
    make_fig2_qrq_and_rayleigh()
    make_fig3_intro_dispersion()
    print("Figures written successfully.")
