"""Numerical and symbolic verification for the 2D tilted massive semi-Dirac
Lifshitz edge counting law (pure NumPy, SymPy, and mpmath; no SciPy).
"""
import mpmath as mp
import numpy as np
import sympy as sp


def check_symbolic_identities():
    print("=== 1. SymPy Symbolic Verification ===")
    kx, ky, D, E, t, s, q, p, z = sp.symbols("kx ky D E t s q p z", real=True)
    # 1. Completed-square identity with s^2 = 1 - t^2
    lhs = (t * ky - E) ** 2 - (kx**4 + ky**2 + D**2)
    rhs = -(s**2 * (ky + t * E / s**2) ** 2 + kx**4 + D**2 - E**2 / s**2)
    diff_sq = sp.simplify((lhs - rhs).subs(s**2, 1 - t**2))
    assert diff_sq == 0, f"Completed square mismatch: {diff_sq}"
    print("  [PASS] Completed-square denominator identity == 0")

    # 2. Exact 2x2 matrix inverse check
    I2 = sp.eye(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    H0_E = (t * ky - E) * I2 + kx**2 * sx + ky * sy + D * sz
    adj = (E - t * ky) * I2 + kx**2 * sx + ky * sy + D * sz
    denom = s**2 * (ky + t * E / s**2) ** 2 + kx**4 + D**2 - E**2 / s**2
    prod = sp.simplify((H0_E * adj - denom * I2).subs(s**2, 1 - t**2))
    assert prod == sp.zeros(2), f"Inverse identity mismatch: {prod}"
    print("  [PASS] 2x2 resolvent numerator * (H0 - E) == denom * I")

    # 3. Rescaled numerator decomposition
    adj_rescaled = sp.simplify(
        sp.expand(s * adj.subs({kx: sp.sqrt(s) * q, ky: p - t * E / s**2}).subs(E, D * s - z * s**3)).subs(t**2, 1 - s**2)
    )
    Bs_z = (D - z * s**2) * (I2 - t * sy) + s * D * sz
    target_num = Bs_z + s * p * (sy - t * I2) + s**2 * q**2 * sx
    diff_num = sp.simplify(sp.expand(adj_rescaled - target_num).subs(t**2, 1 - s**2))
    assert diff_num == sp.zeros(2), f"Rescaled numerator mismatch: {diff_num}"
    print("  [PASS] Rescaled numerator == B_s(z) + s p (sigma_y - t I) + s^2 q^2 sigma_x")

    # 4. B_s(0) rank-one projection identity
    Bs0 = D * (I2 - t * sy) + s * D * sz
    bs0_sq = sp.simplify(sp.expand(Bs0 * Bs0 - 2 * D * Bs0).subs(s**2, 1 - t**2))
    assert bs0_sq == sp.zeros(2), f"B_s(0)^2 != 2D B_s(0): {bs0_sq}"
    assert sp.simplify(Bs0.trace()) == 2 * D
    assert sp.simplify(sp.expand(Bs0.det()).subs(s**2, 1 - t**2)) == 0
    print("  [PASS] B_s(0)^2 == 2 D B_s(0), Tr(B_s(0)) == 2D, det(B_s(0)) == 0")

    # 5. Closed-form Hilbert-Schmidt norm and Rayleigh integral on [0, 1]^2
    y, yp = sp.symbols("y yp", real=True)
    hs2_expr = (2 / sp.pi) * sp.integrate(sp.integrate(y - yp, (yp, 0, y)), (y, 0, 1))
    assert sp.simplify(hs2_expr - sp.Rational(1, 3) / sp.pi) == 0
    I_len = lambda L: 2 * sp.integrate((L - y) * sp.sqrt(y), (y, 0, L))
    I1 = I_len(1)
    Ihalf = I_len(sp.Rational(1, 2))
    ray_expr = (I1 - 4 * Ihalf) / sp.sqrt(sp.pi)
    ray_exact = 8 * (1 - 1 / sp.sqrt(2)) / (15 * sp.sqrt(sp.pi))
    assert sp.simplify(ray_expr - ray_exact) == 0
    # 6. Exact ||Q R Q||_HS^2 on [0, 1]^2
    Ru = -(sp.integrate(sp.sqrt(y - yp), (yp, 0, y)) + sp.integrate(sp.sqrt(yp - y), (yp, y, 1))) / sp.sqrt(sp.pi)
    norm_Ru2 = sp.simplify(sp.integrate(Ru**2, (y, 0, 1)))
    uRu = sp.simplify(sp.integrate(Ru, (y, 0, 1)))
    hs2_qrq = sp.simplify(hs2_expr - 2 * norm_Ru2 + uRu**2)
    assert sp.simplify(hs2_qrq - (sp.Rational(13, 75) / sp.pi - sp.Rational(1, 24))) == 0
    print("  [PASS] Exact ||R||_HS^2 = 1/(3 pi), ||QRQ||_HS^2 = 13/(75 pi) - 1/24, and Rayleigh witness")


def check_mpmath_constants():
    print("\n=== 2. High-Precision mpmath Constants ===")
    mp.mp.dps = 30
    Phi1_exact = mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.pi ** (mp.mpf(3) / 2))
    # 1D reduction: Phi(1) = (1/(4 sqrt(2) pi)) * int_{-inf}^{inf} (p^2 + 1)^(-3/4) dp
    Phi1_quad = (1 / (2 * mp.sqrt(2) * mp.pi)) * mp.quad(
        lambda v: 2 * v / mp.sqrt(mp.sin(v * v)) if v > 0 else mp.mpf(2),
        [0, mp.sqrt(mp.pi / 2)],
    )
    err_Phi1 = abs(Phi1_exact - Phi1_quad)
    assert err_Phi1 < mp.mpf("1e-25"), f"Phi(1) quadrature mismatch: {err_Phi1}"
    print(f"  Phi(1) = {mp.nstr(Phi1_exact, 20)} (quad err {mp.nstr(err_Phi1, 3)})")

    # Finite-part integral I(d) = int dq/(2pi) (exp(-q^2 d) - 1)/q^2 = -sqrt(d/pi)
    for d in [mp.mpf("0.25"), mp.mpf("1.0"), mp.mpf("2.5")]:
        I_num = mp.quad(
            lambda q: (mp.exp(-(q**2) * d) - 1) / (q**2) if abs(q) > 1e-8 else -d + d**2 * q**2 / 2,
            [-mp.inf, mp.inf],
        ) / (2 * mp.pi)
        I_ex = -mp.sqrt(d / mp.pi)
        err_I = abs(I_num - I_ex)
        assert err_I < mp.mpf("1e-18"), f"I({d}) mismatch: {err_I}"
    print("  [PASS] Finite-part kernel int dq/(2pi) (exp(-q^2 d)-1)/q^2 == -sqrt(d/pi)")

    hs2 = 1 / (3 * mp.pi)
    hs2_qrq = mp.mpf(13) / (75 * mp.pi) - mp.mpf(1) / 24
    ray = 8 * (1 - 1 / mp.sqrt(2)) / (15 * mp.sqrt(mp.pi))
    assert hs2 < 1 and ray > mp.mpf(1) / 12 and hs2_qrq < mp.mpf(2) / 144
    print(f"  ||R||_HS^2 = {mp.nstr(hs2, 16)}, ||QRQ||_HS^2 = {mp.nstr(hs2_qrq, 16)} < 2/144, Rayleigh = {mp.nstr(ray, 16)} > 1/12")


def qrq_unit_square_spectrum(Ny):
    ys = (np.arange(Ny) + 0.5) / Ny
    dy = 1.0 / Ny
    R = -np.sqrt(np.abs(ys[:, None] - ys[None, :]) / np.pi) * dy
    u = np.ones(Ny) / np.sqrt(Ny)
    Q = np.eye(Ny) - np.outer(u, u)
    QRQ = Q @ R @ Q
    ev = np.sort(np.linalg.eigvalsh(0.5 * (QRQ + QRQ.T)))[::-1]
    hs2 = float(np.sum(R**2))
    return ev, hs2


def T_z_1d_unit_square(z, D=1.0, Ny=300):
    ys = (np.arange(Ny) + 0.5) / Ny
    dy = 1.0 / Ny
    dy_mat = np.abs(ys[:, None] - ys[None, :])
    u_q = np.linspace(-5.5, 5.5, 441)
    du_q = u_q[1] - u_q[0]
    q = 0.15 * np.sinh(u_q)
    dq = 0.15 * np.cosh(u_q) * du_q
    m = np.sqrt(q**4 + 2 * D * z)
    K1d = np.einsum(
        "k,kij->ij",
        (D * dq / (2 * np.pi * m)),
        np.exp(-m[:, None, None] * dy_mat[None, :, :]),
    ) * dy
    ev = np.sort(np.linalg.eigvalsh(0.5 * (K1d + K1d.T)))[::-1]
    return ev


def direct_2d_bs(s, z, D=1.0, sign_t=1, Nx=7, Ny=80, U_fn=None, xlim=(0.0, 1.0), ylim=(0.0, 1.0)):
    """Compute eigenvalues of s^{5/2} K_E for E = D*s - z*s^3 using fine sinh-clustered q quadrature."""
    t = sign_t * np.sqrt(1.0 - s * s)
    x0, x1 = xlim
    y0, y1 = ylim
    dx = (x1 - x0) / Nx
    dy = (y1 - y0) / Ny
    xs = x0 + (np.arange(Nx) + 0.5) * dx
    ys = y0 + (np.arange(Ny) + 0.5) * dy
    if U_fn is None:
        W = np.ones((Nx, Ny))
    else:
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        W = np.sqrt(np.maximum(0.0, U_fn(X, Y)))

    u_q = np.linspace(-5.5, 5.5, 401)
    du_q = u_q[1] - u_q[0]
    q = 0.15 * np.sinh(u_q)
    dq = 0.15 * np.cosh(u_q) * du_q
    a = 2 * D * z - (z * z) * (s * s)
    M_q = np.sqrt(q**4 + a)

    dy_u = np.arange(-(Ny - 1), Ny) * dy
    exp_y = np.exp(-M_q[:, None] * np.abs(dy_u[None, :]))
    I0 = exp_y / (2.0 * M_q[:, None])
    I1 = (0.5j * np.sign(dy_u[None, :])) * exp_y

    c_I = (D - z * s * s) * I0 - s * t * I1
    c_x = (s * s * (q[:, None] ** 2)) * I0
    c_y = -(D - z * s * s) * t * I0 + s * I1
    c_z = s * D * I0

    dx_u = np.arange(-(Nx - 1), Nx) * dx
    ex_x = np.exp(1j * np.sqrt(s) * dx_u[:, None] * q[None, :]) * (dq[None, :] / (2 * np.pi))
    g00 = ex_x @ (c_I + c_z)
    g11 = ex_x @ (c_I - c_z)
    g01 = ex_x @ (c_x - 1j * c_y)
    g10 = ex_x @ (c_x + 1j * c_y)

    ix = np.arange(Nx)[:, None] - np.arange(Nx)[None, :] + (Nx - 1)
    iy = np.arange(Ny)[:, None] - np.arange(Ny)[None, :] + (Ny - 1)
    area = dx * dy

    def assemble(g):
        K_raw = area * g[ix[:, :, None, None], iy[None, None, :, :]]
        K_mat = K_raw.transpose(0, 2, 1, 3).reshape(Nx * Ny, Nx * Ny)
        w_flat = W.reshape(-1)
        return (w_flat[:, None] * K_mat) * w_flat[None, :]

    K2d = np.block([[assemble(g00), assemble(g01)], [assemble(g10), assemble(g11)]])
    ev = np.sort(np.linalg.eigvalsh(0.5 * (K2d + K2d.conj().T)))[::-1]
    return ev


def check_unit_square():
    print("\n=== 3. Unit Square Spectrum & Convergence (D = 1, U = 1_{[0,1]^2}) ===")
    for Ny in [400, 600]:
        ev_qrq, hs2 = qrq_unit_square_spectrum(Ny)
        print(f"  QRQ (Ny={Ny}): top 5 = {np.round(ev_qrq[:5], 6)}, ||R||_HS^2 = {hs2:.8f}")
    assert abs(hs2 - 1.0 / (3.0 * np.pi)) < 1e-5
    assert ev_qrq[0] > 1.0 / 12.0 > ev_qrq[1]

    print("  1D T_z^{(4)} convergence as z -> 0^+:")
    J1 = float(mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.pi ** (mp.mpf(3) / 2)))
    for z in [0.01, 0.001, 0.0001]:
        ev_1d = T_z_1d_unit_square(z)
        pred_top = 2.0 * J1 * (2.0 * z) ** (-0.25) - 8.0 / (15.0 * np.sqrt(np.pi))
        print(f"    z={z:7.4f}: top5={np.round(ev_1d[:5], 6)} (top asymp {pred_top:.6f})")

    print("  2D Birman-Schwinger s^{5/2} K_E convergence as s -> 0^+ (z = 0.001):")
    ev_1d_ref = T_z_1d_unit_square(0.001)
    errs = []
    for s in [0.20, 0.10, 0.05]:
        ev_2d = direct_2d_bs(s, z=0.001)
        err = np.max(np.abs(ev_2d[:5] - ev_1d_ref[:5]))
        errs.append(err)
        c1 = int(np.sum(ev_2d > 1.0))
        c12 = int(np.sum(ev_2d > 1.0 / 12.0))
        print(f"    s={s:.2f}: top5={np.round(ev_2d[:5], 6)}, max_diff={err:.5f}, count(g=1)={c1}, count(g=12)={c12}")
        assert c1 == 1 and c12 == 2
    assert errs[2] < errs[1] < errs[0] and errs[2] < 0.003

    # Negative tilt check t = -sqrt(1 - s^2)
    ev_neg = direct_2d_bs(0.05, z=0.001, sign_t=-1)
    neg_diff = np.max(np.abs(ev_neg[:5] - direct_2d_bs(0.05, z=0.001, sign_t=1)[:5]))
    assert neg_diff < 1e-12
    print("  [PASS] Negative tilt t -> -1^+ matches positive tilt spectrum (diff < 1e-12)")

    # Two-endpoint open-gap discrete energy check at s = 0.05 for g = 1 and g = 12
    # Evaluate s^{5/2} mu_j against 1/g near the bottom E ~ 0 and near the top edge E ~ s
    s_val = 0.05
    for g_val, expected_n in [(1.0, 1), (12.0, 2)]:
        # At z = 1e-4 (E near s), check count above 1/g_val; at z = (1 - 1e-3)/s_val^2 (E near 0), check zero exceedances above 1/g_val
        ev_near_top = direct_2d_bs(s_val, z=1e-4)
        ev_near_zero = direct_2d_bs(s_val, z=(1.0 - 1e-3) / (s_val**2))
        n_top = int(np.sum(ev_near_top > 1.0 / g_val))
        n_zero = int(np.sum(ev_near_zero > 1.0 / g_val))
        assert n_top == expected_n and n_zero == 0
        print(f"  [PASS] Open-gap spectral flow (s=0.05, g={g_val}): n(E~0)={n_zero}, n(E~s)={n_top}")


def check_asymmetric_smooth_potential():
    print("\n=== 4. Asymmetric Piecewise Smooth Compactly Supported Potential Check ===")
    # U(x, y) = (1 - x^2)(1 - y^2)(1 + 0.5 y) on [-1, 1]^2, D = 1.5
    D = 1.5
    U_fn = lambda x, y: (1.0 - x * x) * (1.0 - y * y) * (1.0 + 0.5 * y)
    Ny = 240
    ys = -1.0 + (np.arange(Ny) + 0.5) * (2.0 / Ny)
    dy = 2.0 / Ny
    # W_y(y) = int_{-1}^1 (1 - x^2) dx * (1 - y^2)(1 + 0.5 y) = (4/3)(1 - y^2)(1 + 0.5 y)
    Wy = (4.0 / 3.0) * (1.0 - ys * ys) * (1.0 + 0.5 * ys)
    h = np.sqrt(Wy)
    R = -D * h[:, None] * np.sqrt(np.abs(ys[:, None] - ys[None, :]) / np.pi) * h[None, :] * dy
    u_vec = h * np.sqrt(dy)
    u_hat = u_vec / np.linalg.norm(u_vec)
    Q = np.eye(Ny) - np.outer(u_hat, u_hat)
    ev_qrq = np.sort(np.linalg.eigvalsh(0.5 * (Q @ R @ Q + (Q @ R @ Q).T)))[::-1]

    # 1D T_z^{(4)} at z = 0.002
    u_q = np.linspace(-5.5, 5.5, 401)
    du_q = u_q[1] - u_q[0]
    q = 0.15 * np.sinh(u_q)
    dq = 0.15 * np.cosh(u_q) * du_q
    z = 0.002
    m = np.sqrt(q**4 + 2 * D * z)
    dy_mat = np.abs(ys[:, None] - ys[None, :])
    K1d = (
        h[:, None]
        * np.einsum("k,kij->ij", (D * dq / (2 * np.pi * m)), np.exp(-m[:, None, None] * dy_mat[None, :, :]))
        * h[None, :]
        * dy
    )
    ev_1d = np.sort(np.linalg.eigvalsh(0.5 * (K1d + K1d.T)))[::-1]
    ev_2d = direct_2d_bs(0.05, z=z, D=D, Nx=9, Ny=72, U_fn=U_fn, xlim=(-1.0, 1.0), ylim=(-1.0, 1.0))

    print(f"  Asymmetric QRQ top 4: {np.round(ev_qrq[:4], 6)}")
    print(f"  Asymmetric 1D T_z top 4: {np.round(ev_1d[:4], 6)}")
    print(f"  Asymmetric 2D s=0.05 top 4: {np.round(ev_2d[:4], 6)}")
    assert np.max(np.abs(ev_2d[:4] - ev_1d[:4])) < 0.02
    assert abs(ev_2d[1] - ev_qrq[0]) < 0.01
    print("  [PASS] Asymmetric piecewise smooth potential matches 1D T_z^{(4)} and Q R Q")


if __name__ == "__main__":
    check_symbolic_identities()
    check_mpmath_constants()
    check_unit_square()
    check_asymmetric_smooth_potential()
    print("\nALL PASS")
