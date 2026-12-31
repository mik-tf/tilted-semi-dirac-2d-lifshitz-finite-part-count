"""Exact rational crosscheck for the 2D tilted massive semi-Dirac
Lifshitz edge counting law (pure Python fractions; zero third-party deps).
"""
from fractions import Fraction


def check_completed_square():
    triples = [
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(12, 13)),
        (Fraction(8, 17), Fraction(15, 17)),
        (Fraction(-12, 13), Fraction(5, 13)),
    ]
    samples = [
        (Fraction(1, 2), Fraction(1, 3), Fraction(1), Fraction(1, 4)),
        (Fraction(-3, 4), Fraction(5, 7), Fraction(3, 2), Fraction(-1, 5)),
    ]
    count = 0
    for t, s in triples:
        assert t * t + s * s == 1
        for kx, ky, D, E in samples:
            lhs = (t * ky - E) ** 2 - (kx**4 + ky**2 + D**2)
            rhs = -(s**2 * (ky + t * E / (s * s)) ** 2 + kx**4 + D**2 - (E * E) / (s * s))
            assert lhs == rhs
            if abs(E) < D * s:
                assert -lhs > 0
            count += 1
    print(f"  [PASS] Completed-square rational identity ({count} checks)")


def check_2x2_resolvent_and_bs0():
    # Check real-valued Pauli algebra and B_s(0)^2 = 2 D B_s(0) using 2x2 complex tuples (re, im)
    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def csub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def mmul(A, B):
        return [
            [cadd(cmul(A[0][0], B[0][0]), cmul(A[0][1], B[1][0])),
             cadd(cmul(A[0][0], B[0][1]), cmul(A[0][1], B[1][1]))],
            [cadd(cmul(A[1][0], B[0][0]), cmul(A[1][1], B[1][0])),
             cadd(cmul(A[1][0], B[0][1]), cmul(A[1][1], B[1][1]))],
        ]

    Z = (Fraction(0), Fraction(0))
    One = (Fraction(1), Fraction(0))
    I_c = (Fraction(0), Fraction(1))

    triples = [
        (Fraction(3, 5), Fraction(4, 5), Fraction(1)),
        (Fraction(5, 13), Fraction(12, 13), Fraction(3, 2)),
        (Fraction(-8, 17), Fraction(15, 17), Fraction(2)),
    ]
    for t, s, D in triples:
        # B_s(0) = [[D(1+s), i*D*t], [-i*D*t, D(1-s)]]
        Bs0 = [
            [(D * (1 + s), Fraction(0)), (Fraction(0), D * t)],
            [(Fraction(0), -D * t), (D * (1 - s), Fraction(0))],
        ]
        sq = mmul(Bs0, Bs0)
        for i in range(2):
            for j in range(2):
                assert sq[i][j] == (2 * D * Bs0[i][j][0], 2 * D * Bs0[i][j][1])
        tr = cadd(Bs0[0][0], Bs0[1][1])
        det = csub(cmul(Bs0[0][0], Bs0[1][1]), cmul(Bs0[0][1], Bs0[1][0]))
        assert tr == (2 * D, Fraction(0)) and det == Z

        # Check (H0 - E) * adj == denom * I at sample (kx, ky, E)
        kx, ky, E = Fraction(1, 3), Fraction(-2, 5), Fraction(1, 7)
        tk_minus_E = t * ky - E
        H0_E = [
            [(tk_minus_E + D, Fraction(0)), (kx * kx, -ky)],
            [(kx * kx, ky), (tk_minus_E - D, Fraction(0))],
        ]
        adj = [
            [(-tk_minus_E + D, Fraction(0)), (kx * kx, -ky)],
            [(kx * kx, ky), (-tk_minus_E - D, Fraction(0))],
        ]
        prod = mmul(H0_E, adj)
        denom = s**2 * (ky + t * E / (s * s)) ** 2 + kx**4 + D**2 - (E * E) / (s * s)
        assert prod == [[(denom, Fraction(0)), Z], [Z, (denom, Fraction(0))]]
        assert One == (Fraction(1), Fraction(0)) and I_c == (Fraction(0), Fraction(1))
    print(f"  [PASS] 2x2 resolvent inverse and B_s(0)^2 = 2 D B_s(0) ({len(triples)} triples)")


def check_unit_square_rational_bounds():
    pi_lo = Fraction(223, 71)
    pi_hi = Fraction(22, 7)
    sqrt2_lo = Fraction(7, 5)
    assert sqrt2_lo * sqrt2_lo < 2
    assert pi_lo > Fraction(78, 25)

    # Bound 1 (g = 1): ||R||_HS^2 = 1/(3*pi) < 1/(3*pi_lo) < 1
    r_hs2_upper = Fraction(1, 3) / pi_lo
    assert r_hs2_upper == Fraction(71, 669) and r_hs2_upper < 1

    # Bound 2 (g = 12): Rayleigh witness > 1/12 using 1 - 1/sqrt(2) > 2/7 and pi < 22/7
    one_minus_inv_sqrt2_lo = Fraction(1) - Fraction(1) / sqrt2_lo
    assert one_minus_inv_sqrt2_lo == Fraction(2, 7)
    lhs_sq = (Fraction(96) * one_minus_inv_sqrt2_lo) ** 2
    rhs_sq = Fraction(225) * pi_hi
    assert lhs_sq == Fraction(36864, 49) and rhs_sq == Fraction(34650, 49) and lhs_sq > rhs_sq

    # Bound 3 (g = 12 nonresonance): ||Q R Q||_HS^2 = 13/(75*pi) - 1/24 < 2/144
    qrq_at_78_25 = Fraction(13, 75) / Fraction(78, 25) - Fraction(1, 24)
    qrq_upper = Fraction(13, 75) / pi_lo - Fraction(1, 24)
    assert qrq_at_78_25 == Fraction(2, 144) and qrq_upper < Fraction(2, 144)
    print(f"  [PASS] Unit-square exact rational bounds (1/(3*pi_lo)={r_hs2_upper}, (96*(1-1/sqrt(2)))^2>{lhs_sq}>{rhs_sq}, QRQ_upper={qrq_upper}<2/144)")


def main():
    print("=== Exact Rational Crosscheck ===")
    check_completed_square()
    check_2x2_resolvent_and_bs0()
    check_unit_square_rational_bounds()
    print("ALL CROSSCHECKS PASS")


if __name__ == "__main__":
    main()
