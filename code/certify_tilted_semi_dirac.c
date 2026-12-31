/* Zero-libm C99 certifier for Theorem 3 and rational algebraic identities
 * of the 2D tilted massive semi-Dirac Lifshitz edge counting law.
 *
 * Uses strictly integer/rational cross-products (no libm, no FMA, no floating-point
 * transcendentals) to certify:
 *   1. Completed-square denominator identity on rational tuples.
 *   2. Exact 2x2 Pauli matrix projection identity B_s(0)^2 = 2 D B_s(0).
 *   3. Rational pi and sqrt(2) brackets (requiring enclosure of 333/106 < pi < 355/113):
 *        - ||R||_HS^2 = 1 / (3 * pi) < 1  (count = 1 at g = 1),
 *        - 8 * (1 - 1/sqrt(2)) / (15 * sqrt(pi)) > 1/12  (lambda_1 > 1/12 at g = 12),
 *        - ||QRQ||_HS^2 = 13/(75 * pi) - 1/24 < 2/144  (lambda_2 < 1/12, exact count = 2 at g = 12).
 *   4. Paired unsabotaged control and sabotaged mutant rejection (--selftest).
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int64_t num;
    int64_t den; /* strictly positive */
} rat_t;

static int64_t i64_gcd(int64_t a, int64_t b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b != 0) {
        int64_t r = a % b;
        a = b;
        b = r;
    }
    return a == 0 ? 1 : a;
}

static rat_t rat_norm(int64_t num, int64_t den) {
    rat_t r;
    int64_t g;
    if (den == 0) {
        fprintf(stderr, "division by zero in rat_norm\n");
        exit(2);
    }
    if (den < 0) {
        num = -num;
        den = -den;
    }
    g = i64_gcd(num, den);
    r.num = num / g;
    r.den = den / g;
    return r;
}

static rat_t rat_add(rat_t a, rat_t b) {
    return rat_norm(a.num * b.den + b.num * a.den, a.den * b.den);
}

static rat_t rat_sub(rat_t a, rat_t b) {
    return rat_norm(a.num * b.den - b.num * a.den, a.den * b.den);
}

static rat_t rat_mul(rat_t a, rat_t b) {
    return rat_norm(a.num * b.num, a.den * b.den);
}

static rat_t rat_div(rat_t a, rat_t b) {
    return rat_norm(a.num * b.den, a.den * b.num);
}

static int rat_eq(rat_t a, rat_t b) {
    return a.num * b.den == b.num * a.den;
}

static int rat_lt(rat_t a, rat_t b) {
    return a.num * b.den < b.num * a.den;
}

static int rat_gt(rat_t a, rat_t b) {
    return a.num * b.den > b.num * a.den;
}

/* Completed-square identity check:
 *   (t*ky - E)^2 - (kx^4 + ky^2 + D^2)
 *   == -(s2 * (ky + t*E/s2)^2 + kx^4 + D^2 - E^2/s2)
 * where s2 = 1 - t^2 (plus optional mutant sign flip on s2).
 */
static int verify_completed_square(rat_t t, rat_t D, rat_t E, rat_t kx, rat_t ky, int flip_s2_sign) {
    rat_t one = rat_norm(1, 1);
    rat_t t2 = rat_mul(t, t);
    rat_t s2 = flip_s2_sign ? rat_add(one, t2) : rat_sub(one, t2);
    rat_t kx2 = rat_mul(kx, kx);
    rat_t kx4 = rat_mul(kx2, kx2);
    rat_t ky2 = rat_mul(ky, ky);
    rat_t D2 = rat_mul(D, D);
    rat_t E2 = rat_mul(E, E);

    rat_t tky_E = rat_sub(rat_mul(t, ky), E);
    rat_t lhs = rat_sub(rat_mul(tky_E, tky_E), rat_add(kx4, rat_add(ky2, D2)));

    rat_t shift = rat_add(ky, rat_div(rat_mul(t, E), s2));
    rat_t shift2 = rat_mul(shift, shift);
    rat_t inner = rat_add(rat_mul(s2, shift2), rat_sub(rat_add(kx4, D2), rat_div(E2, s2)));
    rat_t rhs = rat_norm(-inner.num, inner.den);

    return rat_eq(lhs, rhs);
}

/* Verify B_s(0)^2 = 2 D B_s(0) in rational 2x2 real-split representation:
 * B_s(0) = [[D, i*D*t], [-i*D*t, D]] + [[s*D, 0], [0, -s*D]]
 *        = [[D*(1+s), i*D*t], [-i*D*t, D*(1-s)]].
 * Matrix entries (a, i*b; -i*b, d) satisfy M^2 = 2 D M iff:
 *   a^2 + b^2 = 2 D a,   d^2 + b^2 = 2 D d,   (a + d) b = 2 D b.
 * Using rational Pythagorean triples (t, s) with t^2 + s^2 = 1.
 */
static int verify_bs0_projection(rat_t t, rat_t s, rat_t D, int mutate_trace) {
    rat_t one = rat_norm(1, 1);
    rat_t two = rat_norm(2, 1);
    rat_t a = rat_mul(D, rat_add(one, s));
    rat_t d = rat_mul(D, rat_sub(one, s));
    rat_t b = rat_mul(D, t);
    rat_t twoD = rat_mul(two, D);

    if (mutate_trace) {
        d = rat_add(d, rat_norm(1, 10));
    }
    if (!rat_eq(rat_add(rat_mul(t, t), rat_mul(s, s)), one)) {
        return 0;
    }
    if (!rat_eq(rat_add(rat_mul(a, a), rat_mul(b, b)), rat_mul(twoD, a))) {
        return 0;
    }
    if (!rat_eq(rat_add(rat_mul(d, d), rat_mul(b, b)), rat_mul(twoD, d))) {
        return 0;
    }
    if (!rat_eq(rat_mul(rat_add(a, d), b), rat_mul(twoD, b))) {
        return 0;
    }
    return 1;
}

/* Certify Theorem 3 bounds via rational pi and sqrt(2) brackets:
 *   pi_lo = 223/71 < pi < 22/7 = pi_hi  (and tighter 333/106 < pi < 355/113)
 *   s2_lo = 7/5 < sqrt(2) < 17/12 = s2_hi  (and tighter 239/169 < sqrt(2) < 577/408)
 * Checks:
 *   1. 1 / (3 * pi_lo) < 1  (i.e. 1 < 3 * pi_lo)
 *   2. 8 * (1 - 1/s2_lo) / (15 * sqrt(pi_hi)) > 1/12
 *      <=> (96 * (1 - 1/s2_lo))^2 > 225 * pi_hi
 *   3. ||QRQ||_HS^2 = 13/(75 * pi) - 1/24 < 2/144
 *      <=> 13 / (75 * pi_lo) - 1/24 < 2/144  (valid when pi_lo > 78/25 = 3.12)
 */
static int verify_theorem3_bounds(rat_t pi_lo, rat_t pi_hi, rat_t s2_lo, rat_t s2_hi) {
    rat_t zero = rat_norm(0, 1);
    rat_t one = rat_norm(1, 1);
    rat_t two = rat_norm(2, 1);
    rat_t three = rat_norm(3, 1);
    rat_t pi_tight_lo = rat_norm(333, 106); /* Continued fraction lower bound 333/106 < pi */
    rat_t pi_tight_hi = rat_norm(355, 113); /* Zu Chongzhi upper bound pi < 355/113 */

    /* Validate outward brackets: s2_lo > 0, s2_hi > 0, s2_lo^2 < 2 < s2_hi^2,
     * and [pi_lo, pi_hi] encloses [333/106, 355/113] with pi_lo > 3 (sufficient to certify the bounds below). */
    if (!rat_gt(s2_lo, zero) || !rat_gt(s2_hi, zero)) {
        return 0;
    }
    if (rat_lt(pi_lo, three) || !rat_lt(pi_lo, pi_hi)) {
        return 0;
    }
    if (rat_gt(pi_lo, pi_tight_lo) || rat_lt(pi_hi, pi_tight_hi)) {
        return 0;
    }
    if (!rat_lt(rat_mul(s2_lo, s2_lo), two) || !rat_gt(rat_mul(s2_hi, s2_hi), two)) {
        return 0;
    }
    /* Bound 1: 1 / (3 * pi_lo) < 1 */
    rat_t hs2_upper = rat_div(one, rat_mul(three, pi_lo));
    if (!rat_lt(hs2_upper, one)) {
        return 0;
    }
    /* Bound 2: 96 * (1 - 1/s2_lo) > 0 and (96 * (1 - 1/s2_lo))^2 > 225 * pi_hi */
    rat_t inv_s2_upper = rat_div(one, s2_lo);
    rat_t coeff = rat_mul(rat_norm(96, 1), rat_sub(one, inv_s2_upper));
    if (!rat_gt(coeff, rat_norm(0, 1))) {
        return 0;
    }
    rat_t lhs = rat_mul(coeff, coeff);
    rat_t rhs = rat_mul(rat_norm(225, 1), pi_hi);
    if (!rat_gt(lhs, rhs)) {
        return 0;
    }
    /* Bound 3: 13/(75 * pi_lo) - 1/24 < 2/144 (excludes second eigenvalue >= 1/12) */
    rat_t qrq_hs2_upper = rat_sub(rat_div(rat_norm(13, 1), rat_mul(rat_norm(75, 1), pi_lo)), rat_norm(1, 24));
    if (!rat_lt(qrq_hs2_upper, rat_norm(2, 144))) {
        return 0;
    }
    return 1;
}

static int run_control_suite(void) {
    /* 1. Completed square on 6 rational tuples */
    const rat_t ts[3] = {{3, 5}, {5, 13}, {8, 17}};
    const rat_t Ds[2] = {{1, 1}, {3, 2}};
    int i, j;
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 2; j++) {
            rat_t E = rat_norm(1, 5 + i + j);
            rat_t kx = rat_norm(2 + i, 3);
            rat_t ky = rat_norm(-(1 + j), 4);
            if (!verify_completed_square(ts[i], Ds[j], E, kx, ky, 0)) {
                return 0;
            }
        }
    }

    /* 2. B_s(0) projection on rational Pythagorean triples */
    if (!verify_bs0_projection(rat_norm(3, 5), rat_norm(4, 5), rat_norm(1, 1), 0)) return 0;
    if (!verify_bs0_projection(rat_norm(5, 13), rat_norm(12, 13), rat_norm(3, 2), 0)) return 0;
    if (!verify_bs0_projection(rat_norm(8, 17), rat_norm(15, 17), rat_norm(2, 3), 0)) return 0;

    /* 3. Theorem 3 bounds with coarse (223/71, 22/7, 7/5, 17/12) and tight (333/106, 355/113, 239/169, 577/408) brackets */
    if (!verify_theorem3_bounds(rat_norm(223, 71), rat_norm(22, 7), rat_norm(7, 5), rat_norm(17, 12))) return 0;
    if (!verify_theorem3_bounds(rat_norm(333, 106), rat_norm(355, 113), rat_norm(239, 169), rat_norm(577, 408))) return 0;

    return 1;
}

static int run_selftest_sabotage(void) {
    int control_ok = run_control_suite();
    int mutant1_ok, mutant2_ok, mutant3_ok, mutant4_ok, mutant5_ok;

    if (!control_ok) abort();
    /* Mutant 1: wrong sign s^2 = 1 + t^2 in completed square */
    mutant1_ok = verify_completed_square(rat_norm(3, 5), rat_norm(1, 1), rat_norm(1, 5), rat_norm(2, 3), rat_norm(-1, 4), 1);
    /* Mutant 2: trace perturbation in B_s(0) */
    mutant2_ok = verify_bs0_projection(rat_norm(3, 5), rat_norm(4, 5), rat_norm(1, 1), 1);
    /* Mutant 3: invalid sqrt(2) lower bound (3/2 > sqrt(2), fails s2_lo^2 < 2) */
    mutant3_ok = verify_theorem3_bounds(rat_norm(223, 71), rat_norm(22, 7), rat_norm(3, 2), rat_norm(17, 12));
    /* Mutant 4: false narrow interval [3141/1000, 31415/10000] both below pi */
    mutant4_ok = verify_theorem3_bounds(rat_norm(3141, 1000), rat_norm(31415, 10000), rat_norm(7, 5), rat_norm(17, 12));
    /* Mutant 5: coarse pi_lo = 31/10 = 3.1 reaches Bound 3 and fails ||QRQ||_HS^2 < 2/144 */
    mutant5_ok = verify_theorem3_bounds(rat_norm(31, 10), rat_norm(22, 7), rat_norm(7, 5), rat_norm(17, 12));

    if (mutant1_ok || mutant2_ok || mutant3_ok || mutant4_ok || mutant5_ok) {
        fprintf(stderr, "FAIL: sabotaged mutant unexpectedly passed (%d,%d,%d,%d,%d)\n",
                mutant1_ok, mutant2_ok, mutant3_ok, mutant4_ok, mutant5_ok);
        return 0;
    }
    return 1;
}

int main(int argc, char **argv) {
    int selftest = (argc > 1 && strcmp(argv[1], "--selftest") == 0);
    if (!run_control_suite()) {
        fprintf(stderr, "FAIL: C99 control suite failed\n");
        return 1;
    }
    printf("C99 control_suite: PASS (completed_square=6, bs0_proj=3, thm3_brackets=2)\n");
    printf("  Bound 1 (g=1): 1/(3*(223/71)) = 71/669 < 1\n");
    printf("  Bound 2 (g=12): (96*(1 - 5/7))^2 = 36864/49 > 34650/49 = 225*(22/7)\n");
    printf("  Bound 3 (g=12 nonresonance): 13/(75*(223/71)) - 1/24 < 2/144\n");
    if (selftest) {
        if (!run_selftest_sabotage()) {
            return 1;
        }
        printf("C99 sabotage_selftest: PASS (1 control passed, 5 mutants rejected)\n");
    }
    printf("ALL PASS\n");
    return 0;
}
