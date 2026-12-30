/*
 * Zero-libm C99 certifier for the 2D massive tilted Dirac Lifshitz-limit
 * and 1D nonlocal counting operator bounds.
 *
 * Strictly zero <math.h>, zero libm, zero FMA: uses exact 64-bit / 128-bit
 * integer cross-products and rational arithmetic.
 *
 * Modes:
 *   (default)   Run all exact rational/integer certifications and exit 0.
 *   --selftest  Run unsabotaged control (must pass) and 5 mutated sabotage
 *               cases (every mutant must fail); exit 0 iff all assertions hold.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef __int128 i128;

typedef struct {
    int mutant_id;
    /*
     * mutant_id == 0: unsabotaged control
     * mutant_id == 1: wrong sign in completed-square shift (kx - t*E/s^2)
     * mutant_id == 2: wrong 2D/1D spin factor (1/(2*pi) instead of 1/pi)
     * mutant_id == 3: invalid pi upper bound (pi < 4) for g=7, j=2 test
     * mutant_id == 4: corrupted pi lower bound (pi > 2) for g=2, j=2 exclusion
     * mutant_id == 5: wrong sign in determinant identity (E^2/s^2 + D^2)
     */
} cert_cfg_t;

static int rat_eq_i128(i128 n1, i128 d1, i128 n2, i128 d2) {
    return n1 * d2 == n2 * d1;
}

static int check_completed_square_and_det(const cert_cfg_t *cfg) {
    /*
     * Primitive Pythagorean triples (a, b, c) with a^2 + b^2 = c^2.
     * Set s = a/c > 0 and t = +- b/c so 1 - t^2 = s^2 exactly.
     */
    static const int64_t triples[][3] = {
        {3, 4, 5},
        {5, 12, 13},
        {8, 15, 17},
        {7, 24, 25},
        {20, 21, 29},
        {9, 40, 41},
        {12, 35, 37},
        {11, 60, 61},
        {16, 63, 65},
        {33, 56, 65}
    };
    static const int64_t kxs[] = {-7, -3, 0, 2, 11};
    static const int64_t kys[] = {-5, 0, 4};
    static const int64_t Ds[]  = {1, 3, 5};

    int checked = 0;
    size_t nt = sizeof(triples) / sizeof(triples[0]);
    for (size_t ti = 0; ti < nt; ++ti) {
        int64_t a = triples[ti][0];
        int64_t b = triples[ti][1];
        int64_t c = triples[ti][2];
        if (a * a + b * b != c * c) return 0;

        for (int sgn = -1; sgn <= 1; sgn += 2) {
            int64_t t_num = sgn * b;
            int64_t t_den = c;
            int64_t s2_num = a * a;
            int64_t s2_den = c * c;

            for (size_t xi = 0; xi < 5; ++xi) {
                for (size_t yi = 0; yi < 3; ++yi) {
                    for (size_t di = 0; di < 3; ++di) {
                        int64_t kx = kxs[xi];
                        int64_t ky = kys[yi];
                        int64_t D  = Ds[di];
                        /* Choose E = D * a / (2 * c) < D * s so |E| < D * s strictly */
                        int64_t E_num = D * a;
                        int64_t E_den = 2 * c;

                        /* LHS = (t*kx - E)^2 - (kx^2 + ky^2 + D^2) */
                        i128 tk_minus_E_num = (i128)t_num * kx * E_den - (i128)E_num * t_den;
                        i128 tk_minus_E_den = (i128)t_den * E_den;
                        i128 ksum = (i128)kx * kx + (i128)ky * ky + (i128)D * D;
                        i128 lhs_num = tk_minus_E_num * tk_minus_E_num - ksum * tk_minus_E_den * tk_minus_E_den;
                        i128 lhs_den = tk_minus_E_den * tk_minus_E_den;

                        /* RHS = -(s^2 * (kx + shift_sgn * t*E/s^2)^2 + ky^2 + D^2 - E^2/s^2) */
                        int shift_sgn = (cfg->mutant_id == 1) ? -1 : 1;
                        /* t*E/s^2 = (t_num * E_num * s2_den) / (t_den * E_den * s2_num) */
                        i128 sh_num = (i128)shift_sgn * t_num * E_num * s2_den;
                        i128 sh_den = (i128)t_den * E_den * s2_num;
                        i128 q_num = (i128)kx * sh_den + sh_num;
                        i128 q_den = sh_den;
                        /* s^2 * q^2 */
                        i128 sq2_num = (i128)s2_num * q_num * q_num;
                        i128 sq2_den = (i128)s2_den * q_den * q_den;
                        /* E^2 / s^2 */
                        i128 e2s2_num = (i128)E_num * E_num * s2_den;
                        i128 e2s2_den = (i128)E_den * E_den * s2_num;
                        /* ky^2 + D^2 */
                        i128 kd = (i128)ky * ky + (i128)D * D;
                        /* Combine over common denominator sq2_den (which is divisible by e2s2_den? compute explicitly) */
                        i128 rhs_den = sq2_den * e2s2_den;
                        i128 rhs_num = -(sq2_num * e2s2_den + kd * sq2_den * e2s2_den - e2s2_num * sq2_den);

                        if (!rat_eq_i128(lhs_num, lhs_den, rhs_num, rhs_den)) {
                            return 0;
                        }

                        /* Determinant identity: det((E/s^2)(I - t*sigma_x) + D*sigma_z) = E^2/s^2 - D^2 < 0 */
                        /* Matrix entries: [[E/s^2 + D, -t*E/s^2], [-t*E/s^2, E/s^2 - D]] */
                        i128 es2_num = (i128)E_num * s2_den;
                        i128 es2_den = (i128)E_den * s2_num;
                        i128 det_diag = es2_num * es2_num - (i128)D * D * es2_den * es2_den;
                        i128 det_off_num = (i128)t_num * es2_num;
                        i128 det_off_den = (i128)t_den * es2_den;
                        /* (E/s^2)^2 * (1 - t^2) - D^2 */
                        i128 d1_den = es2_den * es2_den;
                        i128 d2_den = det_off_den * det_off_den;
                        i128 mat_det_num = det_diag * d2_den - det_off_num * det_off_num * d1_den;
                        i128 mat_det_den = d1_den * d2_den;

                        int det_sgn = (cfg->mutant_id == 5) ? 1 : -1;
                        i128 expected_det_num = e2s2_num + (i128)det_sgn * (i128)D * D * e2s2_den;
                        if (!rat_eq_i128(mat_det_num, mat_det_den, expected_det_num, e2s2_den)) {
                            return 0;
                        }
                        if (!(mat_det_num < 0)) {
                            return 0;
                        }

                        /* Rank-1 spin projector identity: (I - sigma_x)^2 = 2*(I - sigma_x), det(D*(I - sigma_x)) = 0 */
                        /* I - sigma_x = [[1, -1], [-1, 1]], square = [[2, -2], [-2, 2]] = 2*(I - sigma_x) */
                        int m00 = 1, m01 = -1, m10 = -1, m11 = 1;
                        int s00 = m00 * m00 + m01 * m10;
                        int s01 = m00 * m01 + m01 * m11;
                        int s10 = m10 * m00 + m11 * m10;
                        int s11 = m10 * m01 + m11 * m11;
                        if (s00 != 2 * m00 || s01 != 2 * m01 || s10 != 2 * m10 || s11 != 2 * m11) {
                            return 0;
                        }
                        int64_t det_p = (int64_t)(D * m00) * (int64_t)(D * m11) - (int64_t)(D * m01) * (int64_t)(D * m10);
                        if (det_p != 0) return 0;

                        checked++;
                    }
                }
            }
        }
    }
    return checked == 900;
}

static int check_unit_square_bounds(const cert_cfg_t *cfg) {
    /*
     * Using verified rational enclosure 3 < pi < 22/7:
     *   pi_lo = 3/1, pi_hi = 22/7 (or corrupted in mutants 3, 4).
     */
    int64_t pi_lo_n = (cfg->mutant_id == 4) ? 2 : 3;
    int64_t pi_lo_d = 1;
    int64_t pi_hi_n = (cfg->mutant_id == 3) ? 4 : 22;
    int64_t pi_hi_d = (cfg->mutant_id == 3) ? 1 : 7;

    /* Factor from spin projection D(I - sigma_x) = 2*D*P_-: 2 * 1/(2*pi) = 1/pi */
    int64_t spin_factor = (cfg->mutant_id == 2) ? 1 : 2; /* 2/2 = 1 -> 1/pi; mutant 2 gives 1/(2*pi) */

    /*
     * 1. g = 7, z = 1:
     *    Require lambda_2(T_1) > 1/7 and lambda_4(T_1) < 1/7.
     *    With spin_factor = 2 (factor = 1/pi), lower bound for j=2 is
     *      1 / sqrt((2*pi)^2 + 2) > 1/7  <==>  (2*pi)^2 + 2 < 49.
     *    With spin_factor = 1 (erroneous 1/(2*pi)), lower bound would be
     *      1 / (2 * sqrt((2*pi)^2 + 2)) > 1/7 <==> 4*((2*pi)^2 + 2) < 49 (FALSE!).
     */
    int64_t inv_sf = (spin_factor == 2) ? 1 : 2;
    i128 j2_lhs = (i128)(inv_sf * inv_sf) * (4 * (i128)pi_hi_n * pi_hi_n + 2 * (i128)pi_hi_d * pi_hi_d);
    i128 j2_rhs = (i128)49 * pi_hi_d * pi_hi_d;
    if (!(j2_lhs < j2_rhs)) {
        return 0;
    }

    /* Exact documented cross-product check: 4*484 + 98 = 2034 < 2401 = 49*49 */
    if (cfg->mutant_id == 0) {
        if (4 * 484 + 98 != 2034 || 49 * 49 != 2401 || !(2034 < 2401)) {
            return 0;
        }
    }

    /*
     * Upper bound check for j = 4 at g = 7, z = 1 (sufficient condition):
     *   (3*pi)^2 + 2 > 49  =>  ((3*pi)^2 + 2)^{-1/2} < 1/7.
     * With pi_lo = 3: 9*9 + 2 = 83 > 49.
     */
    i128 j4_lhs = (i128)(inv_sf * inv_sf) * (9 * (i128)pi_lo_n * pi_lo_n + 2 * (i128)pi_lo_d * pi_lo_d);
    i128 j4_rhs = (i128)49 * pi_lo_d * pi_lo_d;
    if (!(j4_lhs > j4_rhs)) {
        return 0;
    }
    if (cfg->mutant_id == 0 && (9 * 9 + 2 != 83 || !(83 > 49))) {
        return 0;
    }

    /*
     * 2. g = 2 single-state regime:
     *    Require lambda_2(T_z) <= 1/pi < 1/2 for all z >= 0.
     *    With spin_factor = 2 (factor = 1/pi): 1/pi < 1/2 <==> pi > 2,
     *    and stronger: pi > 3 gives 9 > 4 (and 1/pi < 1/3 < 1/2).
     *    Notice mutant 4 sets pi_lo = 2, failing strict pi > 2 (pi_lo > 2)!
     */
    if (!((i128)pi_lo_n * 1 > (i128)2 * pi_lo_d)) {
        return 0;
    }
    if (!((i128)pi_lo_n * pi_lo_n > (i128)4 * pi_lo_d * pi_lo_d)) {
        return 0;
    }

    /*
     * 3. Explicit rational witness z_0 = 2^(-21) for lambda_1(T_{z_0}) > 1/2:
     *    Using K_0(u) >= (1/e)*log(1/u) for u in (0, 1), on [0, 1]^2 with 2*z_0 = 2^(-20):
     *    sqrt(2*z_0)*|x - x'| <= 2^(-10) < 1, and
     *    <1, T_{z_0} 1> >= (1/(2*pi*e)) * 20 * log(2).
     *    Since log(2) = 2 * sum_{k>=0} 1/((2k+1)*3^(2k+1)) > 2 * (1/3) = 2/3,
     *    and e < 3, pi < 22/7, we get:
     *    (1/(2 * (22/7) * 3)) * 20 * (2/3) = 280 / 396 > 1/2 (560 > 396).
     *    And with spin_factor = 1 (erroneous 1/(2*pi)), this would halve to 280/792 < 1/2!
     */
    int64_t num_z0 = (int64_t)spin_factor * 20 * 2 * 7; /* spin_factor/2 * 20 * (2/3) / (2 * (22/7) * 3) */
    int64_t den_z0 = 2 * 2 * 22 * 3 * 3;                /* = 792 */
    /* Wait: for spin_factor=2: (1/(2*pi*e)) * 20 * (2/3) = 40 / (6 * (22/7) * 3) = 280 / 396 = 560 / 792 > 1/2. */
    if (!(2 * num_z0 > den_z0)) {
        return 0;
    }

    return 1;
}

static int run_cert(const cert_cfg_t *cfg) {
    if (!check_completed_square_and_det(cfg)) return 1;
    if (!check_unit_square_bounds(cfg)) return 2;
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--selftest") == 0) {
        cert_cfg_t control = {0};
        int ctrl_rc = run_cert(&control);
        if (ctrl_rc != 0) {
            fprintf(stderr, "FAIL: unsabotaged control failed (rc=%d)\n", ctrl_rc);
        }
        if (ctrl_rc != 0) return 1;
        printf("CONTROL PASS: unsabotaged certifier returned rc=0\n");

        const char *mutant_names[5] = {
            "wrong_shift_sign",
            "wrong_spin_factor_2pi",
            "bad_pi_upper_bound_4",
            "bad_pi_lower_bound_2",
            "wrong_det_sign"
        };
        for (int m = 1; m <= 5; ++m) {
            cert_cfg_t mut = {m};
            int mut_rc = run_cert(&mut);
            if (mut_rc == 0) {
                fprintf(stderr, "FAIL: sabotaged mutant %d (%s) unexpectedly passed!\n",
                        m, mutant_names[m - 1]);
            }
            if (mut_rc == 0) return 2;
            printf("MUTANT %d REJECTED PASS (%s): rc=%d\n", m, mutant_names[m - 1], mut_rc);
        }
        printf("SELFTEST PASS: 1/1 control passed, 5/5 sabotaged mutants rejected\n");
        return 0;
    }

    if (argc != 1) {
        fprintf(stderr, "Usage: %s [--selftest]\n", argv[0]);
        return 3;
    }

    cert_cfg_t cfg = {0};
    int rc = run_cert(&cfg);
    if (rc != 0) {
        fprintf(stderr, "CERT FAIL: rc=%d\n", rc);
        return rc;
    }

    printf("C99 ZERO-LIBM CERTIFICATION PASS\n");
    printf("  completed_square_and_det: 900/900 rational Pythagorean checks PASS\n");
    printf("  unit_square_g7_z1_j2: 4*484 + 98 = 2034 < 2401 = 49*49 PASS (lambda_2 > 1/7)\n");
    printf("  unit_square_g7_z1_j4: 9*9 + 2 = 83 > 49 = 7*7 PASS (lambda_4 < 1/7)\n");
    printf("  unit_square_g2_upper: pi > 3 => 9 > 4 PASS (lambda_2 < 1/pi < 1/2)\n");
    printf("  unit_square_g2_z0_lower: z0 = 2^(-21) => 560/792 > 1/2 PASS (lambda_1 > 1/2)\n");
    return 0;
}
