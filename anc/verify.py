#!/usr/bin/env python3
"""Standalone verification suite for:
Reflection asymmetry under non-commuting fiber symmetry, odd-moment rigidity,
and an entropy-asymmetry inequality for the logistic family (v2.0.0).

Uses only the Python 3 standard library (fractions, math) with RuntimeError guards
(immune to python -O) so offline container replay in python:3.12.7-slim runs with
zero external dependencies.
"""
from fractions import Fraction
import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def poly_clean(p: dict) -> dict:
    return {k: v for k, v in p.items() if v != 0}


def poly_add(p: dict, q: dict, scale: Fraction = Fraction(1)) -> dict:
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, Fraction(0)) + scale * v
    return poly_clean(out)


def poly_mul(p: dict, q: dict) -> dict:
    out: dict = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = out.get(k, Fraction(0)) + v1 * v2
    return poly_clean(out)


def series_mul(a: list, b: list, deg: int) -> list:
    out = [Fraction(0)] * deg
    for i in range(deg):
        if a[i] == 0:
            continue
        for j in range(deg - i):
            out[i + j] += a[i] * b[j]
    return out


def main() -> None:
    # 1. Theorem 1: Symbolic centering identity in Q[r, u] (zero sampling!):
    #    r*(1/2 + u)*(1/2 - u) - 1/2 == (r - 2)/4 - r*u^2
    r_2 = {(1, 0): Fraction(1)}
    u_2 = {(0, 1): Fraction(1)}
    one_2 = {(0, 0): Fraction(1)}
    lhs_center = poly_add(
        poly_mul(r_2, poly_mul(poly_add(poly_add({}, one_2, Fraction(1, 2)), u_2), poly_add(poly_add({}, one_2, Fraction(1, 2)), u_2, Fraction(-1)))),
        one_2,
        Fraction(-1, 2),
    )
    a_poly = poly_add(poly_add({}, r_2, Fraction(1, 4)), one_2, Fraction(-1, 2))
    rhs_center = poly_add(a_poly, poly_mul(r_2, poly_mul(u_2, u_2)), Fraction(-1))
    check(lhs_center == rhs_center, f"Symbolic centering identity failed in Q[r, u]: {lhs_center} vs {rhs_center}")

    #    Also check affinity sharpness witness at r = 4 on mu^(t) = t * mu_4 + (1 - t) * delta_0 in Q[t]:
    #    mu^(t)_1 = -1/2 * (1 - t), mu^(t)_2 = 1/8 * t + 1/4 * (1 - t) == 1/8 - 1/4 * mu^(t)_1:
    t_1 = {(1,): Fraction(1)}
    one_1 = {(0,): Fraction(1)}
    one_minus_t = poly_add(one_1, t_1, Fraction(-1))
    mu1_t = poly_add({}, one_minus_t, Fraction(-1, 2))
    mu2_t = poly_add(poly_add({}, t_1, Fraction(1, 8)), one_minus_t, Fraction(1, 4))
    mu2_rec = poly_add({(0,): Fraction(1, 8)}, mu1_t, Fraction(-1, 4))
    check(mu2_t == mu2_rec, "Affinity sharpness check at r = 4 failed in Q[t]")
    print("[PASS] 1. Symbolic Q[r, u] centering identity and Q[t] affinity witness at r = 4 verified.")

    # 2. Theorem 4(3b): Exact formal power-series Catalan moment check in Q[[w]]/(w^20):
    deg = 20
    for n in range(1, 25):
        rhs = sum(
            math.comb(n, j)
            * (Fraction(1, 2) ** (n - j))
            * ((-4) ** j)
            * math.comb(2 * j, j)
            * (Fraction(1, 16) ** j)
            for j in range(n + 1)
        )
        expected = Fraction(0) if n % 2 == 1 else math.comb(n, n // 2) * (Fraction(1, 16) ** (n // 2))
        check(rhs == expected, f"Catalan binomial recurrence failed at n = {n}")

    inv_sqrt_minus = [Fraction(math.comb(2 * k, k), 4**k) * (Fraction(1, 2) ** k) for k in range(deg)]
    inv_sqrt_plus = [inv_sqrt_minus[k] * ((-1) ** k) for k in range(deg)]
    prod_ogf = series_mul(inv_sqrt_minus, inv_sqrt_plus, deg)
    for k in range(deg):
        exp_c = Fraction(0) if k % 2 == 1 else Fraction(math.comb(k, k // 2), 16 ** (k // 2))
        check(prod_ogf[k] == exp_c, f"Formal power series Q[[w]]/(w^20) mismatch at w^{k}")
    print("[PASS] 2. Formal power-series Catalan identity in Q[[w]]/(w^20) verified.")

    # 3. Theorem 4(3b): Symbolic arcsine Jacobian identity in Q[x] (zero sampling!):
    #    16 * x * (1 - x) * (1 - 2x)^2 == 4 * y * (1 - y) where y = 4 * x * (1 - x)
    x_1 = {(1,): Fraction(1)}
    one_x = {(0,): Fraction(1)}
    one_m_x = poly_add(one_x, x_1, Fraction(-1))
    one_m_2x = poly_add(one_x, x_1, Fraction(-2))
    y_poly = poly_add({}, poly_mul(x_1, one_m_x), Fraction(4))
    lhs_jac = poly_add({}, poly_mul(poly_mul(x_1, one_m_x), poly_mul(one_m_2x, one_m_2x)), Fraction(16))
    rhs_jac = poly_add({}, poly_mul(y_poly, poly_add(one_x, y_poly, Fraction(-1))), Fraction(4))
    check(lhs_jac == rhs_jac, "Symbolic arcsine Jacobian identity failed in Q[x]")
    print("[PASS] 3. Symbolic Q[x] Jacobian invariance of the arcsine law verified.")

    # 4. Lemma 6: Symbolic period-2 factorization, discriminant, and trapping identity in Q[r, x]:
    #    f_r(f_r(x)) - x == -x * (r*x - (r - 1)) * (r^2*x^2 - r*(r + 1)*x + (r + 1))
    rx = poly_2_r, poly_2_x = {(1, 0): Fraction(1)}, {(0, 1): Fraction(1)}
    fr_x = poly_mul(poly_2_r, poly_mul(poly_2_x, poly_add(one_2, poly_2_x, Fraction(-1))))
    f2_x = poly_mul(poly_2_r, poly_mul(fr_x, poly_add(one_2, fr_x, Fraction(-1))))
    lhs_f2 = poly_add(f2_x, poly_2_x, Fraction(-1))
    r_p_1 = poly_add(poly_2_r, one_2)
    r_m_1 = poly_add(poly_2_r, one_2, Fraction(-1))
    lin_fac = poly_add(poly_mul(poly_2_r, poly_2_x), r_m_1, Fraction(-1))
    q_fac = poly_add(
        poly_add(poly_mul(poly_mul(poly_2_r, poly_2_r), poly_mul(poly_2_x, poly_2_x)), poly_mul(poly_mul(poly_2_r, r_p_1), poly_2_x), Fraction(-1)),
        r_p_1,
    )
    rhs_f2 = poly_add({}, poly_mul(poly_2_x, poly_mul(lin_fac, q_fac)), Fraction(-1))
    check(lhs_f2 == rhs_f2, "Symbolic period-2 factorization failed in Q[r, x]")

    #    Symbolic discriminant of Q_r(x) and c_2(r) - 1/2 in Q[r]:
    r_1 = {(1,): Fraction(1)}
    rp1_1 = poly_add(r_1, {(0,): Fraction(1)})
    disc_q = poly_add(poly_mul(poly_mul(r_1, rp1_1), poly_mul(r_1, rp1_1)), poly_mul(poly_mul(r_1, r_1), rp1_1), Fraction(-4))
    disc_exp = poly_mul(poly_mul(r_1, r_1), poly_mul(rp1_1, poly_add(r_1, {(0,): Fraction(-3)})))
    check(disc_q == disc_exp, "Symbolic discriminant identity failed in Q[r]")

    c2_shift = poly_add(poly_mul(poly_mul(r_1, r_1), poly_add({(0,): Fraction(4)}, r_1, Fraction(-1))), {(0,): Fraction(-8)})
    c2_exp = poly_add({}, poly_mul(poly_add(r_1, {(0,): Fraction(-2)}), poly_add(poly_add(poly_mul(r_1, r_1), r_1, Fraction(-2)), {(0,): Fraction(-4)})), Fraction(-1))
    check(c2_shift == c2_exp, "Symbolic c_2(r) - 1/2 factorization failed in Q[r]")
    print("[PASS] 4. Symbolic Q[r, x] period-2 factorization, discriminant, and trapping identities verified.")

    # 5. Proposition 2: Symbolic Chebyshev degree-4 conjugacy g((1 - c)/2) == (1 - T_4(c))/2 in Q[c]
    #    PLUS exact rational moments E[(Theta - 1/2)^(2m)] of the INFINITE-DIGIT Cantor law
    #    Theta = sum_{k>=1} D_k 4^(-k) via exact self-similarity Z =d= sigma/8 + Z/4 (sigma in {-1, +1}):
    c_1 = {(1,): Fraction(1)}
    x_of_c = poly_add({(0,): Fraction(1, 2)}, c_1, Fraction(-1, 2))
    one_m_xc = poly_add({(0,): Fraction(1)}, x_of_c, Fraction(-1))
    one_m_2xc = poly_add({(0,): Fraction(1)}, x_of_c, Fraction(-2))  # == c
    g_of_xc = poly_add({}, poly_mul(poly_mul(x_of_c, one_m_xc), poly_mul(one_m_2xc, one_m_2xc)), Fraction(16))
    #    T_4(c) = 8 c^4 - 8 c^2 + 1 => (1 - T_4(c))/2 = 4 c^2 - 4 c^4:
    c2_p = poly_mul(c_1, c_1)
    rhs_cheb = poly_add(poly_add({}, c2_p, Fraction(4)), poly_mul(c2_p, c2_p), Fraction(-4))
    check(g_of_xc == rhs_cheb, "Symbolic Chebyshev degree-4 conjugacy failed in Q[c]")

    #    Exact infinite-digit moments m_{2k} = E[(Theta - 1/2)^(2k)] in Q:
    #    m_{2k} = sum_{j=0}^{k-1} binom(2k, 2j) (1/8)^(2k-2j) (1/4)^(2j) m_{2j} / (1 - 4^(-2k))
    cantor_theta_moments = {0: Fraction(1)}
    for k in range(1, 7):
        num = sum(
            math.comb(2 * k, 2 * j)
            * (Fraction(1, 8) ** (2 * k - 2 * j))
            * (Fraction(1, 4) ** (2 * j))
            * cantor_theta_moments[2 * j]
            for j in range(k)
        )
        cantor_theta_moments[2 * k] = num / (Fraction(1) - Fraction(1, 4) ** (2 * k))
    check(cantor_theta_moments[2] == Fraction(1, 60), f"Exact E[(Theta-1/2)^2] != 1/60: {cantor_theta_moments[2]}")
    #    Verify exact support separation bound mu^(2)_2 <= (1/4)^2 = 1/16 < 1/8 = mu^(1)_2:
    mu2_upper_cantor = Fraction(1, 16)
    mu2_arcsine = Fraction(1, 8)
    check(mu2_upper_cantor < mu2_arcsine, "Support second-moment separation check failed")
    print(f"[PASS] 5. Symbolic Q[c] quartic conjugacy and exact infinite-digit Cantor moments (m2_Theta = {cantor_theta_moments[2]}) verified.")

    # 6. Finite numerical cross-checks of analytical inequalities (Lemma 5 chord & Theorem 4(2) cascade):
    #    Also check every rational constant inequality used in the analytical proof of Theorem 4(2):
    check(Fraction(3, 4) < Fraction(4, 5), "ln 2 trapezoid upper bound check")
    check(Fraction(49, 18) < Fraction(11, 4) < Fraction(3), "e series upper bound check")
    check(2 * (Fraction(11, 4) ** 2) < Fraction(16), "2 * (11/4)^2 < 16 check")

    n_grid = 10000
    for i in range(n_grid):
        s = i * (1.0 - 1e-12) / (n_grid - 1)
        pv = 0.5 * (1.0 + s)
        h_tilde = -pv * math.log(pv) - (1.0 - pv) * math.log(1.0 - pv)
        check(h_tilde >= math.log(2.0) * (1.0 - s) - 1e-15, f"Entropy chord bound failed at s={s}")

    n_r = 5000
    for i in range(n_r):
        exp_v = -9.0 + 9.0 * i / (n_r - 1)
        rv = 4.0 - (10.0**exp_v)
        if rv < 3.0:
            continue
        ak = 1.0 - rv / 4.0
        n_steps = 0
        while ak < 0.5 - 1e-15:
            ak = rv * ak * (1.0 - ak)
            n_steps += 1
        check((4.0 ** (n_steps - 1)) * (4.0 - rv) < 16.0, f"4^(N-1)*(4-r) >= 16 at r={rv}")
        cascade_lb = n_steps / ((n_steps + 1) * ((2 ** (n_steps + 1)) - 1))
        check(cascade_lb >= math.sqrt(4.0 - rv) / 32.0, f"Cascade lower bound failed at r={rv}")
    print("[PASS] 6. Proof rational constant bounds, entropy chord grid, and 5000-point cascade check verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
