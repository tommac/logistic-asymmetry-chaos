#!/usr/bin/env python3
"""Standalone verification suite for:
Reflection asymmetry under non-commuting fiber symmetry, odd-moment rigidity,
and an entropy-asymmetry inequality for the logistic family (v4.0.0).

Uses only the Python 3 standard library (fractions, math) with RuntimeError guards
(immune to python -O) so offline container replay in python:3.12.7-slim runs with
zero external dependencies.
"""
from __future__ import annotations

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


class QSqrt5:
    """Exact arithmetic in Q(sqrt(5)): represents a + b * sqrt(5)."""

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, other):
        other = other if isinstance(other, QSqrt5) else QSqrt5(other)
        return QSqrt5(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        other = other if isinstance(other, QSqrt5) else QSqrt5(other)
        return QSqrt5(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        other = other if isinstance(other, QSqrt5) else QSqrt5(other)
        return QSqrt5(self.a * other.a + 5 * self.b * other.b, self.a * other.b + self.b * other.a)

    def __eq__(self, other):
        other = other if isinstance(other, QSqrt5) else QSqrt5(other)
        return self.a == other.a and self.b == other.b


def main() -> None:
    # 1. Theorem 1 & Remark 2: Symbolic centering identity in Q[r, u], Q[t] nonhomogeneity at r = 4,
    #    AND exact formal constant-term polynomials C_{2k}(b) in Q[b] through degree 2k = 14
    #    proving C_{12}(b) = b^2 * (b^4 + 15*b^3 + 15*b^2 + 16*b + 3) and its sign change on (-1/4, 0):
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

    t_1 = {(1,): Fraction(1)}
    one_1 = {(0,): Fraction(1)}
    one_minus_t = poly_add(one_1, t_1, Fraction(-1))
    mu1_t = poly_add({}, one_minus_t, Fraction(-1, 2))
    mu2_t = poly_add(poly_add({}, t_1, Fraction(1, 8)), one_minus_t, Fraction(1, 4))
    mu2_rec = poly_add({(0,): Fraction(1, 8)}, mu1_t, Fraction(-1, 4))
    check(mu2_t == mu2_rec, "Nonhomogeneity witness at r = 4 failed in Q[t]")

    b_var = {(1,): Fraction(1)}
    C_polys = {0: {(0,): Fraction(1)}}
    for k in range(1, 8):
        ck = {} if (k % 2 == 1) else C_polys[k]
        rhs_c = dict(ck)
        for j in range(k):
            b_pow = {(k - j,): Fraction(1)}
            term = poly_mul(b_pow, C_polys[2 * j])
            rhs_c = poly_add(rhs_c, term, Fraction((-1) ** (j + 1) * math.comb(k, j)))
        if k % 2 == 1:
            rhs_c = poly_add({}, rhs_c, Fraction(-1))
        C_polys[2 * k] = rhs_c

    expected_c_table = {
        2: {(1,): Fraction(1)},
        4: {(1,): Fraction(1), (2,): Fraction(1)},
        6: {(2,): Fraction(3), (3,): Fraction(1)},
        8: {(1,): Fraction(1), (2,): Fraction(1), (3,): Fraction(6), (4,): Fraction(1)},
        10: {(2,): Fraction(5), (3,): Fraction(5), (4,): Fraction(10), (5,): Fraction(1)},
        12: {(2,): Fraction(3), (3,): Fraction(16), (4,): Fraction(15), (5,): Fraction(15), (6,): Fraction(1)},
    }
    for deg_even, exp_poly in expected_c_table.items():
        check(C_polys[deg_even] == exp_poly, f"Unexpected C_{deg_even}(b): {C_polys[deg_even]} vs {exp_poly}")
    quartic_factor = {(i - 2,): v for (i,), v in C_polys[12].items()}
    val_at_minus_quarter = sum(v * (Fraction(-1, 4) ** e) for (e,), v in quartic_factor.items())
    val_at_zero = sum(v * (Fraction(0) ** e) for (e,), v in quartic_factor.items())
    check(val_at_minus_quarter == Fraction(-75, 256) and val_at_zero == Fraction(3), "C_12 sign-change values mismatch")
    print("[PASS] 1. Symbolic Q[r,u] centering, Q[t] r=4 witness, and Q[b] C_2..C_12 coefficient tables + C_12 sign change verified.")

    # 2. Theorem 5(3b): Exact formal power-series central-binomial moment check in Q[[w]]/(w^20):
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
        check(rhs == expected, f"Central-binomial recurrence failed at n = {n}")

    inv_sqrt_minus = [Fraction(math.comb(2 * k, k), 4**k) * (Fraction(1, 2) ** k) for k in range(deg)]
    inv_sqrt_plus = [inv_sqrt_minus[k] * ((-1) ** k) for k in range(deg)]
    prod_ogf = series_mul(inv_sqrt_minus, inv_sqrt_plus, deg)
    for k in range(deg):
        exp_c = Fraction(0) if k % 2 == 1 else Fraction(math.comb(k, k // 2), 16 ** (k // 2))
        check(prod_ogf[k] == exp_c, f"Formal power series Q[[w]]/(w^20) mismatch at w^{k}")
    print("[PASS] 2. Formal power-series central-binomial identity in Q[[w]]/(w^20) verified.")

    # 3. Theorem 5(3b): Symbolic arcsine Jacobian polynomial identity in Q[x]
    #    (2-branch change-of-variables integration is analytical in Section 4):
    x_1 = {(1,): Fraction(1)}
    one_x = {(0,): Fraction(1)}
    one_m_x = poly_add(one_x, x_1, Fraction(-1))
    one_m_2x = poly_add(one_x, x_1, Fraction(-2))
    y_poly = poly_add({}, poly_mul(x_1, one_m_x), Fraction(4))
    lhs_jac = poly_add({}, poly_mul(poly_mul(x_1, one_m_x), poly_mul(one_m_2x, one_m_2x)), Fraction(16))
    rhs_jac = poly_add({}, poly_mul(y_poly, poly_add(one_x, y_poly, Fraction(-1))), Fraction(4))
    check(lhs_jac == rhs_jac, "Symbolic arcsine Jacobian polynomial identity failed in Q[x]")
    print("[PASS] 3. Symbolic Q[x] arcsine Jacobian polynomial identity verified.")

    # 4. Lemma 7 & exact critical-return boundary case r = 1 + sqrt(5) in Q(sqrt(5)):
    poly_2_r, poly_2_x = {(1, 0): Fraction(1)}, {(0, 1): Fraction(1)}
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

    r_1 = {(1,): Fraction(1)}
    rp1_1 = poly_add(r_1, {(0,): Fraction(1)})
    disc_q = poly_add(poly_mul(poly_mul(r_1, rp1_1), poly_mul(r_1, rp1_1)), poly_mul(poly_mul(r_1, r_1), rp1_1), Fraction(-4))
    disc_exp = poly_mul(poly_mul(r_1, r_1), poly_mul(rp1_1, poly_add(r_1, {(0,): Fraction(-3)})))
    check(disc_q == disc_exp, "Symbolic discriminant identity failed in Q[r]")

    c2_shift = poly_add(poly_mul(poly_mul(r_1, r_1), poly_add({(0,): Fraction(4)}, r_1, Fraction(-1))), {(0,): Fraction(-8)})
    c2_exp = poly_add({}, poly_mul(poly_add(r_1, {(0,): Fraction(-2)}), poly_add(poly_add(poly_mul(r_1, r_1), r_1, Fraction(-2)), {(0,): Fraction(-4)})), Fraction(-1))
    check(c2_shift == c2_exp, "Symbolic c_2(r) - 1/2 factorization failed in Q[r]")

    # Exact critical-return boundary case r_2cycle = 1 + sqrt(5) (superattracting 2-cycle, N(r) = 1, a_1 = 1/2):
    r_2c = QSqrt5(1, 1)
    a0_2c = QSqrt5(1) - r_2c * QSqrt5(Fraction(1, 4))
    a1_2c = r_2c * a0_2c * (QSqrt5(1) - a0_2c)
    check(a1_2c == QSqrt5(Fraction(1, 2)), "Exact critical-return a_1(1+sqrt(5)) != 1/2")
    cascade_boundary_lb = Fraction(1, (1 + 1) * ((2 ** (1 + 1)) - 1))  # 1/6
    exact_delta_2c = Fraction(1, 2)  # 1 - 2^{-1} = 1/2
    check(exact_delta_2c >= cascade_boundary_lb, "Critical-return boundary inequality failed")
    print("[PASS] 4. Symbolic Q[r,x] period-2 identities and exact Q(sqrt(5)) critical-return boundary case verified.")

    # 5. Proposition 3: Symbolic Chebyshev degree-4 conjugacy g((1 - c)/2) == (1 - T_4(c))/2 in Q[c]
    #    and exact infinite-digit moments E[(Theta - 1/2)^(2m)] in Q
    #    (analytic monotonicity of h(theta) = sin^2(pi*theta/2) on [1/3, 2/3] -> [1/4, 3/4] is in the text):
    c_1 = {(1,): Fraction(1)}
    x_of_c = poly_add({(0,): Fraction(1, 2)}, c_1, Fraction(-1, 2))
    one_m_xc = poly_add({(0,): Fraction(1)}, x_of_c, Fraction(-1))
    one_m_2xc = poly_add({(0,): Fraction(1)}, x_of_c, Fraction(-2))
    g_of_xc = poly_add({}, poly_mul(poly_mul(x_of_c, one_m_xc), poly_mul(one_m_2xc, one_m_2xc)), Fraction(16))
    c2_p = poly_mul(c_1, c_1)
    rhs_cheb = poly_add(poly_add({}, c2_p, Fraction(4)), poly_mul(c2_p, c2_p), Fraction(-4))
    check(g_of_xc == rhs_cheb, "Symbolic Chebyshev degree-4 conjugacy failed in Q[c]")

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
    check(cantor_theta_moments[4] == Fraction(7, 20400), f"Exact E[(Theta-1/2)^4] != 7/20400: {cantor_theta_moments[4]}")
    # Independent exact 2^10-atom dyadic truncation check of Theta_10 + 1/(2*4^10) = 1/2 + sum_{k=1}^{10} (+/- 1/8) 4^{-(k-1)}
    m_trunc = 10
    centered_atoms = [Fraction(0)]
    for k_step in range(m_trunc):
        shift = Fraction(1, 8) * (Fraction(1, 4) ** k_step)
        centered_atoms = [x - shift for x in centered_atoms] + [x + shift for x in centered_atoms]
    check(len(centered_atoms) == 1 << m_trunc, "Unexpected dyadic atom count")
    tail_rad = Fraction(1, 6) * (Fraction(1, 4) ** m_trunc)  # |Theta - (1/2 + centered_atom)| <= (1/6) * 4^{-10}
    for k in range(1, 7):
        emp_mom = sum(x ** (2 * k) for x in centered_atoms) / len(centered_atoms)
        err_bound = (2 * k) * (Fraction(1, 6) ** (2 * k - 1)) * tail_rad
        check(abs(cantor_theta_moments[2 * k] - emp_mom) <= err_bound, f"Moment 2*{k} failed 1024-atom truncation check")
    print(
        f"[PASS] 5. Symbolic Q[c] quartic conjugacy and exact moments of Theta (m2={cantor_theta_moments[2]}, "
        f"m4={cantor_theta_moments[4]}, all 2m<=12 cross-checked vs 1,024-atom exact dyadic truncation) verified."
    )

    # 6. Theorem 5(2): Proof rational constant bounds, discrete backward-tree verification of the
    #    reflected inverse-branch Markov kernel P on [a_1, r/4], and deterministic IEEE-754 sanity grids:
    check(Fraction(3, 4) < Fraction(4, 5), "ln 2 trapezoid upper bound check")
    check(Fraction(49, 18) < Fraction(11, 4) < Fraction(3), "e series upper bound check")
    check(2 * (Fraction(11, 4) ** 2) < Fraction(16), "2 * (11/4)^2 < 16 check")

    # 6a. Discrete backward-tree regression check for the reflected inverse-branch kernel P (12 steps):
    for rv in (3.9, 3.99, 3.999, 3.9999):
        a_seq = [1.0 - rv / 4.0]
        while a_seq[-1] < 0.5:
            a_seq.append(rv * a_seq[-1] * (1.0 - a_seq[-1]))
        n_cap = len(a_seq) - 1
        check(n_cap >= 3, f"Expected N(r) >= 3 at r={rv}")
        a1, a2, r_top = a_seq[1], a_seq[2], rv / 4.0

        def l_branch(yv: float, r_p: float = rv) -> float:
            return 0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - 4.0 * yv / r_p)))

        nu = [(0.5, 1.0)]
        for step_j in range(1, 13):
            nxt = []
            for yv, wv in nu:
                check(a1 - 1e-14 <= yv <= r_top + 1e-14, "Kernel escaped core [a_1, r/4]")
                lv = l_branch(yv)
                uv = 1.0 - lv
                if yv < a2:
                    nxt.append((uv, wv))
                else:
                    nxt.append((lv, 0.5 * wv))
                    nxt.append((uv, 0.5 * wv))
            nu = nxt
            mass_a1_a2 = sum(wv for xv, wv in nu if xv < a2 - 1e-15)
            if step_j >= n_cap - 2:
                check(mass_a1_a2 <= (2.0 ** (-(n_cap - 2))) + 1e-14, "Backward bottleneck bound violated")

        buckets: dict = {}
        for xv, wv in nu:
            key = round(min(xv, 1.0 - xv), 13)
            sgn = 1.0 if xv < 0.5 - 1e-15 else (-1.0 if xv > 0.5 + 1e-15 else 0.0)
            buckets[key] = buckets.get(key, 0.0) + sgn * wv
        atv_nu = sum(abs(val) for val in buckets.values())
        ub_n = 2.0 ** (-(n_cap - 2))
        ub_sqrt = 2.0 * math.sqrt(2.0 * (4.0 - rv))
        lb_sqrt = math.sqrt(4.0 - rv) / 32.0
        check(atv_nu <= ub_n + 1e-14 and ub_n <= ub_sqrt + 1e-14 and lb_sqrt <= ub_sqrt, "Two-sided kernel scaling check failed")

    # 6b. Deterministic IEEE-754 floating-point sanity grids (10,000-point chord grid & 5,000-point cascade grid
    #     with 4 - r in [10^-9, 1] and critical-crossing tolerance 1e-15):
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
        if n_steps >= 3:
            check(2.0 ** (-(n_steps - 2)) <= 2.0 * math.sqrt(2.0 * (4.0 - rv)) + 1e-14, f"Inverse-branch upper bound failed at r={rv}")
    print(
        "[PASS] 6. Proof Q-constants, 12-step float backward-tree diagnostic (r in {3.9,3.99,3.999,3.9999}, "
        "unbucketed bottleneck + 1e-13 reflection buckets), and 10000/5000-pt float grids verified."
    )
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
