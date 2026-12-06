#!/usr/bin/env python3
"""Standalone verification suite for:
Spontaneous reflection-symmetry breaking, odd-moment rigidity, and an
entropy-asymmetry inequality for the logistic family.

Uses only the Python 3 standard library (fractions, math) so that offline container replay
runs with zero external dependencies.
"""
from fractions import Fraction
import math


def series_mul(a, b, deg):
    out = [Fraction(0)] * deg
    for i in range(deg):
        if a[i] == 0:
            continue
        for j in range(deg - i):
            out[i + j] += a[i] * b[j]
    return out


def main():
    # 1. Centering identity (Theorem 1): r*(1/2 + u)*(1/2 - u) - 1/2 == (r - 2)/4 - r*u^2 over Q
    for r in (Fraction(1, 3), Fraction(2), Fraction(7, 2), Fraction(4)):
        a = (r - 2) / Fraction(4)
        for u in (Fraction(-1, 2), Fraction(-1, 5), Fraction(0), Fraction(3, 7)):
            lhs = r * (Fraction(1, 2) + u) * (Fraction(1, 2) - u) - Fraction(1, 2)
            rhs = a - r * u * u
            assert lhs == rhs
    print("[PASS] 1. Exact rational centering identity verified.")

    # 2. Binomial/generating-function symmetric moments at r = 4 (Theorem 3)
    for n in range(1, 21):
        rhs = sum(
            math.comb(n, j)
            * (Fraction(1, 2) ** (n - j))
            * ((-4) ** j)
            * math.comb(2 * j, j)
            * (Fraction(1, 16) ** j)
            for j in range(n + 1)
        )
        expected = (
            Fraction(0)
            if n % 2 == 1
            else math.comb(n, n // 2) * (Fraction(1, 16) ** (n // 2))
        )
        assert rhs == expected

    # Formal power series check in Q[[w]]/(w^18):
    # (1 - w/2)^(-1/2) * (1 + w/2)^(-1/2) == (1 - w^2/4)^(-1/2)
    deg = 18
    inv_sqrt_minus = [Fraction(math.comb(2 * k, k), 4**k) * (Fraction(1, 2) ** k) for k in range(deg)]
    inv_sqrt_plus = [inv_sqrt_minus[k] * ((-1) ** k) for k in range(deg)]
    prod_ogf = series_mul(inv_sqrt_minus, inv_sqrt_plus, deg)
    for k in range(deg):
        exp_c = Fraction(0) if k % 2 == 1 else Fraction(math.comb(k, k // 2), 16 ** (k // 2))
        assert prod_ogf[k] == exp_c
    print("[PASS] 2. Exact rational symmetric moments and OGF identity at r = 4 verified.")

    # 3. Algebraic Jacobian invariance of arcsine density at r = 4 over Q:
    #    16 * x * (1 - x) * (1 - 2x)^2 == 4 * y * (1 - y) where y = 4 * x * (1 - x)
    for k in range(1, 40):
        x = Fraction(k, 40)
        y = 4 * x * (1 - x)
        lhs_sq = 16 * x * (1 - x) * ((1 - 2 * x) ** 2)
        rhs_sq = 4 * y * (1 - y)
        assert lhs_sq == rhs_sq
    print("[PASS] 3. Exact rational Jacobian invariance of the Ulam-von Neumann arcsine law verified.")

    # 4. Pre-chaotic factorization of f_r(f_r(x)) - x and trapping on (2, 3]:
    for r in (Fraction(5, 4), Fraction(2), Fraction(5, 2), Fraction(3), Fraction(7, 2), Fraction(4)):
        disc_Q = (-r * (r + 1)) ** 2 - 4 * (r * r) * (r + 1)
        assert disc_Q == (r * r) * (r + 1) * (r - 3)
        c2_shift = r * (r / 4) * (1 - r / 4) - Fraction(1, 2)
        assert c2_shift == -(r - 2) * (r * r - 2 * r - 4) / 16
        for m in range(9):
            x = Fraction(m, 8)
            fx = r * x * (1 - x)
            f2x = r * fx * (1 - fx)
            Q_r = (r * r) * (x * x) - r * (r + 1) * x + (r + 1)
            assert -x * (r * x - (r - 1)) * Q_r == f2x - x
    print("[PASS] 4. Exact rational period-2 factorization and trapping identities verified.")

    # 5. Symmetrized binary Shannon entropy chord bound:
    n_grid = 10000
    for i in range(n_grid):
        s = i * (1.0 - 1e-12) / (n_grid - 1)
        pv = 0.5 * (1.0 + s)
        h_tilde = -pv * math.log(pv) - (1.0 - pv) * math.log(1.0 - pv)
        assert h_tilde >= math.log(2.0) * (1.0 - s) - 1e-15
    print("[PASS] 5. Symmetrized binary Shannon entropy chord bound verified.")

    # 6. Critical-orbit cascade & sqrt(4 - r) / 32 bound across [3, 4):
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
        assert (4.0 ** (n_steps - 1)) * (4.0 - rv) < 16.0
        cascade_lb = n_steps / ((n_steps + 1) * ((2 ** (n_steps + 1)) - 1))
        assert cascade_lb >= math.sqrt(4.0 - rv) / 32.0
    print("[PASS] 6. Post-critical preimage cascade and sqrt(4 - r)/32 lower bound verified.")

    # 7. Quartic sharpness counterexample g(x) = 16 x (1 - x) (1 - 2x)^2 (Proposition 2):
    n_bits = 12
    n_pts = 1 << n_bits
    xc_list = []
    gxc_list = []
    tail = 0.5 / (4.0**n_bits)
    for code in range(n_pts):
        theta = tail
        pw = 0.25
        for k in range(n_bits):
            theta += (((code >> k) & 1) + 1) * pw
            pw *= 0.25
        s = math.sin(0.5 * math.pi * theta)
        xc = s * s
        gxc = 16.0 * xc * (1.0 - xc) * ((1.0 - 2.0 * xc) ** 2)
        xc_list.append(xc)
        gxc_list.append(gxc)
    for m in range(1, 7):
        m_x = sum((v - 0.5) ** m for v in xc_list) / n_pts
        m_gx = sum((v - 0.5) ** m for v in gxc_list) / n_pts
        assert abs(m_x - m_gx) < 1e-6
    m2_cantor = sum((v - 0.5) ** 2 for v in xc_list) / n_pts
    assert abs(m2_cantor - 0.125) > 0.08
    print("[PASS] 7. Degree-4 symmetric Cantor invariance counterexample verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
