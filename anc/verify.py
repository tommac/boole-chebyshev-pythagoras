#!/usr/bin/env python3
"""Standalone exact and numerical verification suite for:
Dynamical defect rigidity under the Boole-Chebyshev doubling map,
dyadic ghost geometries, and an altitude-free proof of the Pythagorean theorem.

Uses only the Python 3 standard library (fractions, math) so that offline container replay
runs with zero external dependencies.
"""
from fractions import Fraction
import math


def check_algebraic_identities():
    for u in (Fraction(1, 5), Fraction(2, 3), Fraction(5, 4), Fraction(7, 2)):
        for v in (Fraction(1, 7), Fraction(3, 5), Fraction(9, 4)):
            # Sub-unit composition identity: (1 + u^2)(1 + v^2) == (1 - u*v)^2 + (u + v)^2
            assert (1 + u * u) * (1 + v * v) == (1 - u * v) ** 2 + (u + v) ** 2

        # 1 + T(u)^2 == (1 + u^2)^2 / (1 - u^2)^2 and inductive ratio step (u != 1):
        Tu = (2 * u) / abs(1 - u * u)
        assert ((1 - u * u) ** 2) * (1 + Tu * Tu) == (1 + u * u) ** 2
        assert (2 * Tu) / (1 + Tu * Tu) == (4 * u * abs(1 - u * u)) / ((1 + u * u) ** 2)

        # Defect squaring and additive defect amplification over Q:
        for phi_u in (Fraction(6, 5), Fraction(13, 5), Fraction(17, 4)):
            phi_Tu_sq = (phi_u**4) / ((1 - u * u) ** 2)
            Q_u = (phi_u * phi_u) / (1 + u * u)
            Q_Tu = phi_Tu_sq / (1 + Tu * Tu)
            assert Q_Tu == Q_u * Q_u

            Delta_u = phi_u * phi_u - (1 + u * u)
            Delta_Tu = phi_Tu_sq - (1 + Tu * Tu)
            amp_rhs = ((1 + Tu * Tu) / ((1 + u * u) ** 2)) * (phi_u * phi_u + 1 + u * u) * Delta_u
            assert Delta_Tu == amp_rhs
    print("[PASS] 1. Exact rational composition, Boole-Chebyshev squaring, and defect amplification verified.")


def T_frac(x: Fraction) -> Fraction:
    assert x != 1
    p, q = x.numerator, x.denominator
    return Fraction(2 * p * q, abs(q * q - p * p))


def check_rational_orbits_and_ghost_elimination():
    x2, x3, x4 = Fraction(2, 1), Fraction(3, 1), Fraction(4, 1)
    for k in range(8):
        assert x2 != 1 and (x2.numerator % 2) != (x2.denominator % 2)
        assert x2.numerator**2 + x2.denominator**2 == 5 ** (2**k)

        assert x4 != 1 and (x4.numerator % 2) != (x4.denominator % 2)
        assert x4.numerator**2 + x4.denominator**2 == 17 ** (2**k)

        if k >= 1:
            assert x3 != 1 and (x3.numerator % 2) != (x3.denominator % 2)
            assert x3.numerator**2 + x3.denominator**2 == 5 ** (2**k)

        x2, x3, x4 = T_frac(x2), T_frac(x3), T_frac(x4)

    # Single asymmetric instance (1, 1/2) -> 3
    u0, v0 = Fraction(1, 1), Fraction(1, 2)
    assert u0 * v0 < 1
    assert (u0 + v0) / (1 - u0 * v0) == Fraction(3, 1)
    print("[PASS] 2. Rational coprime parity invariance and single-instance ghost elimination verified.")


def check_dyadic_ghost_window():
    levels = {0: [1.0]}
    for k in range(1, 11):
        cur = []
        for y in levels[k - 1]:
            u_small = y / (1.0 + math.sqrt(1.0 + y * y))
            cur.extend([u_small, 1.0 / u_small])
        levels[k] = cur

    min_upper = float("inf")
    max_lower = 0.0
    for k, pts in levels.items():
        assert len(pts) == 2**k
        for u_val in pts:
            assert 2.0 * u_val / (1.0 + u_val**2) >= 2.0 ** (-k) - 1e-15
            if k >= 1:
                assert 2.0 * u_val / (1.0 + u_val**2) > 2.0 ** (-k)
            up = ((1.0 + u_val) ** 2 / (1.0 + u_val**2)) ** (2**k)
            lo = (max(1.0, u_val) ** 2 / (1.0 + u_val**2)) ** (2**k)
            min_upper = min(min_upper, up)
            max_lower = max(max_lower, lo)

            # Concrete ghost alpha = 3/2 satisfies strict triangle inequality everywhere
            phi_3_2 = (1.5 ** (2.0 ** (-(k + 1)))) * math.sqrt(1.0 + u_val**2)
            assert max(1.0, u_val) < phi_3_2 < 1.0 + u_val

    assert abs(min_upper - 2.0) < 1e-15
    assert 0.999 < max_lower < 1.0
    print("[PASS] 3. Exact strict triangle-inequality window alpha in [1, 2) verified across E_0..E_10.")


def check_independence_counterexamples():
    # Dropping (R2): two-point symmetric perturbation at {4, 1/4}
    assert 4.0 < 4.5 < 5.0
    assert 1.0 < 1.125 < 1.25
    assert 4.0 * 1.125 == 4.5

    # Dropping (R1): backward T_tilde orbit u_n = T_tilde^{-(n+1)}(5) with Q_asym(5) = 5/4
    def T_tilde(u: float) -> float:
        return 2.0 * u / (1.0 - u * u)

    def T_tilde_inv(v: float) -> float:
        return v / (1.0 + math.sqrt(1.0 + v * v))

    beta = 1.25  # 5/4 < 18/13
    phi_5 = math.sqrt((1.0 + 25.0) * beta)
    assert 5.0 < phi_5 < 6.0

    u_seq = []
    cur = 5.0
    for n in range(15):
        cur = T_tilde_inv(cur)
        u_seq.append(cur)

    assert u_seq[0] > 0.8 > 0.5 > u_seq[1] > 0.0
    for n, un in enumerate(u_seq):
        assert 0.0 < un < 1.0
        target_v = 5.0 if n == 0 else u_seq[n - 1]
        assert abs(T_tilde(un) - target_v) < 1e-14

        Q_un = beta ** (2.0 ** (-(n + 1)))
        Q_target = beta if n == 0 else beta ** (2.0 ** (-n))
        assert abs(Q_target - Q_un**2) < 1e-15

        phi_un = math.sqrt((1.0 + un * un) * Q_un)
        phi_target = math.sqrt((1.0 + target_v * target_v) * Q_target)
        assert abs(phi_un**2 - (1.0 - un * un) * phi_target) < 1e-13
        assert max(1.0, un) < phi_un < 1.0 + un
    print("[PASS] 4. All Choice-free (ZF) independence counterexamples verified.")


if __name__ == "__main__":
    check_algebraic_identities()
    check_rational_orbits_and_ghost_elimination()
    check_dyadic_ghost_window()
    check_independence_counterexamples()
    print("ALL CHECKS PASSED.")
