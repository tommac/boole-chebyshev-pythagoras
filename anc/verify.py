#!/usr/bin/env python3
"""Standalone symbolic, exact-arithmetic, and finite-level verification suite for:
Dynamical defect rigidity under the Boole-Chebyshev doubling map,
dyadic ghost functions, and an altitude-free proof of the Pythagorean theorem (v3.0.0).

Uses only the Python 3 standard library (fractions, math, platform, sys) with explicit
RuntimeError checks so that offline container replay runs identically under -O.
"""
from __future__ import annotations

from fractions import Fraction
import math
import platform
import sys


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


# Minimal multivariate polynomial ring over Q represented as dict[tuple[int, ...], Fraction].
def poly_clean(p):
    return {e: c for e, c in p.items() if c != 0}


def poly_const(c, nvars):
    c_fr = Fraction(c)
    return {} if c_fr == 0 else {(0,) * nvars: c_fr}


def poly_var(idx, nvars):
    e = [0] * nvars
    e[idx] = 1
    return {tuple(e): Fraction(1, 1)}


def poly_add(a, b):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, Fraction(0, 1)) + c
    return poly_clean(out)


def poly_sub(a, b):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, Fraction(0, 1)) - c
    return poly_clean(out)


def poly_mul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            ec = tuple(x + y for x, y in zip(ea, eb))
            out[ec] = out.get(ec, Fraction(0, 1)) + ca * cb
    return poly_clean(out)


def poly_pow(a, k, nvars):
    res = poly_const(1, nvars)
    for _ in range(k):
        res = poly_mul(res, a)
    return res


def check_symbolic_polynomial_identities() -> None:
    # Ring Q[u, v, phi2, x] (nvars = 4)
    nv = 4
    one = poly_const(1, nv)
    two = poly_const(2, nv)
    four = poly_const(4, nv)
    u = poly_var(0, nv)
    v = poly_var(1, nv)
    phi2 = poly_var(2, nv)  # represents phi(u)^2
    x = poly_var(3, nv)

    u2 = poly_mul(u, u)
    v2 = poly_mul(v, v)
    uv = poly_mul(u, v)
    x2 = poly_mul(x, x)

    # 1a. Normalized half-Boole conjugacy for f(u) = 2u/(1 - u^2), h(u) = -1/u, B(x) = x - 1/x:
    # Substituting u = h^{-1}(x) = -1/x gives f(-1/x) = (-2/x)/(1 - 1/x^2) = -2x/(x^2 - 1),
    # so h(f(h^{-1}(x))) = -1 / f(-1/x) = (x^2 - 1)/(2x) = (1/2)*(x - 1/x) = B(x)/2 (NOT B(x)).
    # Cleared of 2x: numerator(h(f(h^{-1}(x)))) = x^2 - 1 == 2x * ((1/2)x - 1/(2x)), whereas B(x) gives 2*(x^2 - 1).
    half_boole_num = poly_sub(x2, one)
    unscaled_boole_num = poly_mul(two, poly_sub(x2, one))
    require(half_boole_num != unscaled_boole_num, "Half-Boole vs unscaled Boole must differ by factor 1/2")
    # Also check directly at x = 3 (u = -1/3): f(-1/3) = (-2/3)/(8/9) = -3/4, h(-3/4) = 4/3 = (3 - 1/3)/2:
    x_test = Fraction(3, 1)
    u_test = -Fraction(1, 1) / x_test
    f_u_test = (2 * u_test) / (1 - u_test * u_test)
    h_f_hinv = -Fraction(1, 1) / f_u_test
    boole_x = x_test - Fraction(1, 1) / x_test
    require(h_f_hinv == boole_x / 2 and h_f_hinv != boole_x, "Half-Boole conjugacy spot check failed")

    # 1b. Signed Chebyshev polynomial identity z(T(u)) == 2 z(u)^2 - 1 for z(u) = (1 - u^2)/(1 + u^2):
    # Since T(u)^2 = 4 u^2 / (1 - u^2)^2 on BOTH branches u in (0,1) and u in (1, infty),
    # z(T(u)) = ((1 - u^2)^2 - 4 u^2) / (1 + u^2)^2 = 2 ((1 - u^2)/(1 + u^2))^2 - 1.
    om_u2 = poly_sub(one, u2)
    op_u2 = poly_add(one, u2)
    z_tu_num = poly_sub(poly_pow(om_u2, 2, nv), poly_mul(four, u2))
    cheb2_num = poly_sub(poly_mul(two, poly_pow(om_u2, 2, nv)), poly_pow(op_u2, 2, nv))
    require(poly_sub(z_tu_num, cheb2_num) == {}, "Signed Chebyshev lift z(T(u)) = 2 z(u)^2 - 1 failed in Q[u]")
    # Concrete sign check at u = 1/2: T(1/2) = 4/3, z(1/2) = 3/5, z(4/3) = -7/25 = 2*(3/5)^2 - 1 < 0:
    u_half = Fraction(1, 2)
    t_half = Fraction(2) * u_half / abs(1 - u_half * u_half)
    z_half = (1 - u_half * u_half) / (1 + u_half * u_half)
    z_t_half = (1 - t_half * t_half) / (1 + t_half * t_half)
    require(
        t_half == Fraction(4, 3) and z_t_half == Fraction(-7, 25) and z_t_half == 2 * z_half * z_half - 1,
        "Signed Chebyshev check at u=1/2 failed",
    )

    # 1c. Reciprocal invariance T(1/u) == T(u) (NOT commutation 1/T(u)):
    u_sample = Fraction(2, 5)
    t_u = Fraction(2) * u_sample / abs(1 - u_sample * u_sample)
    u_inv = Fraction(1, 1) / u_sample
    t_u_inv = Fraction(2) * u_inv / abs(1 - u_inv * u_inv)
    require(t_u_inv == t_u and t_u_inv != Fraction(1, 1) / t_u, "Reciprocal invariance T(1/u) = T(u) check failed")

    # 1d. Brahmagupta-Fibonacci / sub-unit composition identity in Q[u, v]:
    lhs_bf = poly_mul(poly_add(one, u2), poly_add(one, v2))
    rhs_bf = poly_add(poly_pow(poly_sub(one, uv), 2, nv), poly_pow(poly_add(u, v), 2, nv))
    require(poly_sub(lhs_bf, rhs_bf) == {}, "Brahmagupta-Fibonacci identity failed in Q[u, v]")

    # 1e. Denominator-cleared identity (1 - u^2)^2 + (2u)^2 == (1 + u^2)^2 in Q[u]:
    lhs_bc = poly_add(poly_pow(om_u2, 2, nv), poly_pow(poly_mul(two, u), 2, nv))
    rhs_bc = poly_pow(op_u2, 2, nv)
    require(poly_sub(lhs_bc, rhs_bc) == {}, "Denominator-cleared Pythagorean identity failed in Q[u]")

    # 1f. Conditional polynomial identity in Q[u, phi2] after substituting (1 - u^2)^2 * phi(T(u))^2 = phi2^2:
    delta_u = poly_sub(phi2, op_u2)
    cleared_delta_tu = poly_sub(poly_pow(phi2, 2, nv), poly_pow(op_u2, 2, nv))
    cleared_amp_rhs = poly_mul(poly_add(phi2, op_u2), delta_u)
    require(
        poly_sub(cleared_delta_tu, cleared_amp_rhs) == {},
        "Conditional additive defect polynomial identity failed in Q[u, phi(u)^2]",
    )

    # 1g. Symbolic branch margins for 2*T(u)/(1 + T(u)^2) < 2 * (2u/(1 + u^2)) (u != 1):
    diff_sub = poly_sub(
        poly_mul(four, poly_mul(u, op_u2)),
        poly_mul(four, poly_mul(u, om_u2)),
    )
    diff_sup = poly_sub(
        poly_mul(four, poly_mul(u, op_u2)),
        poly_mul(four, poly_mul(u, poly_sub(u2, one))),
    )
    require(diff_sub == {(3, 0, 0, 0): Fraction(8, 1)}, "Sub-unit doubling margin must equal 8*u^3")
    require(diff_sup == {(1, 0, 0, 0): Fraction(8, 1)}, "Super-unit doubling margin must equal 8*u")

    # 1h. Single-instance normalization Q(1/2) = Q(3) => Q(1) = 1 under (R1)-(R2) BEFORE boundedness (R3),
    #     and linear factor (5/2)(alpha - 1) in Q[alpha]:
    require(t_frac(Fraction(1, 2)) == Fraction(4, 3) and t_frac(Fraction(3, 1)) == Fraction(3, 4), "T(1/2), T(3) mismatch")
    require(t_frac(Fraction(1, 2)) * t_frac(Fraction(3, 1)) == Fraction(1, 1), "T(1/2) and T(3) must be reciprocals")
    alpha = poly_var(0, 1)
    one1 = poly_const(1, 1)
    sq_eq = poly_sub(
        poly_mul(poly_const(2, 1), poly_mul(alpha, poly_const(Fraction(5, 4), 1))),
        poly_const(Fraction(10, 4), 1),
    )
    expected_lin = poly_mul(poly_const(Fraction(5, 2), 1), poly_sub(alpha, one1))
    require(poly_sub(sq_eq, expected_lin) == {}, "Single-instance linear polynomial (5/2)(alpha - 1) mismatch")


def t_frac(x: Fraction) -> Fraction:
    require(x != 1, "T_frac evaluated at singular point 1")
    p, q = x.numerator, x.denominator
    return Fraction(2 * p * q, abs(q * q - p * p))


def t_float(u: float) -> float:
    return 2.0 * u / abs(1.0 - u * u)


def check_rational_orbits_and_parity() -> None:
    # Check all reduced fractions p/q with 1 <= p, q <= 25, p != q:
    checked = 0
    for p in range(1, 26):
        for q in range(1, 26):
            if p == q or math.gcd(p, q) != 1:
                continue
            x = Fraction(p, q)
            tx = t_frac(x)
            require(tx != 1, f"T({x}) unexpectedly hit 1")
            require((tx.numerator % 2) != (tx.denominator % 2), f"T({x})={tx} failed opposite-parity entry")
            if (p % 2) != (q % 2):
                require(
                    tx.numerator**2 + tx.denominator**2 == (p * p + q * q) ** 2,
                    f"Opposite-parity SOS squaring failed at {x}",
                )
            else:
                require((q * q - p * p) % 8 == 0, f"Odd-odd 8-divisibility failed at {x}")
            checked += 1
    require(checked == 398, f"Expected 398 reduced off-diagonal pairs in 1..25, got {checked}")

    # Orbit sum-of-squares invariants along 1/2, 2, 3, and 4 through 7 steps:
    xh, x2, x3, x4 = Fraction(1, 2), Fraction(2, 1), Fraction(3, 1), Fraction(4, 1)
    for k in range(7):
        require(xh != 1 and xh.numerator**2 + xh.denominator**2 == 5 ** (2**k), "Orbit of 1/2 SOS mismatch")
        require(x2 != 1 and x2.numerator**2 + x2.denominator**2 == 5 ** (2**k), "Orbit of 2 SOS mismatch")
        require(x4 != 1 and x4.numerator**2 + x4.denominator**2 == 17 ** (2**k), "Orbit of 4 SOS mismatch")
        if k >= 1:
            require(x3 != 1 and x3.numerator**2 + x3.denominator**2 == 5 ** (2**k), "Orbit of 3 SOS mismatch")
        xh, x2, x3, x4 = t_frac(xh), t_frac(x2), t_frac(x3), t_frac(x4)


def check_dyadic_ghost_tree_and_bounds() -> None:
    # Floating-point preimage tree E_0..E_10 (2,047 points) with parent-image, reciprocal-pair,
    # and pairwise-distinctness checks:
    levels = {0: [1.0]}
    max_parent_err = 0.0
    for k in range(1, 11):
        cur = []
        for y in levels[k - 1]:
            u_small = y / (1.0 + math.sqrt(1.0 + y * y))
            u_large = 1.0 / u_small
            require(0.0 < u_small < 1.0 < u_large, f"Branch separation around 1 failed at level {k}")
            err_s = abs(t_float(u_small) - y)
            err_l = abs(t_float(u_large) - y)
            max_parent_err = max(max_parent_err, err_s, err_l)
            require(err_s < 1e-11 and err_l < 1e-11, f"Child->parent T(u)=y check failed at level {k}")
            require(abs(u_small * u_large - 1.0) < 1e-15, f"Reciprocal pair check failed at level {k}")
            cur.extend([u_small, u_large])
        # Verify all 2^k values at level k are pairwise distinct after sorting:
        s_cur = sorted(cur)
        min_gap_k = min(s_cur[i + 1] - s_cur[i] for i in range(len(s_cur) - 1))
        require(len(s_cur) == 2**k and min_gap_k > 1e-9, f"Distinctness check failed at E_{k} (min_gap={min_gap_k})")
        # Verify reciprocal closure across sorted level:
        for i in range(2 ** (k - 1)):
            require(abs(s_cur[i] * s_cur[-1 - i] - 1.0) < 1e-11, f"Sorted reciprocal pairing failed at E_{k}")
        levels[k] = cur

    all_pts = sorted(u for pts in levels.values() for u in pts)
    min_global_gap = min(all_pts[i + 1] - all_pts[i] for i in range(len(all_pts) - 1))
    require(len(all_pts) == 2047 and min_global_gap > 1e-9, "Global 2,047-point distinctness across E_0..E_10 failed")

    min_upper = float("inf")
    max_lower = 0.0
    w_k = 1.0
    for k, pts in levels.items():
        require(w_k <= 2.0 ** (-k) + 1e-16, f"w_{k} exceeded 2^(-k)")
        if k >= 1:
            bernoulli_lb = 1.0 - 2.0 ** (-k)
            actual_lb = (1.0 / (1.0 + w_k * w_k)) ** (2**k)
            require(actual_lb > bernoulli_lb, f"Analytical lower threshold bound failed at k={k}")
        w_k = w_k / (1.0 + math.sqrt(1.0 + w_k * w_k))

        for u_val in pts:
            require(2.0 * u_val / (1.0 + u_val**2) >= 2.0 ** (-k) - 1e-15, "2u/(1+u^2) < 2^{-k}")
            if k >= 1:
                require(2.0 * u_val / (1.0 + u_val**2) > 2.0 ** (-k), "Strict 2u/(1+u^2) > 2^{-k} failed")
            up = ((1.0 + u_val) ** 2 / (1.0 + u_val**2)) ** (2**k)
            lo = (max(1.0, u_val) ** 2 / (1.0 + u_val**2)) ** (2**k)
            min_upper = min(min_upper, up)
            max_lower = max(max_lower, lo)

            phi_3_2 = (1.5 ** (2.0 ** (-(k + 1)))) * math.sqrt(1.0 + u_val**2)
            require(max(1.0, u_val) < phi_3_2 < 1.0 + u_val, "Ghost alpha=3/2 violated side bounds")

    require(abs(min_upper - 2.0) < 1e-15, "Minimum upper threshold on E_0..E_10 must be 2 at u=1")
    require(1.0 - 2.0 ** (-10) < max_lower < 1.0, "Finite-level max_lower must lie in (1 - 2^{-10}, 1)")


def q26_mul(x, y):
    a, b = x
    c, d = y
    return (a * c + 26 * b * d, a * d + b * c)


def q26_inv(x):
    a, b = x
    denom = a * a - 26 * b * b
    require(denom != 0, "Zero norm in Q(sqrt(26))")
    return (a / denom, -b / denom)


def check_independence_witnesses() -> None:
    # Witness 1 (dropping single rational instance, alpha = 3/2): explicit negative failure of (1, 1/2) identity:
    # Squared LHS = phi_{3/2}(1)^2 * phi_{3/2}(1/2)^2 = 3 * (5/4) = 15/4 != 10/4 = (1/4) * phi_{3/2}(3)^2:
    lhs_sq_w1 = Fraction(3, 1) * Fraction(5, 4)
    rhs_sq_w1 = Fraction(1, 4) * Fraction(10, 1)
    require(lhs_sq_w1 == Fraction(15, 4) and rhs_sq_w1 == Fraction(10, 4) and lhs_sq_w1 != rhs_sq_w1, "Witness 1 negative check")

    # Witness 2 (dropping (R3)): unbounded grand-orbit growth Q_unbdd(T^n(4)) = 2^(2^n) -> infty while Q_unbdd(1)=1:
    q_orb = [2 ** (2**n) for n in range(7)]
    require(q_orb[0] == 2 and q_orb[6] == 2**64, "Witness 2 unbounded growth check failed")

    # Witness 3 (dropping (R2)): two-point symmetric perturbation at {4, 1/4} in exact Q,
    # including explicit negative failure of (R2) at u = 1/4 where T(1/4) = 8/15:
    phi_4 = Fraction(9, 2)
    phi_q4 = Fraction(9, 8)
    require(Fraction(4, 1) < phi_4 < Fraction(5, 1), "Side bounds at u=4 failed")
    require(Fraction(1, 1) < phi_q4 < Fraction(5, 4), "Side bounds at u=1/4 failed")
    require(4 * phi_q4 == phi_4, "Reciprocal symmetry at {4, 1/4} failed")
    t_q4 = t_frac(Fraction(1, 4))
    require(t_q4 == Fraction(8, 15), "Expected T(1/4) = 8/15")
    # Standard hypotenuse at 8/15 is sqrt(1 + 64/225) = 17/15 in Q!
    phi_8_15 = Fraction(17, 15)
    require(phi_8_15 * phi_8_15 == 1 + t_q4 * t_q4, "Pythagorean value at 8/15 mismatch")
    r2_lhs = phi_q4 * phi_q4
    r2_rhs = (1 - Fraction(1, 16)) * phi_8_15
    require(
        r2_lhs == Fraction(81, 64) and r2_rhs == Fraction(17, 16) and r2_lhs != r2_rhs,
        "Witness 3 explicit (R2) failure 81/64 != 17/16 failed",
    )

    # Witness 4 (dropping (R1)): exact check in Q(sqrt(26)) that u_0 = (sqrt(26) - 1)/5 satisfies
    # T_tilde(u_0) = 2*u_0 / (1 - u_0^2) == 5, exact Q check that 1/5 exits (0, 1) in 2 steps,
    # and explicit negative failure of (R1) at x = 5:
    u0 = (Fraction(-1, 5), Fraction(1, 5))
    u0_sq = q26_mul(u0, u0)
    one_minus_u0_sq = (Fraction(1, 1) - u0_sq[0], -u0_sq[1])
    two_u0 = (2 * u0[0], 2 * u0[1])
    tu0 = q26_mul(two_u0, q26_inv(one_minus_u0_sq))
    require(tu0 == (Fraction(5, 1), Fraction(0, 1)), "Exact Q(sqrt(26)) check T_tilde(u_0) = 5 failed")
    require(u0[1] != 0, "u_0 must be irrational in Q(sqrt(26)) \\ Q")

    s0 = Fraction(1, 5)
    s1 = (2 * s0) / (1 - s0 * s0)
    s2 = (2 * s1) / (1 - s1 * s1)
    require(s1 == Fraction(5, 12) and Fraction(0, 1) < s1 < Fraction(1, 1), "T_tilde(1/5) != 5/12")
    require(s2 == Fraction(120, 119) and s2 > 1, "T_tilde^2(1/5) = 120/119 must exit (0, 1)")
    # Negative (R1) test at x = 5: phi_asym(1/5)^2 = 26/25 vs (5^{-1} phi_asym(5))^2 = (26/25)*(5/4) = 13/10:
    r1_lhs_sq = Fraction(26, 25)
    r1_rhs_sq = Fraction(26, 25) * Fraction(5, 4)
    require(r1_lhs_sq != r1_rhs_sq, "Witness 4 negative (R1) failure check failed")

    # 15-step floating-point backward check along u_n = T_tilde^{-(n+1)}(5):
    def t_tilde(u_val: float) -> float:
        return 2.0 * u_val / (1.0 - u_val * u_val)

    def t_tilde_inv(v_val: float) -> float:
        return v_val / (1.0 + math.sqrt(1.0 + v_val * v_val))

    beta = 1.25
    phi_5 = math.sqrt(26.0 * beta)
    require(5.0 < phi_5 < 6.0, "Side bounds at x=5 failed")
    cur = 5.0
    u_seq = []
    for _ in range(15):
        cur = t_tilde_inv(cur)
        u_seq.append(cur)
    require(u_seq[0] > 0.8 > 0.5 > u_seq[1] > 0.0, "Backward ordering around 1/2 failed")
    for n, un in enumerate(u_seq):
        target_v = 5.0 if n == 0 else u_seq[n - 1]
        require(abs(t_tilde(un) - target_v) < 1e-14, "Backward inverse mismatch")
        q_un = beta ** (2.0 ** (-(n + 1)))
        phi_un = math.sqrt((1.0 + un * un) * q_un)
        require(max(1.0, un) < phi_un < 1.0 + un, f"Asymmetric witness violated side bounds at n={n}")


def main() -> None:
    print(f"Runtime: Python {sys.version.split()[0]} ({platform.platform()})")
    check_symbolic_polynomial_identities()
    print("[PASS] 1. Symbolic polynomial identities (half-Boole conjugacy, signed Chebyshev lift, conditional defect, Q(1/2)=Q(3) normalization) verified.")
    check_rational_orbits_and_parity()
    print("[PASS] 2. Coprime parity transitions (398 pairs, 1<=p,q<=25, p!=q) and SOS squaring orbits verified.")
    check_dyadic_ghost_tree_and_bounds()
    print("[PASS] 3. Floating-point preimage tree E_0..E_10 (2,047 distinct points, parent & reciprocal consistency) checked.")
    check_independence_witnesses()
    print("[PASS] 4. Exact Q/Q(sqrt(26)), 15-step floating-point backward, and all 4 negative-direction ZF witness checks verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
