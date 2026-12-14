#!/usr/bin/env python3
"""Standalone symbolic, exact-arithmetic, and finite-level verification suite for:
Dynamical defect rigidity under the Boole-Chebyshev doubling map,
dyadic ghost functions, and an altitude-free proof of the Pythagorean theorem.

Uses only the Python 3 standard library (fractions, math) with explicit
RuntimeError checks so that offline container replay runs identically under -O.
"""
from fractions import Fraction
import math


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


# Minimal multivariate polynomial ring over Q represented as dict[tuple[int,...], Fraction].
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


def check_symbolic_polynomial_identities():
    # Ring Q[u, v, phi2, phi_tu2] (nvars = 4)
    nv = 4
    one = poly_const(1, nv)
    two = poly_const(2, nv)
    four = poly_const(4, nv)
    u = poly_var(0, nv)
    v = poly_var(1, nv)
    phi2 = poly_var(2, nv)  # represents phi(u)^2

    u2 = poly_mul(u, u)
    v2 = poly_mul(v, v)
    uv = poly_mul(u, v)

    # 1a. Brahmagupta-Fibonacci / sub-unit composition identity in Q[u, v]:
    # (1 + u^2)(1 + v^2) == (1 - u*v)^2 + (u + v)^2
    lhs_bf = poly_mul(poly_add(one, u2), poly_add(one, v2))
    rhs_bf = poly_add(poly_pow(poly_sub(one, uv), 2, nv), poly_pow(poly_add(u, v), 2, nv))
    require(poly_sub(lhs_bf, rhs_bf) == {}, "Brahmagupta-Fibonacci identity failed in Q[u, v]")

    # 1b. Boole-Chebyshev denominator-cleared identity in Q[u]:
    # (1 - u^2)^2 + (2u)^2 == (1 + u^2)^2
    om_u2 = poly_sub(one, u2)
    op_u2 = poly_add(one, u2)
    lhs_bc = poly_add(poly_pow(om_u2, 2, nv), poly_pow(poly_mul(two, u), 2, nv))
    rhs_bc = poly_pow(op_u2, 2, nv)
    require(poly_sub(lhs_bc, rhs_bc) == {}, "Boole-Chebyshev Pythagorean identity failed in Q[u]")

    # 1c. Symbolic squaring and additive defect amplification in Q[u, phi2]:
    # Under (R1)-(R2), (1 - u^2)^2 * phi(T(u))^2 == phi(u)^4.
    # Cleared of denominators by multiplying by (1 - u^2)^2:
    # (1 - u^2)^2 * Delta(T(u)) = phi2^2 - (1 + u^2)^2,
    # while cleared RHS = (phi2 + 1 + u^2) * (phi2 - (1 + u^2)).
    delta_u = poly_sub(phi2, op_u2)
    cleared_delta_tu = poly_sub(poly_pow(phi2, 2, nv), poly_pow(op_u2, 2, nv))
    cleared_amp_rhs = poly_mul(poly_add(phi2, op_u2), delta_u)
    require(
        poly_sub(cleared_delta_tu, cleared_amp_rhs) == {},
        "Symbolic additive defect amplification failed in Q[u, phi(u)^2]",
    )

    # 1d. Symbolic branch verification of 2*T(u)/(1 + T(u)^2) < 2 * (2u/(1 + u^2)) for u != 1:
    # Cleared difference: 2*(2u)*(1 + u^2) - 4u*(1 - u^2) = 8 u^3 > 0 on (0, 1),
    # and 2*(2u)*(1 + u^2) - 4u*(u^2 - 1) = 8 u > 0 on (1, infty).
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

    # 1e. Symbolic single-instance ghost elimination in Q[alpha]:
    # Squaring phi_alpha(1) * phi_alpha(1/2) = (1/2) * phi_alpha(3) gives
    # (2*alpha) * (1 + 1/4) - (1/4) * (1 + 9) = (5/2)*(alpha - 1) in Q[alpha].
    alpha = poly_var(0, 1)
    one1 = poly_const(1, 1)
    sq_eq = poly_sub(
        poly_mul(poly_const(2, 1), poly_mul(alpha, poly_const(Fraction(5, 4), 1))),
        poly_const(Fraction(10, 4), 1),
    )
    expected_lin = poly_mul(poly_const(Fraction(5, 2), 1), poly_sub(alpha, one1))
    require(poly_sub(sq_eq, expected_lin) == {}, "Single-instance linear polynomial (5/2)(alpha - 1) mismatch")


def t_frac(x):
    require(x != 1, "T_frac evaluated at singular point 1")
    p, q = x.numerator, x.denominator
    return Fraction(2 * p * q, abs(q * q - p * p))


def check_rational_orbits_and_parity():
    # Exhaustively check all reduced fractions p/q with 1 <= p, q <= 25, p != q:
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
    require(checked > 350, "Unexpectedly few coprime pairs checked")

    # Orbit sum-of-squares invariants along 2, 3, and 4 through 7 steps:
    x2, x3, x4 = Fraction(2, 1), Fraction(3, 1), Fraction(4, 1)
    for k in range(7):
        require(x2 != 1 and x2.numerator**2 + x2.denominator**2 == 5 ** (2**k), "Orbit of 2 SOS mismatch")
        require(x4 != 1 and x4.numerator**2 + x4.denominator**2 == 17 ** (2**k), "Orbit of 4 SOS mismatch")
        if k >= 1:
            require(x3 != 1 and x3.numerator**2 + x3.denominator**2 == 5 ** (2**k), "Orbit of 3 SOS mismatch")
        x2, x3, x4 = t_frac(x2), t_frac(x3), t_frac(x4)


def check_dyadic_ghost_tree_and_bounds():
    # Finite preimage tree E_0..E_10 (2047 points) together with analytical w_k <= 2^{-k} checks:
    levels = {0: [1.0]}
    for k in range(1, 11):
        cur = []
        for y in levels[k - 1]:
            u_small = y / (1.0 + math.sqrt(1.0 + y * y))
            cur.extend([u_small, 1.0 / u_small])
        levels[k] = cur

    min_upper = float("inf")
    max_lower = 0.0
    w_k = 1.0
    for k, pts in levels.items():
        require(len(pts) == 2**k, f"|E_{k}| != 2^{k}")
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
    # Exact multiplication in Q(sqrt(26)): (a + b*sqrt(26))*(c + d*sqrt(26))
    a, b = x
    c, d = y
    return (a * c + 26 * b * d, a * d + b * c)


def q26_inv(x):
    a, b = x
    denom = a * a - 26 * b * b
    require(denom != 0, "Zero norm in Q(sqrt(26))")
    return (a / denom, -b / denom)


def check_independence_witnesses():
    # Dropping (R2): two-point symmetric perturbation at {4, 1/4} in exact Q:
    phi_4 = Fraction(9, 2)
    phi_q4 = Fraction(9, 8)
    require(Fraction(4, 1) < phi_4 < Fraction(5, 1), "Side bounds at u=4 failed")
    require(Fraction(1, 1) < phi_q4 < Fraction(5, 4), "Side bounds at u=1/4 failed")
    require(4 * phi_q4 == phi_4, "Reciprocal symmetry at {4, 1/4} failed")

    # Dropping (R1): exact check in Q(sqrt(26)) that u_0 = (sqrt(26) - 1)/5 satisfies
    # T_tilde(u_0) = 2*u_0 / (1 - u_0^2) == 5, and exact Q check that 1/5 exits (0, 1) in 2 steps:
    u0 = (Fraction(-1, 5), Fraction(1, 5))
    u0_sq = q26_mul(u0, u0)
    one_minus_u0_sq = (Fraction(1, 1) - u0_sq[0], -u0_sq[1])
    two_u0 = (2 * u0[0], 2 * u0[1])
    tu0 = q26_mul(two_u0, q26_inv(one_minus_u0_sq))
    require(tu0 == (Fraction(5, 1), Fraction(0, 1)), "Exact Q(sqrt(26)) check T_tilde(u_0) = 5 failed")
    require(u0[1] != 0, "u_0 must be irrational in Q(sqrt(26)) \\ Q")

    # Exact domain-exit check for 1/5 under T_tilde: (0, 1) -> (0, infty):
    s0 = Fraction(1, 5)
    s1 = (2 * s0) / (1 - s0 * s0)
    s2 = (2 * s1) / (1 - s1 * s1)
    require(s1 == Fraction(5, 12) and Fraction(0, 1) < s1 < Fraction(1, 1), "T_tilde(1/5) != 5/12")
    require(s2 == Fraction(120, 119) and s2 > 1, "T_tilde^2(1/5) = 120/119 must exit (0, 1)")

    # Finite 15-step numerical check along backward sequence u_n = T_tilde^{-(n+1)}(5):
    def t_tilde(u_val):
        return 2.0 * u_val / (1.0 - u_val * u_val)

    def t_tilde_inv(v_val):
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


def main():
    check_symbolic_polynomial_identities()
    print("[PASS] 1. Symbolic polynomial identities in Q[u,v,Phi_u] and linear ghost elimination in Q[alpha] verified.")
    check_rational_orbits_and_parity()
    print("[PASS] 2. Exhaustive coprime parity transition (1<=p,q<=25) and SOS squaring orbits verified.")
    check_dyadic_ghost_tree_and_bounds()
    print("[PASS] 3. Finite preimage levels E_0..E_10 (2047 points) and analytical Bernoulli lower bounds checked.")
    check_independence_witnesses()
    print("[PASS] 4. Exact Q(sqrt(26)) preimage, 2-step (0,1)-exit of 1/5, and finite ZF witness checks verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
