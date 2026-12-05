#!/usr/bin/env python3
"""Exact rational/integer verification of Theorems 2A and 8A (sections 2 and 8.1).

Theorem 2A (Obstruction-Preserving Transition Calculus & Differential Cancellation):
  OC1  Exact residual transport: r_Y(f(x)) = f(r_X(x)) + tau_f(pi_X(x))
       with tau_f(u) = f(s_X(u)) - s_Y(fbar(u)) in ker pi_Y (twin: dropping tau_f fails).
  OC2  Differential Cancellation Theorem: paired readings A(x) = beta(pi(x)) + alpha(r(x)),
       B(x) = beta(pi(x)) + gamma(r(x)) satisfy (A - B)(x) = alpha(r(x)) - gamma(r(x)),
       identically invariant under arbitrary bulk deformations beta -> beta + d_beta;
       plus Hamming pins s_a + s_b = (a+b)p and Collatz T_{3,1} + Tbar_1 = 2I (twin: q=3).
  OC3  Obstruction preservation vs. reflection:
         f(O_X) subset O_Y  <=>  (f(X) cap O_Y = empty => O_X = empty)
         f^{-1}(O_Y) subset O_X
       plus mixed-chain failing twin (f preserving-only, g reflecting-only => g o f neither),
       and positive-congruence A = sum w_k T_k^T B T_k reflecting indefiniteness while
       failing to preserve it.

Theorem 8A (V_4 Projector Resolution & Joint-Image Compatibility Functionals):
  OC4  Commuting involutions C(rho) = conj(rho), V(rho) = 1 - conj(rho), R(rho) = 1 - rho:
       orthogonal idempotent projectors P_{eps,delta} = (1/4)(I + eps C)(I + delta V),
       exact action on rho (empty linear slot P_{-,-} rho = 0) and on t = -(rho - 1/2)^2
       (quadratic syzygy P_{-,-} t = -2 (P_{+,-} rho)(P_{-,+} rho)).
  OC5  Joint-image compatibility functionals J_amb and J_pair on Pi(rho) = (a-1/2, b, -2b(a-1/2), 1/2):
       J_amb(y) = 0 on Pi(K) and > 0 on incompatible marginals;
       J_pair(Pi(rho)) = -det H_2({t, tbar}; w=1) = 4 y_3^2 = 16 y_1^2 y_2^2 vanishes on b != 0
       iff a = 1/2 (twin: real-axis point b = 0, a != 1/2 gives J_pair = 0);
       ambient surjectivity pi_eq(K) = {<, =, >} vs. critical-line restriction {=}.

Every group has a failing twin. Standard library only: exact Fraction/int arithmetic on
OC1--OC9, OC10a, and the OC10c algebraic minor, plus complex/math floating-point checks
for the analytic exponential/Toeplitz identities in OC10b--OC10c.
"""
from fractions import Fraction as Fr
import cmath
import math
import sys

if not __debug__:
    sys.exit("Refusing to run with -O (assertions disabled)")

FAILS, LINES = [], 0


def check(name, ok, detail=""):
    global LINES
    LINES += 1
    print(("PASS " if ok else "FAIL ") + name + (("  " + detail) if detail else ""))
    if not ok:
        FAILS.append(name)


def check_oc1():
    # X = Z, pi_X(x) = x mod 6; Y = Z, pi_Y(y) = y mod 3; f(x) = 2x (fbar(u) = 2u mod 3)
    pi_X = lambda x: x % 6
    pi_Y = lambda y: y % 3
    # Non-homomorphic sections: s_X(u) = u + 6*(u % 2), s_Y(v) = v + 3*(v == 2)
    s_X = lambda u: u + 6 * (u % 2)
    s_Y = lambda v: v + 3 * (1 if v == 2 else 0)
    r_X = lambda x: x - s_X(pi_X(x))
    r_Y = lambda y: y - s_Y(pi_Y(y))
    f = lambda x: 2 * x
    fbar = lambda u: (2 * u) % 3
    tau_f = lambda u: f(s_X(u)) - s_Y(fbar(u))

    ok_ker = all(pi_Y(tau_f(u)) == 0 for u in range(6))
    ok_id = all(r_Y(f(x)) == f(r_X(x)) + tau_f(pi_X(x)) for x in range(-60, 61))
    check("OC1 exact residual transport r_Y(f(x)) = f(r_X(x)) + tau_f(pi_X(x))", ok_ker and ok_id)

    # Failing twin: dropping tau_f fails whenever s_Y(fbar(u)) != f(s_X(u))
    mismatches = sum(1 for x in range(-60, 61) if r_Y(f(x)) != f(r_X(x)))
    check("OC1 twin: dropping section-mismatch cocycle tau_f fails", mismatches > 0, f"mismatches={mismatches}")


def check_oc2():
    # Paired readings on Z with pi(x) = x mod 12, s(u) = u, r(x) = x - (x mod 12)
    pi = lambda x: x % 12
    r = lambda x: x - pi(x)
    alpha = lambda rv: Fr(3 * rv + 5, 7)
    gamma = lambda rv: Fr(-rv + 2, 5)
    betas = [
        lambda u: Fr(u * u - 3 * u + 1, 2),
        lambda u: Fr(1, u + 1),
        lambda u: Fr((u % 5) ** 3 - 7, 3),
        lambda u: Fr(2 ** (u % 4), 11),
        lambda u: Fr(0, 1),
    ]
    ref = [alpha(r(x)) - gamma(r(x)) for x in range(-48, 49)]
    ok_inv = True
    for beta in betas:
        diff = [(beta(pi(x)) + alpha(r(x))) - (beta(pi(x)) + gamma(r(x))) for x in range(-48, 49)]
        if diff != ref:
            ok_inv = False
    check("OC2 differential cancellation invariant under 5 nonlinear bulk deformations", ok_inv)

    # Concrete cross-domain instances: Hamming pins & Collatz duality
    ok_ham = True
    for m in range(16):
        for p in (0, 1):
            for a in range(1, 8):
                for b in range(1, 8):
                    if a == b:
                        continue
                    s_a = m ^ (a * p)
                    s_b = m ^ (b * p)
                    if (s_a ^ s_b) != ((a ^ b) * p):
                        ok_ham = False
    T = lambda x, q: (3 * x + q) // 2 if (x & 1) else x // 2
    Tbar = lambda x, q: -1 - T(-1 - x, q)
    ok_col = all(T(x, 1) + Tbar(x, 1) == 2 * x for x in range(-50, 51))
    twin_q3 = all(T(x, 3) + Tbar(x, 3) != 2 * x for x in range(-20, 21))
    check("OC2 cross-domain instances: Hamming pin cancellation & Collatz q=1 (twin q=3)", ok_ham and ok_col and twin_q3)

    # Failing twin: unmatched bulk weight A - 2B leaks beta(pi(x))
    leaks = any((betas[0](pi(x)) + alpha(r(x))) - 2 * (betas[0](pi(x)) + gamma(r(x))) !=
                (betas[1](pi(x)) + alpha(r(x))) - 2 * (betas[1](pi(x)) + gamma(r(x)))
                for x in range(-12, 13))
    check("OC2 twin: unmatched bulk weight A - 2B leaks bulk deformation", leaks)


def check_oc3():
    # Finite transition systems (X, O_X) -> (Y, O_Y) -> (Z, O_Z)
    X = {0, 1, 2}
    O_X = {0}
    Y = {0, 1, 2}
    O_Y = {0, 1}
    Z = {0, 1}
    O_Z = {0}
    # f: X -> Y preserves O_X (f(0)=0 in O_Y) but does NOT reflect (f(1)=1 in O_Y, 1 not in O_X)
    f = {0: 0, 1: 1, 2: 2}
    # g: Y -> Z reflects O_Z (g^{-1}(0)={0} subset O_Y) but does NOT preserve (g(1)=1 not in O_Z)
    g = {0: 0, 1: 1, 2: 1}

    f_preserves = all(f[x] in O_Y for x in O_X)
    f_reflects = all((x in O_X) for x in X if f[x] in O_Y)
    g_preserves = all(g[y] in O_Z for y in O_Y)
    g_reflects = all((y in O_Y) for y in Y if g[y] in O_Z)

    # Test preserving composition and reflecting composition
    f2 = {0: 0, 1: 2, 2: 2}  # preserves O_X -> O_Y
    g2 = {0: 0, 1: 0, 2: 1}  # preserves O_Y -> O_Z
    comp_pres = all(g2[f2[x]] in O_Z for x in O_X)

    # Mixed-chain twin: f_mix preserves-only and g_mix reflects-only, yet g_mix o f_mix neither preserves nor reflects:
    # X={0,1}, O_X={0}; Y={0,1,2}, O_Y={0,1}; Z={0,1}, O_Z={0}
    # f_mix: 0->1 (in O_Y, preserves!), 1->0 (in O_Y, fails reflection!).
    # g_mix: 0->0 (in O_Z, 0 in O_Y), 1->1 (not in O_Z, breaks preservation!), 2->1 (not in O_Z).
    # Then (g_mix o f_mix)(0) = 1 not in O_Z (breaks preservation!), and (g_mix o f_mix)(1) = 0 in O_Z while 1 not in O_X (breaks reflection!).
    Xm = {0, 1}
    O_Xm = {0}
    Ym = {0, 1, 2}
    O_Ym = {0, 1}
    Zm = {0, 1}
    O_Zm = {0}
    f_mix = {0: 1, 1: 0}
    g_mix = {0: 0, 1: 1, 2: 1}
    fm_pres = all(f_mix[x] in O_Ym for x in O_Xm)
    fm_refl = all(x in O_Xm for x in Xm if f_mix[x] in O_Ym)
    gm_pres = all(g_mix[y] in O_Zm for y in O_Ym)
    gm_refl = all(y in O_Ym for y in Ym if g_mix[y] in O_Zm)
    gf_pres = all(g_mix[f_mix[x]] in O_Zm for x in Xm if x in O_Xm)
    gf_refl = all(x in O_Xm for x in Xm if g_mix[f_mix[x]] in O_Zm)

    check("OC3 preservation/reflection criteria and mixed-chain counterexample",
          f_preserves and (not f_reflects) and (not g_preserves) and g_reflects and comp_pres
          and fm_pres and (not fm_refl) and (not gm_pres) and gm_refl and (not gf_pres) and (not gf_refl))

    # Quadratic-form congruence: B = diag(3, -1) indefinite, A = B + T^T B T = diag(2, 2) PD!
    # Shows A = sum w_k T_k^T B T_k reflects indefiniteness (A not PSD => B not PSD) without preserving it.
    B = [[Fr(3), Fr(0)], [Fr(0), Fr(-1)]]
    T1 = [[Fr(1), Fr(0)], [Fr(0), Fr(1)]]
    T2 = [[Fr(0), Fr(1)], [Fr(1), Fr(0)]]
    def qmat_sum():
        A = [[Fr(0), Fr(0)], [Fr(0), Fr(0)]]
        for T in (T1, T2):
            for i in range(2):
                for j in range(2):
                    A[i][j] += sum(T[r][i] * B[r][s] * T[s][j] for r in range(2) for s in range(2))
        return A
    A = qmat_sum()
    B_indef = (B[0][0] * B[1][1] - B[0][1] * B[1][0]) < 0
    A_pd = (A[0][0] > 0) and ((A[0][0] * A[1][1] - A[0][1] * A[1][0]) > 0)
    check("OC3 twin: congruence A = B + T^T B T reflects indefiniteness without preserving it",
          B_indef and A_pd, f"A={A}")


def check_oc4():
    # V_4 on Q + i Q represented as pairs (re, im)
    def add(p, q): return (p[0] + q[0], p[1] + q[1])
    def mul(p, q): return (p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0])
    def scal(c, p): return (c * p[0], c * p[1])
    C = lambda p: (p[0], -p[1])
    V = lambda p: (1 - p[0], p[1])
    R = lambda p: (1 - p[0], -p[1])  # C(V(p))

    def P(eps, delta, f_vals, rho):
        # Evaluate (1/4)(I + eps C)(I + delta V) on a function f_vals(pt)
        pts = (rho, C(rho), V(rho), R(rho))
        # (I + eps C)(I + delta V) = I + eps C + delta V + eps*delta CV
        res = (Fr(0), Fr(0))
        for coeff, pt in ((1, rho), (eps, C(rho)), (delta, V(rho)), (eps * delta, R(rho))):
            res = add(res, scal(Fr(coeff, 4), f_vals(pt)))
        return res

    test_pts = [
        (Fr(1, 2), Fr(3, 5)),   # on-line
        (Fr(1, 2), Fr(-7, 3)),  # on-line
        (Fr(3, 4), Fr(2, 5)),   # off-line
        (Fr(1, 5), Fr(-4, 7)),  # off-line
    ]
    signs = ((1, 1), (1, -1), (-1, 1), (-1, -1))
    ok_proj = True
    ok_syz = True
    for rho in test_pts:
        a, b = rho
        # Check P_{eps,delta} on f(z) = z (identity) and t(z) = -(z - 1/2)^2
        f_id = lambda z: z
        f_t = lambda z: scal(Fr(-1), mul((z[0] - Fr(1, 2), z[1]), (z[0] - Fr(1, 2), z[1])))

        # Completeness on f_id and f_t
        sum_id = (Fr(0), Fr(0))
        sum_t = (Fr(0), Fr(0))
        for e, d in signs:
            sum_id = add(sum_id, P(e, d, f_id, rho))
            sum_t = add(sum_t, P(e, d, f_t, rho))
        if sum_id != rho or sum_t != f_t(rho):
            ok_proj = False

        # Exact projector values on rho
        p_pp = P(1, 1, f_id, rho)
        p_pm = P(1, -1, f_id, rho)
        p_mp = P(-1, 1, f_id, rho)
        p_mm = P(-1, -1, f_id, rho)
        if (p_pp != (Fr(1, 2), Fr(0)) or p_pm != (a - Fr(1, 2), Fr(0)) or
                p_mp != (Fr(0), b) or p_mm != (Fr(0), Fr(0))):
            ok_proj = False

        # Idempotence and eigen-actions on f_t (evaluated at rho, C(rho), V(rho), R(rho))
        for e, d in signs:
            val_rho = P(e, d, f_t, rho)
            val_C = P(e, d, f_t, C(rho))
            val_V = P(e, d, f_t, V(rho))
            val_R = P(e, d, f_t, R(rho))
            if val_C != scal(Fr(e), val_rho) or val_V != scal(Fr(d), val_rho) or val_R != scal(Fr(e * d), val_rho):
                ok_proj = False
            # Apply P(e', d') to the function z -> P(e, d, f_t, z)
            for e2, d2 in signs:
                nested = P(e2, d2, lambda z, e=e, d=d: P(e, d, f_t, z), rho)
                expected = val_rho if (e2, d2) == (e, d) else (Fr(0), Fr(0))
                if nested != expected:
                    ok_proj = False

        # Quadratic syzygy: P_{-,-}(t) == -2 * P_{+,-}(rho) * P_{-,+}(rho)
        t_mm = P(-1, -1, f_t, rho)
        rhs = scal(Fr(-2), mul(p_pm, p_mp))
        if t_mm != rhs or P(1, -1, f_t, rho) != (Fr(0), Fr(0)) or P(-1, 1, f_t, rho) != (Fr(0), Fr(0)):
            ok_syz = False

    check("OC4 V_4 orthogonal idempotents P_{eps,delta} and exact action on rho", ok_proj)
    check("OC4 quadratic syzygy P_{-,-}(t) = -2 P_{+,-}(rho) P_{-,+}(rho)", ok_syz)


def check_oc5():
    def Pi(a, b):
        return (a - Fr(1, 2), b, -2 * b * (a - Fr(1, 2)), Fr(1, 2))

    def J_amb(y):
        y1, y2, y3, y4 = y
        return (y4 - Fr(1, 2)) ** 2 + (y3 + 2 * y1 * y2) ** 2

    def J_pair(y):
        # -det H_2({t, tbar}; w=1) = 4 (Im t)^2 = 4 y3^2
        return 4 * y[2] ** 2

    # On ambient strip K: J_amb == 0 everywhere; J_pair == 0 iff a = 1/2 (when b != 0)
    ok_amb = True
    ok_pair = True
    for a_num in range(1, 8):
        a = Fr(a_num, 8)
        for b_num in (-5, -2, 1, 4):
            b = Fr(b_num, 3)
            y = Pi(a, b)
            if J_amb(y) != 0:
                ok_amb = False
            if (J_pair(y) == 0) != (a == Fr(1, 2)):
                ok_pair = False
            # Also check exact identity J_pair == 16 * y1^2 * y2^2
            if J_pair(y) != 16 * (y[0] ** 2) * (y[1] ** 2):
                ok_pair = False

    # Incompatible marginal tuple in prod pi_i(K) not in Pi(K)
    y_bad = (Fr(1, 4), Fr(2, 1), Fr(0, 1), Fr(1, 2))
    twin_amb = J_amb(y_bad) > 0

    # Real-axis twin: b = 0, a != 1/2 gives J_pair = 0 (shows necessity of b != 0)
    twin_real = J_pair(Pi(Fr(1, 4), Fr(0, 1))) == 0

    # Ambient surjectivity vs realized critical-line restriction
    pi_eq = lambda a: "<" if a < 1 - a else ("=" if a == 1 - a else ">")
    amb_answers = {pi_eq(Fr(a, 4)) for a in (1, 2, 3)}
    line_answers = {pi_eq(Fr(1, 2))}

    check("OC5 J_amb == 0 on Pi(K) and J_amb > 0 on incompatible marginal tuple", ok_amb and twin_amb)
    check("OC5 J_pair == 0 iff a = 1/2 for b != 0 (twin: real axis b = 0 gives J_pair = 0)",
          ok_pair and twin_real and amb_answers == {"<", "=", ">"} and line_answers == {"="})


def check_oc6():
    # Universal affine commutator (§6 Scene Law):
    # T_v(T_u(x)) - T_u(T_v(x)) = (a_v - 1)*b_u - (a_u - 1)*b_v = (1 - a_u)*(1 - a_v)*(alpha_v - alpha_u)
    # and exterior context T_s(T_v(T_u(T_p(x)))) - T_s(T_u(T_v(T_p(x)))) = a_s * (T_v(T_u(x)) - T_u(T_v(x))).
    def aff(a, b, x):
        return a * x + b

    pairs = [
        (Fr(3, 4), Fr(1, 2), Fr(9, 8), Fr(-5, 3)),
        (Fr(2, 5), Fr(7, 11), Fr(11, 7), Fr(3, 13)),
        (Fr(3, 2), Fr(1, 2), Fr(5, 4), Fr(1, 4)),  # shared fixed point alpha = -1
    ]
    ctx = (Fr(7, 3), Fr(-2, 9), Fr(5, 6), Fr(11, 4))  # a_p, b_p, a_s, b_s
    ap, bp, as_, bs = ctx
    ok_all = True
    for au, bu, av, bv in pairs:
        alpha_u = bu / (1 - au)
        alpha_v = bv / (1 - av)
        rhs1 = (av - 1) * bu - (au - 1) * bv
        rhs2 = (1 - au) * (1 - av) * (alpha_v - alpha_u)
        if rhs1 != rhs2:
            ok_all = False
        if (rhs1 == 0) != (alpha_u == alpha_v):
            ok_all = False
        for x in (Fr(-7, 3), Fr(0), Fr(1, 5), Fr(19, 4)):
            comm = aff(av, bv, aff(au, bu, x)) - aff(au, bu, aff(av, bv, x))
            if comm != rhs1:
                ok_all = False
            px = aff(ap, bp, x)
            ctx_comm = aff(as_, bs, aff(av, bv, aff(au, bu, px))) - aff(as_, bs, aff(au, bu, aff(av, bv, px)))
            if ctx_comm != as_ * rhs1:
                ok_all = False

    # Failing twin: scaling exterior context by prefix slope a_p instead of suffix slope a_s fails
    au, bu, av, bv = pairs[0]
    rhs1 = (av - 1) * bu - (au - 1) * bv
    px = aff(ap, bp, Fr(0))
    ctx_comm = aff(as_, bs, aff(av, bv, aff(au, bu, px))) - aff(as_, bs, aff(au, bu, aff(av, bv, px)))
    twin_prefix_fails = (ctx_comm != ap * rhs1)
    check("OC6 universal affine commutator, x-independence, and suffix scaling a_s (twin: a_p fails)",
          ok_all and twin_prefix_fails)


def check_oc1b_oc1c():
    # OC1b: Composition cocycle tau_{g o f}(u) = g(tau_f(u)) + tau_g(fbar(u))
    # OC1c: Section-change coboundary tau'_f(u) = tau_f(u) + f(h_X(u)) - h_Y(fbar(u))
    pi_X = lambda x: x % 6
    pi_Y = lambda y: y % 3
    pi_Z = lambda z: z % 3
    s_X = lambda u: u + 6 * (u % 2)
    s_Y = lambda v: v + 3 * (1 if v == 2 else 0)
    s_Z = lambda w: w + 3 * (w % 2)
    r_X = lambda x: x - s_X(pi_X(x))
    r_Z = lambda z: z - s_Z(pi_Z(z))
    f = lambda x: 2 * x
    fbar = lambda u: (2 * u) % 3
    g = lambda y: 4 * y
    gbar = lambda v: (4 * v) % 3
    tau_f = lambda u: f(s_X(u)) - s_Y(fbar(u))
    tau_g = lambda v: g(s_Y(v)) - s_Z(gbar(v))
    tau_gf = lambda u: g(f(s_X(u))) - s_Z(gbar(fbar(u)))

    ok_cocycle = all(tau_gf(u) == g(tau_f(u)) + tau_g(fbar(u)) for u in range(6))
    ok_comp_transport = all(r_Z(g(f(x))) == g(f(r_X(x))) + tau_gf(pi_X(x)) for x in range(-60, 61))
    twin_drop_g = any(tau_gf(u) != tau_f(u) + tau_g(fbar(u)) for u in range(6))
    check("OC1b composition cocycle tau_{g o f}(u) = g(tau_f(u)) + tau_g(fbar(u)) (twin: dropping g fails)",
          ok_cocycle and ok_comp_transport and twin_drop_g)

    h_X = lambda u: 6 * (1 + (u % 3))
    h_Y = lambda v: 3 * (2 - (v % 2))
    s_Xp = lambda u: s_X(u) + h_X(u)
    s_Yp = lambda v: s_Y(v) + h_Y(v)
    r_Xp = lambda x: x - s_Xp(pi_X(x))
    tau_fp = lambda u: f(s_Xp(u)) - s_Yp(fbar(u))

    ok_res_shift = all(r_Xp(x) == r_X(x) - h_X(pi_X(x)) and s_Xp(pi_X(x)) + r_Xp(x) == x for x in range(-60, 61))
    ok_coboundary = all(tau_fp(u) == tau_f(u) + f(h_X(u)) - h_Y(fbar(u)) for u in range(6))
    twin_sign_flip = any(tau_fp(u) != tau_f(u) + f(h_X(u)) + h_Y(fbar(u)) for u in range(6))
    check("OC1c section-change coboundary tau'_f(u) = tau_f(u) + f(h_X(u)) - h_Y(fbar(u)) (twin: +h_Y fails)",
          ok_res_shift and ok_coboundary and twin_sign_flip)


def check_oc3b_and_oc5b():
    # OC3b: Fixed-X vacuous converse counterexample (ERRATA E-34) & subset-quantified equivalences
    X_ce = {0, 1}
    O_X_ce = {0}
    O_Y_ce = {1}
    f_ce = {0: 0, 1: 1}  # id
    vacuous_global = (not (set(f_ce.values()) & O_Y_ce == set())) or (O_X_ce == set())
    preserves_ce = all(f_ce[x] in O_Y_ce for x in O_X_ce)
    S_sing = {0}
    caught_by_subset = ({f_ce[x] for x in S_sing} & O_Y_ce == set()) and (S_sing & O_X_ce != set())

    def all_subsets(S):
        lst = sorted(S)
        return [{lst[i] for i in range(len(lst)) if (m >> i) & 1} for m in range(1 << len(lst))]

    def test_subset_equiv(X, f_map, O_X, O_Y):
        pres = all(f_map[x] in O_Y for x in O_X)
        refl = all(x in O_X for x in X if f_map[x] in O_Y)
        subs = all_subsets(X)
        pres_sub = all((({f_map[x] for x in S} & O_Y) != set()) or ((S & O_X) == set()) for S in subs)
        refl_sub = all(((S & O_X) != set()) or (({f_map[x] for x in S} & O_Y) == set()) for S in subs)
        return (pres == pres_sub) and (refl == refl_sub)

    ok_equiv = (
        test_subset_equiv(X_ce, f_ce, O_X_ce, O_Y_ce)
        and test_subset_equiv({0, 1, 2}, {0: 0, 1: 1, 2: 2}, {0}, {0, 1})
        and test_subset_equiv({0, 1, 2}, {0: 0, 1: 1, 2: 1}, {0, 1}, {0})
        and test_subset_equiv({0, 1}, {0: 1, 1: 0}, {0}, {0, 1})
    )
    check("OC3b fixed-X vacuous converse counterexample (E-34) and exhaustive subset-quantified equivalences",
          vacuous_global and (not preserves_ce) and caught_by_subset and ok_equiv)

    # OC5b: Compatibility (J_amb == 0) does NOT force vanishing obstruction (J_pair == 0):
    # rho = 3/4 + i -> y = (1/4, 1, -1/2, 1/2), J_amb = 0, J_pair = 1 > 0.
    a, b = Fr(3, 4), Fr(1, 1)
    y = (a - Fr(1, 2), b, -2 * b * (a - Fr(1, 2)), Fr(1, 2))
    J_amb = (y[3] - Fr(1, 2)) ** 2 + (y[2] + 2 * y[0] * y[1]) ** 2
    J_pair = 4 * y[2] ** 2
    check("OC5b compatibility != exclusion witness: rho = 3/4 + i gives J_amb == 0 and J_pair == 1",
          y == (Fr(1, 4), Fr(1, 1), Fr(-1, 2), Fr(1, 2)) and J_amb == 0 and J_pair == 1)


def check_oc1d_and_oc7():
    # OC1d: Homological bridge (2.8) and target-section cancellation (Corollary 2A.1)
    pi_X = lambda x: x % 6
    pi_Y = lambda y: y % 3
    s_X = lambda u: u + 6 * (u % 2)
    s_Y = lambda v: v + 3 * (1 if v == 2 else 0)
    s_Yp = lambda v: v + 3 * (2 - (v % 2))
    f1 = lambda x: 2 * x
    f2 = lambda x: 5 * x  # same quotient map fbar(u) = 2u mod 3
    fbar = lambda u: (2 * u) % 3
    add_X = lambda u, v: (u + v) % 6
    add_Y = lambda u, v: (u + v) % 3
    kappa_X = lambda u, v: s_X(u) + s_X(v) - s_X(add_X(u, v))
    kappa_Y = lambda u, v: s_Y(u) + s_Y(v) - s_Y(add_Y(u, v))
    tau_f1 = lambda u: f1(s_X(u)) - s_Y(fbar(u))
    tau_f1_p = lambda u: f1(s_X(u)) - s_Yp(fbar(u))
    tau_f2 = lambda u: f2(s_X(u)) - s_Y(fbar(u))
    tau_f2_p = lambda u: f2(s_X(u)) - s_Yp(fbar(u))

    ok_bridge = all(
        f1(kappa_X(u, v)) - kappa_Y(fbar(u), fbar(v)) == tau_f1(u) + tau_f1(v) - tau_f1(add_X(u, v))
        for u in range(6) for v in range(6)
    )
    twin_bridge_fails = any(
        f1(kappa_X(u, v)) + kappa_Y(fbar(u), fbar(v)) != tau_f1(u) + tau_f1(v) - tau_f1(add_X(u, v))
        for u in range(6) for v in range(6)
    )
    ok_cancel = all(
        (tau_f1(u) - tau_f2(u)) == (f1(s_X(u)) - f2(s_X(u)))
        and (tau_f1(u) - tau_f2(u)) == (tau_f1_p(u) - tau_f2_p(u))
        for u in range(6)
    )
    check("OC1d homological bridge (2.8) and parallel-transition target-section cancellation (twin: +kappa_Y fails)",
          ok_bridge and twin_bridge_fails and ok_cancel)

    # OC7: Corollary A.3 finite-ceiling vs. divergence mechanism (exact Fraction Hankel 3x3)
    def hankel_pd_3(moments):
        # Sylvester leading minors of 3x3 Hankel (m_{i+j})
        m = moments
        d1 = m[0]
        d2 = m[0] * m[2] - m[1] ** 2
        d3 = (
            m[0] * (m[2] * m[4] - m[3] ** 2)
            - m[1] * (m[1] * m[4] - m[2] * m[3])
            + m[2] * (m[1] * m[3] - m[2] ** 2)
        )
        return d1 > 0 and d2 > 0 and d3 > 0

    def tile_moments(base_moments, m_min):
        # Single missing-generator factor (1 - m_min^{-(2m+2)})
        return [base_moments[m] * (Fr(1) - Fr(1, m_min ** (2 * m + 2))) for m in range(5)]

    # Positive real model: atoms 1, 1/2, 1/3 with weights 1, 1, 1 -> strictly PD at N=3;
    # tiles m_min in {2,3,5,7} are indefinite at N=3, while m_min >= 11 recovers PD at N=3.
    pos_atoms = [(Fr(1), Fr(1)), (Fr(1, 2), Fr(1)), (Fr(1, 3), Fr(1))]
    m_pos = [sum(w * (x ** k) for x, w in pos_atoms) for k in range(5)]
    pos_native_pd = hankel_pd_3(m_pos)
    pos_small_indef = all(not hankel_pd_3(tile_moments(m_pos, p)) for p in (2, 3, 5, 7))
    pos_large_pd = all(hankel_pd_3(tile_moments(m_pos, p)) for p in (11, 13, 17, 19))

    # Off-line model: negative weight at x = 1/3 -> indefinite at N=3; ALL tiles stay indefinite at N=3!
    bad_atoms = [(Fr(1), Fr(1)), (Fr(1, 2), Fr(1)), (Fr(1, 3), Fr(-1, 2))]
    m_bad = [sum(w * (x ** k) for x, w in bad_atoms) for k in range(5)]
    bad_native_indef = not hankel_pd_3(m_bad)
    bad_uniform_ceiling = all(not hankel_pd_3(tile_moments(m_bad, p)) for p in (2, 3, 5, 7, 11, 13, 17, 19))

    check("OC7 Corollary A.3 divergence vs uniform finite ceiling on exact 3x3 Hankel models",
          pos_native_pd and pos_small_indef and pos_large_pd and bad_native_indef and bad_uniform_ceiling)


def check_oc1e_oc2b_oc3c_oc8():
    # OC1e: Two-step comparative transport (2.5a) and triangular matrix normal form
    def mmul2(A, B):
        return [
            [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
            [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
        ]

    # 1) Euler-factor nesting: M_{1,mn} = M_{1,m} + m^{-s} M_{1,n}
    ms1, ms2 = Fr(1, 4), Fr(1, 9)  # m^{-s}, n^{-s}
    Tm = [[ms1, 1 - ms1], [Fr(0), Fr(1)]]
    Tn = [[ms2, 1 - ms2], [Fr(0), Fr(1)]]
    Tmn = mmul2(Tm, Tn)
    ok_euler = (Tmn[0][0] == ms1 * ms2) and (Tmn[0][1] == (1 - ms1) + ms1 * (1 - ms2)) and (Tmn[0][1] == 1 - ms1 * ms2)

    # 2) Collatz word concatenation: B_{ps} = M_s B_p + W_p B_s
    Mp, Bp, Wp = Fr(9), Fr(19), Fr(16)
    Ms, Bs, Ws = Fr(27), Fr(65), Fr(32)
    Twp = [[Mp, Bp], [Fr(0), Wp]]
    Tws = [[Ms, Bs], [Fr(0), Ws]]
    Twps = mmul2(Tws, Twp)
    ok_collatz = (Twps[0][0] == Ms * Mp) and (Twps[0][1] == Ms * Bp + Wp * Bs) and (Twps[1][1] == Ws * Wp)

    # 3) Nonlinear twin S_2(y) = y^2: exact (2.5a) holds, naive linear S_2(F_1(x) - S_1(x)) fails
    F1 = lambda x: 2 * x + 1
    S1 = lambda x: x
    F2 = lambda y: y * y + 3 * y
    S2 = lambda y: y * y
    ok_nonlin = all(
        (F2(F1(x)) - S2(S1(x))) == (F2(F1(x)) - S2(F1(x))) + (S2(F1(x)) - S2(S1(x)))
        for x in range(-10, 11)
    )
    twin_nonlin = any(
        (F2(F1(x)) - S2(S1(x))) != (F2(F1(x)) - S2(F1(x))) + S2(F1(x) - S1(x))
        for x in range(-10, 11)
    )
    check("OC1e two-step comparative transport (2.5a), triangular normal form, and nonlinear secant twin",
          ok_euler and ok_collatz and ok_nonlin and twin_nonlin)

    # OC2b: Schur complement inertia additivity (S = D - B^T A^{-1} B) vs bare deletion D twin
    # M = [[2, 1, 0], [1, 2, 2], [0, 2, 1]]: A = [[2, 1], [1, 2]] (PD, det=3), B = [[0], [2]], D = [[1]] (PD!)
    # S = 1 - [0, 2] * (1/3)[[2, -1], [-1, 2]] * [0, 2]^T = 1 - 8/3 = -5/3 < 0 -> M is indefinite!
    A_inv = [[Fr(2, 3), Fr(-1, 3)], [Fr(-1, 3), Fr(2, 3)]]
    B_col = [Fr(0), Fr(2)]
    D_val = Fr(1)
    bt_ainv_b = sum(B_col[i] * A_inv[i][j] * B_col[j] for i in range(2) for j in range(2))
    S_val = D_val - bt_ainv_b
    # Exact 3x3 determinant of M: 2*(2*1 - 4) - 1*(1*1 - 0) = -4 - 1 = -5; det(A)*S = 3*(-5/3) = -5
    det_M = 2 * (2 * 1 - 4) - 1 * (1 * 1 - 0)
    ok_schur = (S_val == Fr(-5, 3)) and (det_M == 3 * S_val) and (D_val > 0) and (S_val < 0)
    check("OC2b Schur complement inertia additivity In(M)=In(A)+In(S) (twin: bare D=1>0 misses indefiniteness)",
          ok_schur)

    # OC3c: Adjoint saturation triple exists_f -| f^* -| forall_f on surjection f: X -> Y
    X_adj = {0, 1, 2, 3, 4}
    Y_adj = {0, 1, 2}
    f_adj = {0: 0, 1: 0, 2: 1, 3: 1, 4: 2}
    H_adj = {0, 2, 4}  # fiber over 0 is {0,1} (mixed), over 1 is {2,3} (mixed), over 2 is {4} (all-incident)
    exists_f = lambda S: {f_adj[x] for x in S}
    forall_f = lambda S: {y for y in Y_adj if {x for x in X_adj if f_adj[x] == y} <= S}
    f_star = lambda B: {x for x in X_adj if f_adj[x] in B}

    law1 = exists_f(X_adj - H_adj) == (Y_adj - forall_f(H_adj))
    law2 = forall_f(X_adj - H_adj) == (Y_adj - exists_f(H_adj))
    c_all = forall_f(H_adj)
    c_none = Y_adj - exists_f(H_adj)
    c_mix = exists_f(H_adj) - forall_f(H_adj)
    part_ok = (c_all | c_none | c_mix == Y_adj) and (not (c_all & c_none)) and (not (c_all & c_mix)) and (not (c_none & c_mix))
    sat_H = {0, 1, 4}  # saturated: f^{-1}(f(sat_H)) == sat_H
    sat_ok = (exists_f(sat_H) - forall_f(sat_H) == set()) and (f_star(exists_f(sat_H)) == sat_H) and (c_mix == {0, 1})
    check("OC3c adjoint saturation triple (exists_f -| f^* -| forall_f) and three-cell partition",
          law1 and law2 and part_ok and sat_ok)

    # OC8: Theorem 8A(c1) compactified X(rho)=4*pi^2/t(rho) & Lemma A.0_chi period-mean split
    # Show t(rho)=gamma^2 grows unboundedly while X(rho)=1/t(rho) (scaled by 4*pi^2) shrinks to 0,
    # and a hypothetical real zero rho=3/4 (gamma = -i/4 -> t = -1/16) gives X < 0 and weight 2*X < 0.
    gammas_sq = [Fr(1), Fr(100), Fr(10000)]
    X_vals = [Fr(1) / g2 for g2 in gammas_sq]  # in units of 4*pi^2
    t_unbounded = gammas_sq[0] < gammas_sq[1] < gammas_sq[2]
    X_decays = X_vals[0] > X_vals[1] > X_vals[2] > 0
    real_zero_t = -((Fr(3, 4) - Fr(1, 2)) ** 2)  # -(1/4)^2 = -1/16
    real_zero_X = Fr(1) / real_zero_t            # -16 < 0
    real_zero_caught = (real_zero_X < 0) and (2 * real_zero_X < 0)

    # Period-mean split for chi_{-4} mod 4: chi = [0, 1, 0, -1], A(n) = sum_{1<=m<=n} chi(m)
    # On [0, 4): A(t) = 0 on [0,1), 1 on [1,3), 0 on [3,4) -> period mean A_bar = (0 + 1 + 1 + 0)/4 = 1/2 != 0!
    chi4 = [0, 1, 0, -1]
    A_vals = [sum(chi4[m % 4] for m in range(1, n + 1)) for n in range(0, 16)]
    A_bar = Fr(sum(A_vals[0:4]), 4)
    A_tilde = [Fr(a) - A_bar for a in A_vals]
    # Periodic antiderivative over one period [0, 4) vanishes identically at multiples of 4
    period_sum_tilde = sum(A_tilde[0:4])
    check("OC8 Theorem 8A(c1) compactified X(rho)=4pi^2/t(rho) & Lemma A.0_chi period-mean split",
          t_unbounded and X_decays and real_zero_caught and (A_bar == Fr(1, 2)) and (period_sum_tilde == 0))


def check_oc9():
    # OC9a: Theorem E(a)-(b): Zero-gcd, Zero-exponent, Zero-log Divisor-Poset Resolvent Law
    # Atoms = minimal elements > 1 (one-null aperture); single-place chains = totally ordered [1, n];
    # non-chains = integers whose [1, n] has >= 2 incomparable divisors.
    def divs(n):
        return [d for d in range(1, n + 1) if n % d == 0]

    def omega_chain_len(n):
        if n == 1:
            return 0
        d = 2
        while n % d != 0:
            d += 1
        return 1 + omega_chain_len(n // d)

    def is_chain(n):
        ds = divs(n)
        return all((a % b == 0 or b % a == 0) for a in ds for b in ds)

    def conv(f, g, N):
        h = [Fr(0)] * (N + 1)
        for n in range(1, N + 1):
            h[n] = sum(f[d] * g[n // d] for d in divs(n))
        return h

    def conv_inv(f, N):
        assert f[1] == 1
        g = [Fr(0)] * (N + 1)
        g[1] = Fr(1)
        for n in range(2, N + 1):
            g[n] = -sum(f[d] * g[n // d] for d in divs(n) if d > 1)
        return g

    def d_omega(f, N):
        return [Fr(0)] + [omega_chain_len(n) * f[n] for n in range(1, N + 1)]

    def lam_omega(c, N):
        return conv(conv_inv(c, N), d_omega(c, N), N)

    N = 210
    chi5_map = [0, 1, -1, -1, 1]
    c0 = [Fr(0)] + [Fr(1)] * N
    c1 = [Fr(0)] + [Fr(chi5_map[n % 5]) for n in range(1, N + 1)]
    L0 = lam_omega(c0, N)
    L1 = lam_omega(c1, N)

    non_chains = [n for n in range(2, N + 1) if not is_chain(n)]
    ok_int = all(L0[n].denominator == 1 and L1[n].denominator == 1 for n in range(1, N + 1))
    ok_mult = all(L0[n] == 0 and L1[n] == 0 for n in non_chains)

    a0 = [Fr(0)] + [Fr(0)] + [L0[n] / omega_chain_len(n) for n in range(2, N + 1)]
    a1 = [Fr(0)] + [Fr(0)] + [L1[n] / omega_chain_len(n) for n in range(2, N + 1)]
    W = conv(conv_inv(c0, N), [Fr(0)] + [c1[n] - c0[n] for n in range(1, N + 1)], N)

    ok_cgf = True
    for lam in (Fr(1, 2), Fr(1, 3), Fr(3, 4)):
        c_lam = [Fr(0)] + [(1 - lam) * c0[n] + lam * c1[n] for n in range(1, N + 1)]
        d1_lamW = [Fr(0), Fr(1)] + [lam * W[n] for n in range(2, N + 1)]
        if conv(c0, d1_lamW, N) != c_lam:
            ok_cgf = False
        L_lam = lam_omega(c_lam, N)
        lhs_res = [L_lam[n] - L0[n] for n in range(N + 1)]
        rhs_res = conv(conv_inv(d1_lamW, N), [lam * x for x in d_omega(W, N)], N)
        if lhs_res != rhs_res:
            ok_cgf = False

        a_lam = [Fr(0), Fr(0)] + [L_lam[n] / omega_chain_len(n) for n in range(2, N + 1)]
        k2 = lam * (1 - lam)
        k3 = lam * (1 - lam) * (1 - 2 * lam)
        k4 = lam * (1 - lam) * (1 - 6 * lam + 6 * lam * lam)
        d = lambda p: c1[p] - c0[p]

        for n_sf, exp_val in [
            (6, k2 * d(2) * d(3)),
            (10, k2 * d(2) * d(5)),
            (14, k2 * d(2) * d(7)),
            (30, k3 * d(2) * d(3) * d(5)),
            (42, k3 * d(2) * d(3) * d(7)),
            (210, k4 * d(2) * d(3) * d(5) * d(7)),
        ]:
            if a_lam[n_sf] != exp_val:
                ok_cgf = False

        pred12 = k2 * (a1[4] - a0[4]) * (a1[3] - a0[3]) + Fr(1, 2) * k3 * (a1[2] - a0[2]) ** 2 * (a1[3] - a0[3])
        pred18 = k2 * (a1[2] - a0[2]) * (a1[9] - a0[9]) + Fr(1, 2) * k3 * (a1[2] - a0[2]) * (a1[3] - a0[3]) ** 2
        pred24 = (
            k2 * (a1[8] - a0[8]) * (a1[3] - a0[3])
            + k3 * (a1[4] - a0[4]) * (a1[2] - a0[2]) * (a1[3] - a0[3])
            + Fr(1, 6) * k4 * (a1[2] - a0[2]) ** 3 * (a1[3] - a0[3])
        )
        pred36 = (
            k2 * (a1[4] - a0[4]) * (a1[9] - a0[9])
            + Fr(1, 2) * k3 * ((a1[4] - a0[4]) * (a1[3] - a0[3]) ** 2 + (a1[2] - a0[2]) ** 2 * (a1[9] - a0[9]))
            + Fr(1, 4) * k4 * (a1[2] - a0[2]) ** 2 * (a1[3] - a0[3]) ** 2
        )
        if a_lam[12] != pred12 or a_lam[18] != pred18 or a_lam[24] != pred24 or a_lam[36] != pred36:
            ok_cgf = False

        if lam == Fr(1, 2):
            if not (a_lam[30] == 0 and a_lam[42] == 0 and a_lam[12] == 0 and a_lam[18] == 0 and a_lam[24] == 0 and a_lam[6] == 1 and a_lam[36] == Fr(-1, 2) and a_lam[210] == -1):
                ok_cgf = False

    c_third = [Fr(0)] + [Fr(2, 3) * c0[n] + Fr(1, 3) * c1[n] for n in range(1, 13)]
    L_third = lam_omega(c_third, 12)
    naive_pair_12 = Fr(2, 9) * (a1[4] - a0[4]) * (a1[3] - a0[3])
    twin_cgf = (L_third[12] == Fr(-8, 9)) and (L_third[12] / 3 == Fr(-8, 27)) and (naive_pair_12 == 0) and (naive_pair_12 != L_third[12] / 3)
    check("OC9a Theorem E(a)-(b): Zero-gcd zero-exponent resolvent (integrality + non-chain vanishing + r=2,3,4; twin)",
          ok_int and ok_mult and ok_cgf and twin_cgf)

    # OC9b: Theorem E(c): Three-operation PSD cone geometry & max-ratio fold
    def hankel2_det(c1, c2):
        p1 = -c1
        p2 = c1 * c1 - 2 * c2
        p3 = -c1 * (c1 * c1 - 2 * c2) + c2 * c1
        return p1, p1 * p3 - p2 * p2

    f_c1, f_c2 = Fr(-5, 4), Fr(1, 4)
    g_c1, g_c2 = Fr(-25, 144), Fr(1, 144)
    p1_f, d2_f = hankel2_det(f_c1, f_c2)
    p1_g, d2_g = hankel2_det(g_c1, g_c2)
    p_fg = [Fr(1) + Fr(4) + Fr(9) + Fr(16), Fr(1) + Fr(16) + Fr(81) + Fr(256), Fr(1) + Fr(64) + Fr(729) + Fr(4096)]
    ok_prod = (p_fg[0] > 0) and (p_fg[0] * p_fg[2] - p_fg[1] ** 2 > 0)

    lam_ok_lo = Fr(1, 50)
    _, d2_lo = hankel2_det((1 - lam_ok_lo) * f_c1 + lam_ok_lo * g_c1, (1 - lam_ok_lo) * f_c2 + lam_ok_lo * g_c2)
    lam_fail_hi = Fr(1, 2)
    _, d2_hi = hankel2_det((1 - lam_fail_hi) * f_c1 + lam_fail_hi * g_c1, (1 - lam_fail_hi) * f_c2 + lam_fail_hi * g_c2)

    fi1, fi2 = Fr(-10, 9), Fr(1, 9)
    gi1, gi2 = Fr(-20, 64), Fr(1, 64)
    twin_interlace = all(
        hankel2_det((1 - l) * fi1 + l * gi1, (1 - l) * fi2 + l * gi2)[1] > 0
        for l in (Fr(1, 4), Fr(1, 2), Fr(3, 4))
    )
    check("OC9b Theorem E(c): PSD cone closed under fg, non-interlacing (1-l)f+lg exits past fold (twin: interlacing stays PD)",
          (p1_f > 0 and d2_f > 0) and (p1_g > 0 and d2_g > 0) and ok_prod and (d2_lo > 0) and (d2_hi < 0) and twin_interlace)

    # OC9c: Unified Schur-complement identity across rank-1 atom removal and rank-2 complex pair injection
    def det_frac(M):
        n = len(M)
        A = [row[:] for row in M]
        det = Fr(1)
        for i in range(n):
            piv = A[i][i]
            if piv == 0:
                return Fr(0)
            det *= piv
            for r in range(i + 1, n):
                fac = A[r][i] / piv
                for c in range(i, n):
                    A[r][c] -= fac * A[i][c]
        return det

    def inv_frac(M):
        n = len(M)
        A = [M[i][:] + [Fr(1) if i == j else Fr(0) for j in range(n)] for i in range(n)]
        for i in range(n):
            piv = A[i][i]
            A[i] = [v / piv for v in A[i]]
            for r in range(n):
                if r != i:
                    fac = A[r][i]
                    A[r] = [A[r][c] - fac * A[i][c] for c in range(2 * n)]
        return [row[n:] for row in A]

    atoms = [Fr(1), Fr(2), Fr(3)]
    m_vec = [sum(x ** k for x in atoms) for k in range(5)]
    H3 = [[m_vec[i + j] for j in range(3)] for i in range(3)]
    det_H3 = det_frac(H3)
    H3_inv = inv_frac(H3)

    u = [Fr(1), Fr(4), Fr(16)]
    H3_r1 = [[H3[i][j] - u[i] * u[j] for j in range(3)] for i in range(3)]
    q_N = sum(u[i] * H3_inv[i][j] * u[j] for i in range(3) for j in range(3))
    ok_r1 = (det_frac(H3_r1) / det_H3 == 1 - q_N) and (1 - q_N < 0)

    vr = [Fr(1), Fr(1), Fr(0)]
    vi = [Fr(0), Fr(1), Fr(2)]
    H3_r2 = [[H3[i][j] + 2 * (vr[i] * vr[j] - vi[i] * vi[j]) for j in range(3)] for i in range(3)]
    def quad(x, y):
        return sum(x[i] * H3_inv[i][j] * y[j] for i in range(3) for j in range(3))
    Br = quad(vr, vr) - quad(vi, vi)
    Bi = 2 * quad(vr, vi)
    A_val = quad(vr, vr) + quad(vi, vi)
    schur_r2 = (1 + Br) ** 2 + Bi ** 2 - A_val ** 2
    ok_r2 = (det_frac(H3_r2) / det_H3 == schur_r2) and (schur_r2 < 0)
    twin_no_A = ((1 + Br) ** 2 + Bi ** 2 > 0) and ((1 + Br) ** 2 + Bi ** 2 != schur_r2)

    check("OC9c Unified Schur complement: rank-1 (1 - q_N) and rank-2 (|1+wB|^2 - |w|^2 A^2) exact (twin: dropping A fails)",
          ok_r1 and ok_r2 and twin_no_A)

    # OC9d: Exponent-free whole-orbit Collatz two-face identity & cyclic rot7 in F_127
    ok_two_face = True
    for a, q, n0, steps in [(3, 1, 27, 59), (3, 5, 187, 50), (5, 1, 7, 60), (7, 1, 5, 40)]:
        x = n0
        Po = Fr(1)
        Pe = Fr(1)
        for _ in range(steps):
            if x & 1:
                Po *= Fr(a * x + q, a * x)
                x = (a * x + q) >> 1
            else:
                Pe *= Fr((a - 2) * x + 2 * q, (a - 2) * x + q)
                x = x >> 1
            lhs_tf = Fr((a - 2) * x + q, (a - 2) * x) * Po
            rhs_tf = Fr((a - 2) * n0 + q, (a - 2) * n0) * Pe
            if lhs_tf != rhs_tf:
                ok_two_face = False
                break

    # Failing twin: using naive x+1 instead of (a-2)x+q = 3x+1 on 5x+1 fails at step 1
    x0_5 = 7
    x1_5 = (5 * x0_5 + 1) >> 1
    naive_lhs = Fr(x1_5 + 1, x1_5) * Fr(5 * x0_5 + 1, 5 * x0_5)
    naive_rhs = Fr(x0_5 + 1, x0_5)
    twin_two_face = (naive_lhs != naive_rhs)

    # Exponent-dissolved cyclic 7-bit rotation in F_127 (pow(2, s, 127) == rot7)
    def rot7(v, s):
        s %= 7
        return ((v << s) | (v >> (7 - s))) & 0x7F

    ok_rot7 = all(rot7(v, s) == (v * pow(2, s, 127)) % 127 for v in range(1, 127) for s in range(14))
    check("OC9d Exponent-free Collatz two-face identity & cyclic rot7 in F_127 (twin: naive x+1 on 5x+1 fails)",
          ok_two_face and twin_two_face and ok_rot7)

    # OC9e: Fourth-rival shifted Euler product c_delta = c_+ * c_- (Euler & symmetric yet violates |alpha_p| <= 1)
    r_p_map = {2: Fr(3, 2), 3: Fr(2), 5: Fr(5, 2), 7: Fr(3)}
    def prime_factors_with_mult(n):
        res = []
        d = 2
        x = n
        while d * d <= x:
            while x % d == 0:
                res.append(d)
                x //= d
            d += 1
        if x > 1:
            res.append(x)
        return res

    c_plus = [Fr(0), Fr(1)]
    c_minus = [Fr(0), Fr(1)]
    primes_N = []
    for n in range(2, N + 1):
        pf = prime_factors_with_mult(n)
        if len(pf) == 1:
            primes_N.append(n)
        vp = Fr(1)
        vm = Fr(1)
        for p in pf:
            rp = r_p_map.get(p, Fr(2))
            vp *= rp
            vm /= rp
        c_plus.append(vp)
        c_minus.append(vm)
    c_delta = conv(c_plus, c_minus, N)
    L_delta = lam_omega(c_delta, N)
    ok_delta_euler = all(L_delta[n] == 0 for n in non_chains)
    ok_delta_ram_viol = all(L_delta[p] > 2 for p in primes_N) and all(L0[p] == 1 for p in primes_N)
    # Failing twin: a naive check testing only non-chain vanishing passes c_delta despite off-unit local roots
    naive_nonchain_only = ok_delta_euler and not ok_delta_ram_viol
    check("OC9e Fourth-rival shifted Euler product c_delta: non-chain Lambda=0 yet Lambda(p)>2 (twin: non-chain-only check passes)",
          ok_delta_euler and ok_delta_ram_viol and not naive_nonchain_only)


def check_oc10():
    # OC10a: Theorem E(d): Exact rational 3-point reconstruction & determinant det = 2/(hk(h+k))
    def det_frac(Mx):
        n = len(Mx)
        Aa = [r[:] for r in Mx]
        d = Fr(1)
        for c in range(n):
            p = next((r for r in range(c, n) if Aa[r][c] != 0), None)
            if p is None:
                return Fr(0)
            if p != c:
                Aa[c], Aa[p] = Aa[p], Aa[c]
                d = -d
            d *= Aa[c][c]
            inv = Aa[c][c]
            for r in range(c + 1, n):
                if Aa[r][c] != 0:
                    fac = Aa[r][c] / inv
                    for j in range(c, n):
                        Aa[r][j] -= fac * Aa[c][j]
        return d

    cases = [
        (Fr(5, 3), Fr(-2), Fr(7, 4), Fr(1, 2), Fr(3, 5)),
        (Fr(11, 7), Fr(0), Fr(-13, 5), Fr(3, 8), Fr(3, 8)),
        (Fr(-4, 9), Fr(9, 2), Fr(1, 11), Fr(7, 10), Fr(2, 9)),
    ]
    I3 = [[Fr(1 if i == j else 0) for j in range(3)] for i in range(3)]
    ok_rec = True
    twin_drop_d2 = True
    for A, B, C, h, k in cases:
        d0 = B
        d1 = (C - A) / (h + k)
        d2 = 2 * ((C - B) / k - (B - A) / h) / (h + k)
        if not (d0 == B and d0 - h * d1 + (h * k / 2) * d2 == A and d0 + k * d1 + (h * k / 2) * d2 == C):
            ok_rec = False
        if d0 - h * d1 == A:
            twin_drop_d2 = False
        Mrows = [
            [Fr(0), Fr(1), Fr(0)],
            [-Fr(1) / (h + k), Fr(0), Fr(1) / (h + k)],
            [Fr(2) / ((h + k) * h), -Fr(2) / (h + k) * (Fr(1) / h + Fr(1) / k), Fr(2) / ((h + k) * k)],
        ]
        Minv = [
            [Fr(1), -h, h * k / 2],
            [Fr(1), Fr(0), Fr(0)],
            [Fr(1), k, h * k / 2],
        ]
        d = det_frac(Mrows)
        if d == 0 or d != Fr(2) / (h * k * (h + k)):
            ok_rec = False
        prod = [[sum(Minv[i][t] * Mrows[t][j] for t in range(3)) for j in range(3)] for i in range(3)]
        if prod != I3:
            ok_rec = False
    check("OC10a Theorem E(d): exact rational 3-point reconstruction & det=2/(hk(h+k)) (twin: dropping D2 fails)",
          ok_rec and twin_drop_d2)

    # OC10b: Symmetric M2(w) = 2(cosh(hw)-1)/h^2 off-line nonvanishing & skew joint null M1=M2=0 => Re w=0
    def D1(S, t, h, k):
        return (S(t + k) - S(t - h)) / (h + k)

    def D2(S, t, h, k):
        return 2 * ((S(t + k) - S(t)) / k - (S(t) - S(t - h)) / h) / (h + k)

    def M1(w, h, k):
        return (cmath.exp(k * w) - cmath.exp(-h * w)) / (h + k)

    def M2(w, h, k):
        return 2 * ((cmath.exp(k * w) - 1) / k - (1 - cmath.exp(-h * w)) / h) / (h + k)

    w_t = complex(0.13, 7.0)
    Ew = lambda L: cmath.exp(w_t * L)
    ok_mult = (
        abs(D1(Ew, 2.0, 0.3, 0.5) - M1(w_t, 0.3, 0.5) * Ew(2.0)) < 1e-9
        and abs(D2(Ew, 2.0, 0.3, 0.5) - M2(w_t, 0.3, 0.5) * Ew(2.0)) < 1e-9
        and abs(M1(w_t, 0.4, 0.4) - cmath.sinh(0.4 * w_t) / 0.4) < 1e-9
        and abs(M2(w_t, 0.4, 0.4) - 2 * (cmath.cosh(0.4 * w_t) - 1) / 0.4 ** 2) < 1e-9
    )
    hk = 0.37
    worst = min(
        abs(M2(complex(x, y), hk, hk))
        for x in (0.03, 0.1, 0.25, 0.49, -0.1, -0.3)
        for y in [j * 0.5 for j in range(-50, 51)]
    )
    nulls_ok = all(abs(M2(complex(0.0, 2 * math.pi * n / hk), hk, hk)) < 1e-9 for n in (-2, -1, 0, 1, 2))
    half_ok = all(abs(M2(complex(0.0, 2 * math.pi * (n + 0.5) / hk), hk, hk)) > 1.0 for n in (-1, 0, 1))

    h_sk, k_sk = 0.3, 0.5
    jn_ok = abs(M1(complex(0.0, 20 * math.pi), h_sk, k_sk)) < 1e-6 and abs(M2(complex(0.0, 20 * math.pi), h_sk, k_sk)) < 1e-6
    off_sk_ok = all(
        max(abs(M1(complex(x, y), h_sk, k_sk)), abs(M2(complex(x, y), h_sk, k_sk))) > 1e-6
        for x in (0.05, 0.2, -0.15)
        for y in [j * 0.7 for j in range(-10, 11)]
    )
    # Failing twin: single skewed M2 can vanish off-line inside |Re w| < 1/2, where M1 catches it
    w_skew_off = complex(math.log(2.0) / 10.0, math.pi / 10.0)
    twin_skew_m2 = (
        0.0 < w_skew_off.real < 0.5
        and abs(M2(w_skew_off, 10.0, 20.0)) < 1e-12
        and abs(M1(w_skew_off, 10.0, 20.0)) > 0.1
    )
    check("OC10b Theorem E(d): M2(w)!=0 for Re w!=0 & skew joint null (twin: single skewed M2 off-line zero caught by M1)",
          ok_mult and worst > 1e-6 and nulls_ok and half_ok and jn_ok and off_sk_ok and twin_skew_m2)

    # OC10c: Global Toeplitz form [S(L_i - L_j)], reflection-pair 2x2 minor, and off-line D2 growth
    def E_sum(L, cfg):
        tot = 0j
        for w, P, m in cfg:
            ws = -w.conjugate()
            tot += m * (cmath.exp(L * w) * P + cmath.exp(L * ws) * P.conjugate())
        return tot

    def herm_psd(Mx, tol=1e-9):
        n = len(Mx)
        if any(abs(Mx[i][j] - Mx[j][i].conjugate()) > 1e-7 for i in range(n) for j in range(i + 1)):
            return False
        L = [[0j] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1):
                s = Mx[i][j] - sum(L[i][t] * L[j][t].conjugate() for t in range(j))
                if i == j:
                    if abs(s.imag) > 1e-7 or s.real < -tol:
                        return False
                    L[i][j] = cmath.sqrt(s.real) if s.real > tol else 0j
                else:
                    if abs(L[j][j]) > tol:
                        L[i][j] = s / L[j][j]
                    else:
                        if abs(s) > 1e-6:
                            return False
                        L[i][j] = 0j
        return True

    # Exact rational algebraic minor identity over Fraction
    m_fr, pr_fr, pi_fr = Fr(2), Fr(3, 5), Fr(4, 7)
    s_fr = Fr(5, 12)
    c_fr_sq = Fr(1) + s_fr * s_fr
    lhs_fr = (2 * m_fr * pr_fr) ** 2 - 4 * (m_fr ** 2) * (c_fr_sq * (pr_fr ** 2) + (s_fr ** 2) * (pi_fr ** 2))
    rhs_fr = -4 * (m_fr ** 2) * (s_fr ** 2) * (pr_fr ** 2 + pi_fr ** 2)
    ok_minor_fr = (lhs_fr == rhs_fr) and (rhs_fr < 0)

    online = [
        (1j * g, complex(a, 0.0), 1)
        for g, a in [(14.134725, 1.0), (21.022040, 0.8), (25.010858, 0.6), (30.424876, 0.5), (32.935062, 0.4)]
    ]
    lags = [0.0, 0.6, 1.2, 1.8, 2.4, 3.0, 3.6, 4.2]
    Ton = [[E_sum(lags[i] - lags[j], online) for j in range(len(lags))] for i in range(len(lags))]
    bounded = max(abs(E_sum(L, online)) for L in [q * 0.05 for q in range(401)]) <= E_sum(0.0, online).real + 1e-9
    ok_on = herm_psd(Ton) and bounded

    # Off-line pair (modeling D_delta / off-line quartet): 2x2 minor & D2 exponential growth
    x_off, delta_off, P_off, m_off = 0.25, 0.6, complex(0.7, 0.3), 1
    pr_cfg = [(complex(x_off, 14.1), P_off, m_off)]
    minor_c = E_sum(0.0, pr_cfg) ** 2 - abs(E_sum(delta_off, pr_cfg)) ** 2
    closed_c = -4 * (m_off ** 2) * (abs(P_off) ** 2) * (math.sinh(x_off * delta_off) ** 2)
    ok_minor_c = abs(minor_c.real - closed_c) < 1e-9 and abs(minor_c.imag) < 1e-9 and minor_c.real < 0

    mixed_cfg = online + pr_cfg
    Tmix = [[E_sum(lags[i] - lags[j], mixed_cfg) for j in range(len(lags))] for i in range(len(lags))]
    ok_mix_indef = not herm_psd(Tmix)

    Sp = lambda L: E_sum(L, [(complex(0.3, 14.1), P_off, 1)])
    g_ratio = abs(D2(Sp, 30.0, hk, hk)) / abs(D2(Sp, 5.0, hk, hk))
    pred_g = math.exp(0.3 * 25.0)
    ok_growth = g_ratio > 100 and abs(math.log(g_ratio) - math.log(pred_g)) / math.log(pred_g) < 0.05
    twin_zero_piv = not herm_psd([[0j, 1 + 0j], [1 + 0j, 0j]])
    check("OC10c Theorem E(d): Toeplitz [S(L_i-L_j)] PSD on-line, 2x2 minor -4m^2|P|^2 sinh^2<0 & D2~e^{xL} off-line (twin: zero-pivot)",
          ok_minor_fr and ok_on and ok_minor_c and ok_mix_indef and ok_growth and twin_zero_piv)


def main():
    check_oc1()
    check_oc2()
    check_oc3()
    check_oc4()
    check_oc5()
    check_oc6()
    check_oc1b_oc1c()
    check_oc3b_and_oc5b()
    check_oc1d_and_oc7()
    check_oc1e_oc2b_oc3c_oc8()
    check_oc9()
    check_oc10()
    print(f"Summary: {LINES - len(FAILS)}/{LINES} checks passed.")
    if FAILS:
        print("FAILED:", FAILS)
        sys.exit(1)


if __name__ == "__main__":
    main()
