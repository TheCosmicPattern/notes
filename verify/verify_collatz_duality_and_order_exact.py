#!/usr/bin/env python3
"""Exact integer verification of Proposition 5A (section 6).

Proposition 5A (Involution Duality, Universal Square Settling, and Pure-Order Uniqueness):
  (a) Involution duality and conservation:
        T_{3,q}(x) + Tbar_q(x) = 2x + (q - 1)((x mod 2) - 1/2)
      holds for every integer x, so T + Tbar_1 = 2I identically iff q = 1;
      gamma + gamma_- = Gamma and Delta + Delta_bar = mu, Delta_t + Delta_bar_t = A_t mu.
  (b) Universal square settling on (ax + q)/2 (odd a >= 3):
        - contracting face (mu = W - a^k > 0): t_2 >= 0 for all odd 1 <= q <= (a - 2)2^k
          (strict off cycles);
        - expanding face (mu < 0, q = 1): mu <= E_2 < 0;
        - across both signs of mu: Delta(w^2) * Delta_bar(w^2) >= 0 (strict off cycles).
  (c) Elementary B = 1 anchor descent:
        for w = 1^k 0^(m - k) at q = 1, Delta(w) = (mu q_1 + 1) / 2^(m - k) - 1 >= 0.
  (d) Pure-order downward inversion count on Z_{>0}:
        Inv_down(2m) = 0, Inv_down(2m + 1) = (2m + 1) + (q - 1)/2,
        sum_{x=1}^{2N} Inv_down(x) = N^2 + ((q - 1)/2) N.

Every clause has an explicit failing twin. Standard library only, zero floats.
"""
from itertools import product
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


def T_map2(x, a, q):
    """Return 2 * T_{a,q}(x) as an exact integer."""
    return (a * x + q) if (x & 1) else x


def T_map(x, a, q):
    """Exact T_{a,q}(x) for integer x."""
    return (a * x + q) // 2 if (x & 1) else x // 2


def Tbar_map(x, a, q):
    """Conjugate map V(T_{a,q}(V(x))) where V(x) = -1 - x."""
    return -1 - T_map(-1 - x, a, q)


def word_offset(w, a=3):
    """Exact affine offset C_w for parity word w on (ax + q)/2."""
    C, k = 0, sum(w)
    o = 0
    for j, b in enumerate(w):
        if b:
            C += (1 << j) * (a ** (k - 1 - o))
            o += 1
    return C


def run_word(x, q, w, a=3):
    """Run parity word w under T_{a,q}; return None if any parity mismatches."""
    for b in w:
        if (x & 1) != b:
            return None
        x = T_map(x, a, q)
    return x


def check_clause_a():
    ok_id = True
    for q in (-1, 1, 3, 5, 7):
        for x in range(-200, 201):
            lhs2 = 2 * (T_map(x, 3, q) + Tbar_map(x, 3, q))
            rhs2 = 4 * x + (q - 1) * (2 * (x & 1) - 1)
            if lhs2 != rhs2:
                ok_id = False
                break
        if not ok_id:
            break
    check("5A(a) duality identity 2(T_{3,q} + Tbar_q) = 4x + (q-1)(2(x%2)-1), x in [-200,200]", ok_id)

    ok_q1 = all(T_map(x, 3, 1) + Tbar_map(x, 3, 1) == 2 * x for x in range(-200, 201))
    check("5A(a) T + Tbar_1 = 2I identically at q = 1", ok_q1)

    # Failing twin: q = 3 breaks T + Tbar_q = 2I at every integer
    twin_q3 = all(T_map(x, 3, 3) + Tbar_map(x, 3, 3) != 2 * x for x in range(-50, 51))
    check("5A(a) twin: q = 3 fails T + Tbar_q = 2I at every integer", twin_q3)

    # Affine conservation gamma + gamma_- = Gamma and Delta_t + Delta_bar_t = A_t * mu
    ok_aff = True
    for A in range(1, 9):
        for B in range(1, 9):
            for x0 in range(-4, 5):
                for z0 in range(-4, 5):
                    gamma = x0 - z0
                    Gamma = A - B
                    gamma_minus = (A - x0) - (B - z0)
                    if gamma + gamma_minus != Gamma:
                        ok_aff = False
    ok_scope = True
    for L in range(1, 9):
        W = 1 << L
        for w in product((0, 1), repeat=L):
            k = sum(w)
            M = 3 ** k
            mu = W - M
            if mu == 0:
                continue
            C = word_offset(w, 3)
            # Least nonnegative u with mu * u == C (mod W)
            u = (C * pow(mu, -1, W)) % W
            v = run_word(u, 1, w, 3)
            u_bar = W - 1 - u
            v_bar = u_bar
            for _ in w:
                v_bar = Tbar_map(v_bar, 3, 1)
            if v is None or (u - v) + (u_bar - v_bar) != mu:
                ok_scope = False
            # Scope t = 2
            W2 = W * W
            u2 = (C * pow(mu, -1, W2)) % W2
            v2 = run_word(u2, 1, w + w, 3)
            u2_bar = W2 - 1 - u2
            v2_bar = u2_bar
            for _ in w + w:
                v2_bar = Tbar_map(v2_bar, 3, 1)
            A2 = W + M
            if v2 is None or (u2 - v2) + (u2_bar - v2_bar) != A2 * mu:
                ok_scope = False
    check("5A(a) conservation gamma + gamma_- = Gamma and Delta_t + Delta_bar_t = A_t mu", ok_aff and ok_scope)


def check_clause_b():
    ok_contract = True
    ok_expand = True
    tested_c = tested_e = 0
    for a in (3, 5, 7, 9):
        for L in range(1, 9):
            W = 1 << L
            W2 = W * W
            for w in product((0, 1), repeat=L):
                k = sum(w)
                if k == 0:
                    continue
                M = a ** k
                mu = W - M
                C = word_offset(w, a)
                if mu > 0:
                    q_max = (a - 2) * (1 << k)
                    qs = sorted({1, 3, q_max - 1} if q_max >= 4 else {1})
                    for q in qs:
                        if q < 1 or q > q_max or q % 2 == 0:
                            continue
                        u2 = ((q * C) * pow(mu, -1, W2)) % W2
                        t2 = (mu * u2 - q * C) // W2
                        is_cycle = (q * C) % mu == 0
                        if t2 < 0 or (is_cycle and t2 != 0) or (not is_cycle and t2 <= 0):
                            ok_contract = False
                        delta2 = (W + M) * t2
                        delta2_bar = (W + M) * (mu - t2)
                        if delta2 * delta2_bar < 0 or (not is_cycle and delta2 * delta2_bar <= 0):
                            ok_contract = False
                        tested_c += 1
                else:
                    # Expanding face (mu < 0, q = 1)
                    u2 = (C * pow(mu, -1, W2)) % W2
                    E2 = (mu * u2 - C) // W2
                    E2_bar = mu - E2
                    if not (mu <= E2 < 0) or E2_bar > 0:
                        ok_expand = False
                    delta2 = (W + M) * E2
                    delta2_bar = (W + M) * E2_bar
                    if delta2 * delta2_bar < 0:
                        ok_expand = False
                    # Strictly positive off cycles of T and Tbar (i.e. E2 != 0 and E2_bar != 0)
                    if E2 != 0 and E2_bar != 0 and delta2 * delta2_bar <= 0:
                        ok_expand = False
                    tested_e += 1
    check(f"5A(b) contracting universal square settling (a=3,5,7,9; L<=8; {tested_c} cases)", ok_contract)
    check(f"5A(b) expanding universal square settling (a=3,5,7,9; L<=8, q=1; {tested_e} cases)", ok_expand)

    # Failing twin: q > (a - 2)2^k breaks t_2 >= 0 on a = 3, w = 1100
    w_twin = (1, 1, 0, 0)
    W, M, mu, C = 16, 9, 7, word_offset(w_twin, 3)
    W2 = W * W
    q_twin = 61  # > (3 - 2) * 2^2 = 4
    u2_twin = ((q_twin * C) * pow(mu, -1, W2)) % W2
    t2_twin = (mu * u2_twin - q_twin * C) // W2
    check("5A(b) twin: q = 61 > (3-2)*2^2 on 1100 gives t_2 < 0", t2_twin < 0, f"t2={t2_twin}")


def check_clause_c():
    ok_anchor = True
    tested = 0
    for k in range(1, 16):
        # Minimal contracting m = ceil(k log_2 3) in exact integers
        m_min = k + 1
        while (1 << m_min) <= 3 ** k:
            m_min += 1
        for m in (m_min, m_min + 1):
            w = (1,) * k + (0,) * (m - k)
            W = 1 << m
            M = 3 ** k
            mu = W - M
            mod_tail = 1 << (m - k)
            q1 = pow(M, -1, mod_tail)
            if q1 == 0:
                q1 = mod_tail
            u = (1 << k) * q1 - 1
            v = run_word(u, 1, w, 3)
            C = word_offset(w, 3)
            delta_direct = u - v if v is not None else None
            delta_formula = (mu * q1 + 1) // mod_tail - 1
            if (mu * q1 + 1) % mod_tail != 0 or delta_direct != delta_formula or delta_formula < 0:
                ok_anchor = False
            tested += 1
    check(f"5A(c) elementary B=1 anchor descent for 1^k 0^(m-k), k=1..15 ({tested} cases)", ok_anchor)

    # Failing twin: q = 11 on 1100 gives negative Delta
    w_twin = (1, 1, 0, 0)
    W, M, mu, C = 16, 9, 7, word_offset(w_twin, 3)
    u_twin = ((11 * C) * pow(mu, -1, W)) % W
    delta_twin = (mu * u_twin - 11 * C) // W
    check("5A(c) twin: q = 11 on 1100 breaks anchor descent (Delta < 0)", delta_twin < 0, f"Delta={delta_twin}")


def check_clause_d():
    ok_inv = True
    for q in (1, 3, 5, 7):
        inv_vals = [0]  # 1-indexed
        for x in range(1, 201):
            tx2 = T_map2(x, 3, q)
            # For y > 3x + q, T_{3,q}(y) >= y/2 > (3x+q)/2 >= T_{3,q}(x)
            cnt = 0
            for y in range(x + 1, 3 * x + q + 1):
                if T_map2(y, 3, q) < tx2:
                    cnt += 1
            expected = (x + (q - 1) // 2) if (x & 1) else 0
            if cnt != expected:
                ok_inv = False
            inv_vals.append(cnt)
        for N in range(1, 101):
            total = sum(inv_vals[1 : 2 * N + 1])
            if total != N * N + ((q - 1) // 2) * N:
                ok_inv = False
    check("5A(d) brute-force downward inversion count & sum over x <= 200, q in {1,3,5,7}", ok_inv)

    # Failing twin: at q = 3, Inv_down(2m+1) = x + 1 != x
    x = 5
    tx2 = T_map2(x, 3, 3)
    cnt_q3 = sum(1 for y in range(x + 1, 3 * x + 4) if T_map2(y, 3, 3) < tx2)
    check("5A(d) twin: at q = 3, Inv_down(5) = 6 != 5", cnt_q3 == x + 1 and cnt_q3 != x)


def main():
    check_clause_a()
    check_clause_b()
    check_clause_c()
    check_clause_d()
    print(f"Summary: {LINES - len(FAILS)}/{LINES} checks passed.")
    if FAILS:
        print("FAILED:", FAILS)
        sys.exit(1)


if __name__ == "__main__":
    main()
