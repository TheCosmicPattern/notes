# -*- coding: utf-8 -*-
"""Lemma 2, checked exactly (zero float, Fraction + int): the height-h Honda
formal-group p-adic valuation equality.

l_h(X) = sum_{j>=0} X^{p^{hj}} / p^j   (Honda logarithm, height h; l_1=1)
U_h(z) = l_h^{-1}(z) = sum_{a>=1} u_a z^a   (compositional inverse)
c_a := a! * u_a   (divided-power integers)
q := p^h - 1

CLAIMS tested, on twelve pairs (p, h):
 (S) support: c_a = 0 unless a == 1 (mod q)           [a = 1 + m q]
 (V) exact valuation: v_p(c_{1+mq}) = m (p^h - p)/(p-1)   (NOT an O(log) lower bound)
 (D) digit-sum invariance s_p(m p^h) = s_p(m)   [pure integer, separate lemma]
 (FE) l_h(X) = X + (1/p) l_h(X^{p^h})
 (STAR) v_p(u_{1+mq}) = -m + (s_p(1+mq) - 1)/(p-1)
Each claim has a failing twin: a deliberately wrong version that must be rejected.
The process exits nonzero if any claim fails or any twin is accepted.

Method: Lagrange-Burmann  u_a = (1/a) [w^{a-1}] psi(w)^a,
 psi(w) = w / l_h(w) = 1 / (1 + g(w)),  g(w) = sum_{j>=1} (1/p^j) w^{p^{hj}-1}.
psi = sum_{t>=0} (-g)^t  (truncated); exact over Fraction.
"""
from fractions import Fraction as F
from math import factorial
import sys

if not __debug__:
    raise SystemExit("honda_height_h_exact.py: refusing to run under python -O; rerun without it.")

# (p, h, range of m) -- the twelve pairs; (V), (S), (D), (FE) and (STAR) all run on every one.
CASES = [(2,1,range(0,9)),(2,2,range(0,9)),(2,3,range(0,7)),(2,4,range(0,5)),(2,5,range(0,4)),
         (3,1,range(0,8)),(3,2,range(0,6)),(3,3,range(0,4)),
         (5,1,range(0,7)),(5,2,range(0,5)),
         (7,1,range(0,6)),(7,2,range(0,4))]

def vpal(n, p):          # p-adic valuation of a nonzero rational
    if n == 0: return None
    num, den = n.numerator, n.denominator
    v = 0
    while num % p == 0: num //= p; v += 1
    while den % p == 0: den //= p; v -= 1
    return v

def sp(n, p):            # base-p digit sum
    s = 0
    while n: s += n % p; n //= p
    return s

def mul_trunc(A, B, N):   # multiply two truncated series (lists of Fraction, index=degree), keep deg<=N
    C = [F(0)] * (N + 1)
    for i, a in enumerate(A):
        if a == 0: continue
        if i > N: break
        for j, b in enumerate(B):
            if i + j > N: break
            if b == 0: continue
            C[i + j] += a * b
    return C

def pow_trunc(A, k, N):   # A**k truncated at degree N, binary exponentiation
    R = [F(0)] * (N + 1); R[0] = F(1)
    base = A[:N+1] + [F(0)] * max(0, N + 1 - len(A))
    while k:
        if k & 1: R = mul_trunc(R, base, N)
        k >>= 1
        if k: base = mul_trunc(base, base, N)
    return R

def psi_series(p, h, N):  # psi(w) truncated at degree N
    # g(w) = sum_{j>=1} (1/p^j) w^{p^{hj}-1}
    g = [F(0)] * (N + 1)
    j = 1
    while p**(h*j) - 1 <= N:
        g[p**(h*j) - 1] += F(1, p**j)
        j += 1
    # psi = sum_{t>=0} (-g)^t ; g has zero constant term so series converges degree-wise
    psi = [F(0)] * (N + 1); psi[0] = F(1)
    term = [F(0)] * (N + 1); term[0] = F(1)
    negg = [-x for x in g]
    for t in range(1, N + 1):
        term = mul_trunc(term, negg, N)
        if all(x == 0 for x in term): break
        for i in range(N + 1): psi[i] += term[i]
    return psi

_U = {}
def u_coeff(p, h, a):     # u_a via Lagrange: (1/a)[w^{a-1}] psi^a   (memoized)
    key = (p, h, a)
    if key not in _U:
        N = a - 1
        psi = psi_series(p, h, N)
        psa = pow_trunc(psi, a, N)
        _U[key] = psa[a - 1] / a
    return _U[key]

def run():
    allok = True
    twin_rejected = True
    for p, h, ms in CASES:
        q = p**h - 1
        slope = (p**h - p)//(p-1)          # per-block valuation increment
        if (p**h - p) % (p-1) != 0: allok = False
        line = f"p={p} h={h} q={q} slope={slope}: "
        oks = []
        for m in ms:
            a = 1 + m*q
            u = u_coeff(p, h, a)
            c = u * factorial(a)            # c_a = a! u_a
            v = vpal(c, p)
            want = m*slope
            ok = (v == want) and c != 0
            oks.append(ok)
            if not ok: allok = False
            # digit-sum lemma (independent, pure integer)
            if sp(m*p**h, p) != sp(m, p): allok = False
            # failing twin, at m >= 1: the slope of the neighbouring height h - 1 must not
            # be the valuation (the false digit-sum twin is tested once, after the loop)
            if m >= 1 and h >= 2:
                wrong = m * ((p**(h-1) - p)//(p-1))
                if v == wrong: twin_rejected = False
        # support check: a few a NOT == 1 mod q must give u_a == 0 (skip h=1 where q=1)
        supp = "n/a(q=1)"
        if q > 1:
            bad = []
            for a in range(2, 2*q+2):
                if a % q != 1:
                    if u_coeff(p, h, a) != 0: bad.append(a)
            supp = "support OK" if not bad else f"SUPPORT FAIL {bad}"
            if bad: allok = False
            # twin: on the support itself the coefficient must NOT vanish
            if u_coeff(p, h, 1 + q) == 0: twin_rejected = False
        print(line + "V:" + "".join("." if o else "X" for o in oks) + f"  [{supp}]")
    # twin for (D): s_p is not invariant under multiplication by p^h + 1 in general
    if all(sp(m*(2**2 + 1), 2) == sp(m, 2) for m in range(1, 9)): twin_rejected = False
    print("\nALL EXACT:", allok)
    print("TWINS REJECTED (wrong-height slope; vanishing on the support; a false digit-sum rule):", twin_rejected)
    # show the two hand-proved anchors explicitly
    print("anchor m=0: c_1 =", u_coeff(2,3,1)*factorial(1), "(v_p=0 expected)")
    print("anchor m=1,p=2,h=3: a=8, c_8 =", u_coeff(2,3,8)*factorial(8),
          "v_2=", vpal(u_coeff(2,3,8)*factorial(8),2), "expected", (2**3-2)//(2-1))
    return allok and twin_rejected

def l_series(p, h, N):    # l_h(X) truncated at degree N
    L = [F(0)] * (N + 1)
    j = 0
    while p**(h*j) <= N:
        L[p**(h*j)] += F(1, p**j)
        j += 1
    return L

def run_dissolution():
    """Machine-check the two dissolution facts the proof rests on, on all twelve pairs.
    (FE)  l_h(X) = X + (1/p) l_h(X^{p^h})          -- the Honda functional equation
          (the 'mod' support p^h==1 mod q and the whole recursion come from FE).
    (STAR) v_p(u_{1+mq}) = -m + (s_p(1+mq)-1)/(p-1) -- the 'log' (digit sum) dissolved:
          combined with v_p((1+mq)!) = (1+mq - s_p(1+mq))/(p-1) it gives the clean
          slope m(p^h-p)/(p-1) with the digit-sum term cancelling exactly."""
    fe_ok = star_ok = True
    twin_rejected = True
    for p, h, ms in CASES:
        q = p**h - 1
        # (FE): l(X) - X - (1/p) l(X^{p^h}) == 0  (compare coefficients to degree N)
        N = max(2*p**(h*2), 40)
        L = l_series(p, h, N)
        Lsh = [F(0)]*(N+1)                     # (1/p) l(X^{p^h})
        Lsh_twin = [F(0)]*(N+1)                # twin: factor 1/p^2 in place of 1/p
        for d, cf in enumerate(L):
            if cf and d*p**h <= N:
                Lsh[d*p**h] += cf / p
                Lsh_twin[d*p**h] += cf / p**2
        fe = all(L[d] - (1 if d==1 else 0) - Lsh[d] == 0 for d in range(N+1))
        if all(L[d] - (1 if d==1 else 0) - Lsh_twin[d] == 0 for d in range(N+1)): twin_rejected = False
        fe_ok &= fe
        # (STAR): for a=1+mq, V(m)=v_p(u_a) equals -m + (s_p(a)-1)/(p-1)
        star = True
        for m in range(0, max(7, len(ms))):
            a = 1 + m*q
            V = vpal(u_coeff(p, h, a), p)
            rhs_num = -m*(p-1) + (sp(a, p) - 1)
            star &= (V * (p-1) == rhs_num)
            # twin: STAR without the digit-sum term is false as soon as s_p(a) != 1
            if m >= 1 and sp(a, p) != 1 and V == -m: twin_rejected = False
        star_ok &= star
        print(f"p={p} h={h}: (FE) {'OK' if fe else 'FAIL'} | (STAR) {'OK' if star else 'FAIL'}")
    print("\nFE + STAR (the dissolution) EXACT:", fe_ok and star_ok)
    print("TWINS REJECTED (FE with 1/p^2; STAR without its digit sum):", twin_rejected)
    return fe_ok and star_ok and twin_rejected

if __name__ == "__main__":
    ok1 = run()
    print("\n--- dissolution (mod -> support via p^h==1 mod q; log -> digit-sum cancels) ---")
    ok2 = run_dissolution()
    if not (ok1 and ok2):
        print("\nFAILED")
        sys.exit(1)
    print("\nALL EXACT CHECKS PASSED")
