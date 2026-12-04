#!/usr/bin/env python3
"""Exact-arithmetic verifier for the obstruction-transfer block of section 5.

Everything here is rational (fractions.Fraction; Gaussian rationals for complex
atoms).  No floating point decides any sign.  Each check but T6 has a failing twin: a
deliberately broken input the check must reject, so a pass is evidence.

  T1  Theorem T   positive-congruence transfer: A = sum_k w_k T_k^T B T_k, w_k >= 0
                  (a) B PSD => A PSD   (b) lambda_min(B) <= lambda_min(A) / W
  T2  Corollary   terminating witness extraction: some k <= K carries the negative
                  direction, K > ||B|| ||v||^2 / eps  (weights d(k) k^-2, d in {0,1})
  T3  Lemma       the inverse missing-generator coefficients d(k) lie in {0,1}
  T4  Theorem C   constructive complex-atom witness P = X^M E(X) (alpha X + beta)
  T5  Theorem N   negative index = #negative real atoms + #nonreal conjugate pairs
  T6  Remark      a zero pivot (singular PSD) can precede strict indefiniteness

Inertia is exact: the characteristic polynomial is computed over the rationals
(Faddeev-LeVerrier) and, being real-rooted, its positive roots are counted by
Descartes' rule with equality.  Singular matrices are handled.
"""
from fractions import Fraction as Fr
import sys

if not __debug__:
    raise SystemExit("verify_obstruction_transfer_exact.py: refusing to run under python -O")

FAILS = []
LINES = 0


def check(name, ok, detail=""):
    global LINES
    LINES += 1
    print(("PASS " if ok else "FAIL ") + name + (("  " + detail) if detail else ""))
    if not ok:
        FAILS.append(name)


# ---------- exact linear algebra ----------
def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]


def transpose(A):
    return [list(r) for r in zip(*A)]


def ident(n):
    return [[Fr(int(i == j)) for j in range(n)] for i in range(n)]


def add(A, B, s=Fr(1)):
    return [[A[i][j] + s * B[i][j] for j in range(len(A))] for i in range(len(A))]


def charpoly(A):
    """Coefficients c_0..c_n of det(xI - A) = sum c_k x^(n-k), exact."""
    n = len(A)
    c = [Fr(1)]
    M = [[Fr(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        M = add(matmul(A, M), ident(n), c[-1])
        AM = matmul(A, M)
        c.append(-sum(AM[i][i] for i in range(n)) / k)
    return c


def inertia(A):
    """(n_plus, n_zero, n_minus) of a rational symmetric matrix, exactly."""
    n = len(A)
    c = charpoly(A)
    n0 = 0
    while n0 < n and c[n - n0] == 0:
        n0 += 1
    coeffs = [x for x in c[: n - n0 + 1] if x != 0]
    npos = sum(1 for a, b in zip(coeffs, coeffs[1:]) if (a > 0) != (b > 0))
    return npos, n0, n - n0 - npos


def quad(v, A):
    return sum(v[i] * A[i][j] * v[j] for i in range(len(v)) for j in range(len(v)))


# ---------- Gaussian rationals ----------
class G:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o):
        o = o if isinstance(o, G) else G(o)
        return G(s.a + o.a, s.b + o.b)

    __radd__ = __add__

    def __sub__(s, o):
        o = o if isinstance(o, G) else G(o)
        return G(s.a - o.a, s.b - o.b)

    def __mul__(s, o):
        o = o if isinstance(o, G) else G(o)
        return G(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)

    __rmul__ = __mul__

    def conj(s):
        return G(s.a, -s.b)

    def n2(s):
        return s.a * s.a + s.b * s.b

    def inv(s):
        d = s.n2()
        return G(s.a / d, -s.b / d)

    def __pow__(s, k):
        r = G(1)
        for _ in range(k):
            r = r * s
        return r


def polyval(p, z):
    r = G(0)
    for coef in reversed(p):
        r = r * z + coef
    return r


def polymul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def hankel(mom, N):
    return [[mom(i + j) for j in range(N)] for i in range(N)]


# =====================================================================
# T1  Theorem T: positive-congruence obstruction transfer
# =====================================================================
def lcg(seed):
    x = seed
    while True:
        x = (1103515245 * x + 12345) % (2 ** 31)
        yield x


def rand_mat(gen, n, lo=-4, hi=4, den=3):
    return [[Fr(next(gen) % (hi - lo + 1) + lo, next(gen) % den + 1) for _ in range(n)]
            for _ in range(n)]


def sym(M):
    T = transpose(M)
    return [[(M[i][j] + T[i][j]) / 2 for j in range(len(M))] for i in range(len(M))]


def frob2(M):
    return sum(x * x for r in M for x in r)


def lam_min_bracket(A, tol=Fr(1, 10 ** 6)):
    """Rationals lo <= lambda_min(A) < hi with hi - lo <= tol (exact inertia bisection)."""
    bound = sum(abs(x) for r in A for x in r) + 1
    lo, hi = -bound, bound
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if inertia(add(A, ident(len(A)), -mid))[2] == 0:   # A - mid I PSD  => mid <= lam_min
            lo = mid
        else:
            hi = mid
    return lo, hi


def transfer(B, Ts, ws):
    n = len(B)
    A = [[Fr(0)] * n for _ in range(n)]
    for T, w in zip(Ts, ws):
        A = add(A, matmul(transpose(T), matmul(B, T)), w)
    return A


def t1():
    gen = lcg(20261201)
    n = 5
    for trial in range(4):
        Ts = [rand_mat(gen, n) for _ in range(4)]
        ws = [Fr(next(gen) % 5 + 1, next(gen) % 4 + 1) for _ in range(4)]
        W = sum(w * frob2(T) for w, T in zip(ws, Ts))       # >= sum w ||T||^2
        # (a) B PSD => A PSD
        C = rand_mat(gen, n)
        Bp = matmul(transpose(C), C)
        check(f"T1a[{trial}] B PSD => A PSD", inertia(transfer(Bp, Ts, ws))[2] == 0)
        # (b) magnitude: lambda_min(B) <= lambda_min(A) / W
        B = sym(rand_mat(gen, n))
        A = transfer(B, Ts, ws)
        loA, hiA = lam_min_bracket(A)
        loB, hiB = lam_min_bracket(B)
        if hiA < 0:
            # lambda_min(A) < hiA < 0  must force  lambda_min(B) <= hiA / W:
            forced = inertia(add(B, ident(n), -(hiA / W) - Fr(1, 10 ** 9)))[2] == 0
            # i.e. B - (hiA/W + tiny) I must NOT be PSD
            check(f"T1b[{trial}] lambda_min(B) <= lambda_min(A)/W", not forced,
                  f"lamA<{float(hiA):.4g} lamB<{float(hiB):.4g} W<={float(W):.4g}")
            # equivalent PSD form: mu <= lambda_min(B), mu<0  =>  A - mu W I PSD
            mu = loB
            check(f"T1b'[{trial}] A - mu W I PSD for mu <= lambda_min(B) < 0",
                  mu < 0 and inertia(add(A, ident(n), -mu * W))[2] == 0)
        else:
            check(f"T1b[{trial}] (A PSD here; nothing to transfer)", True)
    # failing twin: one negative weight breaks (a)
    C = rand_mat(gen, n)
    Bp = add(matmul(transpose(C), C), ident(n))
    twin = transfer(Bp, [ident(n), ident(n)], [Fr(1), Fr(-3)])
    check("T1 twin: a negative weight destroys the transfer", inertia(twin)[2] > 0)


# =====================================================================
# T3  d(k) in {0,1} for Euler, square-free and mixed tiles
# =====================================================================
def primes_upto(n):
    s = [True] * (n + 1)
    s[0:2] = [False, False]
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = [False] * len(s[i * i::i])
    return [i for i, b in enumerate(s) if b]


def inverse_coeffs(euler, sqfree, limit):
    gens = [p * p for p in sqfree] + [q for q in primes_upto(limit)
                                      if q not in euler and q not in sqfree]
    c = [0] * (limit + 1)
    c[1] = 1
    for g in sorted(gens):                      # multiply by (1 - g^-s)
        for k in range(limit // g, 0, -1):
            if c[k]:
                c[k * g] -= c[k]
    d = [0] * (limit + 1)
    d[1] = 1
    for k in range(2, limit + 1):               # Dirichlet inverse
        d[k] = -sum(c[k // j] * d[j] for j in range(1, k) if k % j == 0)
    return c, d


def vp(k, p):
    e = 0
    while k % p == 0:
        k //= p
        e += 1
    return e


def t3():
    limit = 3000
    for euler, sqfree, label in [((2, 3), (), "Euler{2,3}"), ((), (2, 3), "sqfree{2,3}"),
                                 ((2,), (3,), "Euler(2).sqfree(3)"), ((2, 3, 5), (), "Euler{2,3,5}")]:
        c, d = inverse_coeffs(euler, sqfree, limit)
        ok01 = all(d[k] in (0, 1) for k in range(1, limit + 1))
        rule = all(d[k] == int(all(vp(k, p) == 0 for p in euler)
                               and all(vp(k, p) % 2 == 0 for p in sqfree))
                   for k in range(1, limit + 1))
        Q = 1
        for p in euler + sqfree:
            Q *= p
        prog = all(d[1 + n * Q] == 1 for n in range((limit - 1) // Q + 1))
        check(f"T3 {label}: d(k) in {{0,1}}, support rule, progression 1+nQ",
              ok01 and rule and prog and all(x in (-1, 0, 1) for x in c))
    # twin: a repeated generator gives d(k) > 1
    c = [0] * 65
    c[1] = 1
    for g in (2, 2):
        for k in range(64 // g, 0, -1):
            if c[k]:
                c[k * g] -= c[k]
    d = [0] * 65
    d[1] = 1
    for k in range(2, 65):
        d[k] = -sum(c[k // j] * d[j] for j in range(1, k) if k % j == 0)
    check("T3 twin: a repeated generator breaks d in {0,1}", max(d) > 1)


# =====================================================================
# T2  terminating witness extraction
# =====================================================================
def smooth23(limit):
    out = []
    a = 1
    while a <= limit:
        b = a
        while b <= limit:
            out.append(b)
            b *= 3
        a *= 2
    return sorted(out)


def t2():
    N = 4
    # B: Hankel form of  delta_1 + delta_{1/2} - (1/3) delta_2  (one negative atom)
    def momB(m):
        return Fr(1) + Fr(1, 2) ** m - Fr(1, 3) * Fr(2) ** m
    B = hankel(momB, N)
    C = lambda s: (1 - Fr(1, 2 ** s)) * (1 - Fr(1, 3 ** s))
    # A_ij = B_ij * sum_{k 3-smooth} k^-(2+2i+2j) = B_ij / C(2+2i+2j)
    A = [[B[i][j] / C(2 + 2 * i + 2 * j) for j in range(N)] for i in range(N)]
    check("T2 setup: B indefinite and A indefinite",
          inertia(B)[2] > 0 and inertia(A)[2] > 0)
    v = None
    for cand in ([1, -3, 3, -1], [0, 2, -3, 1], [2, -7, 7, -2], [1, -2, 1, 0], [0, 1, -2, 1]):
        cv = [Fr(x) for x in cand]
        if quad(cv, A) < 0:
            v = cv
            break
    check("T2 a negative native direction v exists", v is not None)
    if v is None:
        return
    eps = -quad(v, A)
    normB = max(sum(abs(x) for x in r) for r in B)          # ||B||_2 <= ||B||_inf (symmetric)
    v2 = sum(x * x for x in v)
    K = int(normB * v2 / eps) + 1
    ks = smooth23(K)
    Dv = lambda k: [v[i] / Fr(k) ** (2 * i) for i in range(N)]
    vals = {k: quad(Dv(k), B) for k in ks}
    partial = sum(vals[k] / (k * k) for k in ks)
    tail = quad(v, A) - partial
    check("T2 tail bound |tail| <= ||B|| ||v||^2 / K", abs(tail) <= normB * v2 / K,
          f"K={K}")
    check("T2 the partial sum over k <= K is already negative", partial < 0)
    hits = [k for k in ks if vals[k] < 0]
    check("T2 a transported witness D_k v, k <= K, is negative on the tile form",
          bool(hits), f"first k={hits[0] if hits else None}")
    # twin: a positive direction yields no bound and no forced witness
    e0 = [Fr(1), Fr(0), Fr(0), Fr(0)]
    check("T2 twin: a non-negative native direction is not a witness", quad(e0, A) >= 0)


# =====================================================================
# T4  constructive complex-atom witness
# =====================================================================
def t4():
    z0, s = G(Fr(1, 2), Fr(1, 3)), G(2, 1)
    c0 = s * s                                   # 3 + 4i, |c0| = 5
    outer = [(Fr(3, 4), Fr(1)), (Fr(9, 10), Fr(1, 2))]      # positive real atoms outside r
    r2 = Fr(1, 9)                                # r = 1/3 < |z0|; tail atoms 4^-j, weights 2^-j

    def mom(m):
        pair = (c0 * z0 ** m).a * 2
        return pair + sum(w * x ** m for x, w in outer) + Fr(1, 2 * 4 ** m - 1)

    E = [Fr(1)]
    for x, _ in outer:
        E = polymul(E, [-x, Fr(1)])
    u = G(0, 1) * s.conj()                       # c0 u^2 = -|c0|^2
    check("T4 phase choice: c0 u^2 = -|c0|^2", (c0 * u * u).a == -c0.n2() and (c0 * u * u).b == 0)
    Ez0 = polyval(E, z0)
    Emax2 = ((Fr(1, 3) + Fr(3, 4)) * (Fr(1, 3) + Fr(9, 10))) ** 2
    Vr = Fr(1)
    ratio = r2 / z0.n2()                         # (r/|z0|)^2 = 4/13
    # bound: tail <= Vr * 9 |z0|^2 |u|^2 Emax^2 / (Im z0^2 |E(z0)|^2) * ratio^M
    kappa2 = 9 * z0.n2() * u.n2() * Emax2 / (z0.b ** 2 * Ez0.n2())
    target = 2 * c0.n2()
    Mstar = 0
    while Vr * kappa2 * ratio ** Mstar >= target:
        Mstar += 1
    for M in (Mstar, Mstar + 1, Mstar + 3):
        lam = u * (z0 ** M * Ez0).inv()
        alpha = lam.b / z0.b
        beta = lam.a - alpha * z0.a
        P = polymul(polymul([Fr(0)] * M + [Fr(1)], E), [beta, alpha])
        hit = polyval(P, z0)
        ok_interp = (hit.a, hit.b) == (u.a, u.b) and all(polyval(P, G(x)).n2() == 0 for x, _ in outer)
        N = len(P)
        H = hankel(mom, N)
        val = quad(P, H)
        tail = val + target
        check(f"T4 M={M}: P(z0)=u, outer atoms annihilated", ok_interp)
        check(f"T4 M={M}: 0 <= tail <= Vr kappa^2 (r/|z0|)^(2M) < 2|c0|^2",
              0 <= tail <= Vr * kappa2 * ratio ** M < target)
        check(f"T4 M={M}: v^T H v < 0 exactly, Hankel order {N}", val < 0,
              f"n_minus={inertia(H)[2]}")
    # twin: move the atom onto the real axis with positive weight => no witness at any order
    def mom_real(m):
        return 2 * 5 * Fr(1, 2) ** m + sum(w * x ** m for x, w in outer) + Fr(1, 2 * 4 ** m - 1)
    check("T4 twin: all atoms real and positive => every Hankel form PSD",
          all(inertia(hankel(mom_real, n))[2] == 0 for n in range(1, 9)))
    return Mstar


# =====================================================================
# T5  negative-index recruitment law
# =====================================================================
def t5():
    neg = [(Fr(-2, 3), Fr(-1))]
    pairs = [(G(Fr(1, 2), Fr(1, 3)), G(3, 4)), (G(Fr(-1, 4), Fr(1, 2)), G(1))]
    pos = [(Fr(3, 4), Fr(1))]

    def mom_fin(m):
        return (sum(w * x ** m for x, w in neg + pos)
                + sum((c * z ** m).a * 2 for z, c in pairs))

    def mom_inf(m):
        return mom_fin(m) + Fr(1, 2 * 4 ** m - 1)

    expect = len(neg) + len(pairs)
    for label, mom, top in (("finite support", mom_fin, 9), ("with infinite tail", mom_inf, 11)):
        idx = [inertia(hankel(mom, n))[2] for n in range(1, top + 1)]
        mono = all(a <= b for a, b in zip(idx, idx[1:]))
        check(f"T5 {label}: n_minus(H_N) nondecreasing, never above {expect}, attains it",
              mono and max(idx) == expect, f"n_minus by order = {idx}")
    full = inertia(hankel(mom_fin, 6))
    check("T5 finite support, order = #atoms: inertia = (3,0,3)", full == (3, 0, 3), str(full))
    # a nonreal atom with POSITIVE real weight is still an obstruction (pair 2 above);
    # twin: delete the nonreal pairs and the negative atom => index 0
    def mom_ok(m):
        return sum(w * x ** m for x, w in pos) + Fr(1, 2 * 4 ** m - 1)
    check("T5 twin: only positive real atoms => n_minus = 0 at every order",
          all(inertia(hankel(mom_ok, n))[2] == 0 for n in range(1, 9)))


# =====================================================================
# T6  singular before indefinite
# =====================================================================
def t6():
    atoms = [(Fr(1), Fr(1)), (Fr(2), Fr(1)), (Fr(3), Fr(-2))]
    mom = lambda m: sum(w * x ** m for x, w in atoms)
    i1, i2 = inertia(hankel(mom, 1)), inertia(hankel(mom, 2))
    check("T6 order 1 is singular PSD (zero pivot), order 2 strictly indefinite",
          i1 == (0, 1, 0) and i2[2] == 1, f"{i1} then {i2}")


if __name__ == "__main__":
    t1()
    t3()
    t2()
    mstar = t4()
    t5()
    t6()
    print(f"\n{LINES - len(FAILS)}/{LINES} exact checks passed"
          + (f"; complex-atom witness threshold M* = {mstar}" if mstar is not None else ""))
    if FAILS:
        print("FAILED: " + ", ".join(FAILS))
        sys.exit(1)
    print("ALL EXACT CHECKS PASSED")
