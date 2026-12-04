#!/usr/bin/env python3
"""Exact checks behind shipping_pack/obstruction_persistence_and_gram_phase.tex.

Rational arithmetic only (fractions.Fraction; Gaussian rationals for phases).
  G1  det of the 3x3 unit-diagonal Hermitian Gram form; minimum (1+r)^2 (1-2r)
  G2  r = 4/7, theta = pi  ->  -121/343 ;  r = 3/4 threshold cos(theta) = 22/27
  G3  cycle formula  det G = 2 r^n [T_n(1/(2r)) - (-1)^n cos(theta)],  3 <= n <= 8
  G4  equicorrelation: every (n-1)-marginal PD, the whole indefinite, 4 <= n <= 8
  G5  signed update: n_-(H - V V^T) = #{eig(V^T H^-1 V) > 1}; rank-one determinant
  G6  Pauli: XZ = -ZX and Hilbert-Schmidt Gram = 2 I
Each but G6 has a failing twin.
"""
from fractions import Fraction as Fr
import sys

if not __debug__:
    raise SystemExit("verify_notes_exact.py: refusing to run under python -O")

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from verify_obstruction_transfer_exact import G, inertia, charpoly, matmul, transpose, ident, add  # noqa: E402

FAILS, LINES = [], 0


def check(name, ok, detail=""):
    global LINES
    LINES += 1
    print(("PASS " if ok else "FAIL ") + name + (("  " + detail) if detail else ""))
    if not ok:
        FAILS.append(name)


def cdet(M):
    """Determinant of a matrix of Gaussian rationals (Laplace; small n)."""
    n = len(M)
    if n == 1:
        return M[0][0]
    tot = G(0)
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        term = M[0][j] * cdet(minor)
        tot = tot + term if j % 2 == 0 else tot - term
    return tot


def cheb(n, x):
    a, b = Fr(1), x
    for _ in range(n - 1):
        a, b = b, 2 * x * b - a
    return b if n >= 1 else a


def cycle_gram(n, r, phase):
    """Unit-diagonal Hermitian cycle Gram; edges r, one edge r*phase (|phase| = 1)."""
    M = [[G(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        M[i][i] = G(1)
        j = (i + 1) % n
        g = G(r) * phase if i == n - 1 else G(r)
        M[i][j] = g
        M[j][i] = g.conj()
    return M


def g1_g2():
    a, b, c = G(Fr(1, 3), Fr(1, 5)), G(Fr(-2, 7), Fr(1, 4)), G(Fr(1, 6), Fr(-3, 8))
    M = [[G(1), a, c.conj()], [a.conj(), G(1), b], [c, b.conj(), G(1)]]
    d = cdet(M)
    want = 1 - a.n2() - b.n2() - c.n2() + 2 * (a * b * c).a
    check("G1 det G = 1 - |a|^2 - |b|^2 - |c|^2 + 2 Re(abc)", d.b == 0 and d.a == want)
    for r in (Fr(1, 3), Fr(1, 2), Fr(4, 7), Fr(3, 4)):
        dmin = cdet(cycle_gram(3, r, G(-1))).a
        check(f"G1 r={r}: minimum over phase = (1+r)^2 (1-2r)", dmin == (1 + r) ** 2 * (1 - 2 * r))
    check("G2 r=4/7, theta=pi: det = -121/343", cdet(cycle_gram(3, Fr(4, 7), G(-1))).a == Fr(-121, 343))
    r = Fr(3, 4)
    check("G2 r=3/4: det vanishes exactly at cos(theta) = 22/27",
          1 - 3 * r ** 2 + 2 * r ** 3 * Fr(22, 27) == 0)
    check("G2 twin: the false threshold r=1/sqrt(3) is refuted at r=4/7 < 1/sqrt(3)",
          Fr(4, 7) ** 2 < Fr(1, 3) and cdet(cycle_gram(3, Fr(4, 7), G(-1))).a < 0)


def g3():
    # rational points on the unit circle: (3+4i)/5, (5+12i)/13, -1, 1
    phases = [G(1), G(-1), G(Fr(3, 5), Fr(4, 5)), G(Fr(5, 13), Fr(-12, 13))]
    ok = True
    for n in range(3, 9):
        for r in (Fr(2, 5), Fr(1, 2), Fr(3, 5)):
            for ph in phases:
                d = cdet(cycle_gram(n, r, ph))
                want = 2 * r ** n * (cheb(n, 1 / (2 * r)) - (-1) ** n * ph.a)
                ok &= d.b == 0 and d.a == want
    check("G3 cycle formula exact for 3 <= n <= 8, three moduli, four loop phases", ok)
    d = cdet(cycle_gram(5, Fr(1, 2), G(Fr(3, 5), Fr(4, 5))))
    check("G3 twin: dropping the loop phase changes the determinant",
          d.a != 2 * Fr(1, 2) ** 5 * (cheb(5, Fr(1)) - (-1) ** 5 * 1))


def g4():
    ok = True
    for n in range(4, 9):
        rho = -(Fr(1, n - 1) + Fr(1, n - 2)) / 2          # strictly between the two thresholds
        Gn = [[Fr(1) if i == j else rho for j in range(n)] for i in range(n)]
        sub = [row[:-1] for row in Gn[:-1]]
        ok &= inertia(Gn) == (n - 1, 0, 1) and inertia(sub) == (n - 1, 0, 0)
    check("G4 equicorrelation: all (n-1)-marginals PD, the whole has exactly one negative direction", ok)
    n = 5
    Gn = [[Fr(1) if i == j else Fr(-1, 5) for j in range(n)] for i in range(n)]
    check("G4 twin: rho above -1/(n-1) is jointly realizable", inertia(Gn)[2] == 0)


def inv(M):
    n = len(M)
    A = [list(r) + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        A[c] = [x / A[c][c] for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                A[r] = [x - A[r][c] * y for x, y in zip(A[r], A[c])]
    return [r[n:] for r in A]


def count_above_one(S):
    """#eigenvalues > 1 and = 1 of a rational symmetric S, exactly: inertia of S - I."""
    npos, nzero, _ = inertia(add(S, ident(len(S)), Fr(-1)))
    return npos, nzero


def g5():
    H = [[Fr(1, i + j + 1) for j in range(4)] for i in range(4)]          # Hilbert matrix, PD
    Hi = inv(H)
    ok = True
    for scale in (Fr(1, 20), Fr(1, 3), Fr(2)):
        V = [[scale * Fr(1), scale * Fr(0)], [scale * Fr(1, 2), scale * Fr(1)],
             [scale * Fr(1, 4), scale * Fr(-1)], [scale * Fr(1, 8), scale * Fr(2)]]
        S = matmul(transpose(V), matmul(Hi, V))
        above, equal = count_above_one(S)
        upd = add(H, matmul(V, transpose(V)), Fr(-1))
        _, n0, nm = inertia(upd)
        ok &= (nm, n0) == (above, equal)
    check("G5 n_-(H - V V^T) = #{eig(V^T H^-1 V) > 1}, n_0 = #{= 1}, three scales", ok)
    v = [[Fr(1, 7)], [Fr(1, 9)], [Fr(-1, 5)], [Fr(1, 3)]]
    k = matmul(transpose(v), matmul(Hi, v))[0][0]
    detH = charpoly(H)[-1]
    detU = charpoly(add(H, matmul(v, transpose(v)), Fr(-1)))[-1]
    check("G5 rank one: det(H - v v^T) = det H (1 - v^T H^-1 v)", detU == detH * (1 - k))
    # singular case: scale v so that v^T H^-1 v = 1 is impossible rationally in general; use H = I
    e = [[Fr(3, 5)], [Fr(4, 5)]]
    U = add(ident(2), matmul(e, transpose(e)), Fr(-1))
    check("G5 equality case: K = 1 gives a singular semidefinite form", inertia(U) == (1, 1, 0))
    check("G5 twin: an indefinite H breaks the count",
          inertia(add([[Fr(1), Fr(0)], [Fr(0), Fr(-1)]], matmul(e, transpose(e)), Fr(-1)))[2] != 0)


def g6():
    I2 = [[G(1), G(0)], [G(0), G(1)]]
    X = [[G(0), G(1)], [G(1), G(0)]]
    Y = [[G(0), G(0, -1)], [G(0, 1), G(0)]]
    Z = [[G(1), G(0)], [G(0), G(-1)]]

    def mul(A, B):
        return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]

    def eq(A, B):
        return all((A[i][j] - B[i][j]).n2() == 0 for i in range(2) for j in range(2))

    def hs(A, B):
        t = G(0)
        for i in range(2):
            for j in range(2):
                t = t + A[i][j].conj() * B[i][j]
        return t

    neg = [[G(0) - x for x in row] for row in mul(Z, X)]
    check("G6 XZ = -ZX", eq(mul(X, Z), neg))
    P = [I2, X, Y, Z]
    gram_ok = all((hs(P[i], P[j]).a, hs(P[i], P[j]).b) == (2 * int(i == j), 0)
                  for i in range(4) for j in range(4))
    check("G6 Hilbert-Schmidt Gram of {I, X, Y, Z} is 2 I (positive definite)", gram_ok)


if __name__ == "__main__":
    g1_g2()
    g3()
    g4()
    g5()
    g6()
    print(f"\n{LINES - len(FAILS)}/{LINES} exact checks passed")
    if FAILS:
        print("FAILED: " + ", ".join(FAILS))
        sys.exit(1)
    print("ALL EXACT CHECKS PASSED")
