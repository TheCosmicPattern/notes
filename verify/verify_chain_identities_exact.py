#!/usr/bin/env python3
"""Exact checks for shipping_pack/stieltjes_jacobi_chain_identities.tex.

Everything here is rational arithmetic (fractions.Fraction and int); there is no floating point and no
external library.  The objects are finite symmetric rational measures

    tau = sum_j w_j (delta_{x_j} + delta_{-x_j}),     x_j rational, w_j > 0 rational,

for which every quantity of the note is a rational number: the two Hankel towers, the numbers h_n and
b_n = h_n / h_(n-1), the monic polynomials pi_n, the bond fluxes f_n = a pi_n(a) pi_(n-1)(a) / h_(n-1), the
site populations s_n = a^2 pi_n(a)^2 / h_n and the Christoffel values q_n.  (The orthonormal form of the note,
f_n = a beta_n P_n(a) P_(n-1)(a), is the same number; beta_n = sqrt(b_n) never has to be formed.)

Each check has a deliberately broken twin.  A check counts as passed only if the true statement holds AND the
broken twin fails; the script prints one PASS/FAIL line per check, then "ALL EXACT CHECKS PASSED", and exits
nonzero if any line fails.

Run:  python3 -B verify_chain_identities_exact.py        (a few seconds; prints only, writes nothing)
"""
import sys
from fractions import Fraction as Fr
from math import isqrt

if not __debug__:
    raise SystemExit("verify_chain_identities_exact.py: refusing to run under python -O")

RESULTS = []


def report(tag, true_holds, twin_holds, msg):
    good = bool(true_holds) and not bool(twin_holds)
    RESULTS.append(good)
    detail = "" if good else f"   [statement holds: {bool(true_holds)}; broken twin holds: {bool(twin_holds)}]"
    print(f"[{'PASS' if good else 'FAIL'}] {tag}: {msg}{detail}")


# ------------------------------------------------------------------ exact linear algebra and polynomials
def det(M):
    A = [row[:] for row in M]
    n = len(A)
    d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            m = A[r][c] / A[c][c]
            if m:
                for k in range(c, n):
                    A[r][k] -= m * A[c][k]
    return d


def solve(M, rhs):
    n = len(M)
    A = [M[i][:] + [rhs[i]] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        piv = A[c][c]
        A[c] = [v / piv for v in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                m = A[r][c]
                A[r] = [vr - m * vc for vr, vc in zip(A[r], A[c])]
    return [A[i][n] for i in range(n)]


def inverse(M):
    n = len(M)
    cols = [solve(M, [Fr(1 if i == j else 0) for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def pev(p, t):
    v = Fr(0)
    for c in reversed(p):
        v = v * t + c
    return v


def padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def pscale(p, c):
    return [c * v for v in p]


def pshift(p):                       # multiply by t
    return [Fr(0)] + p[:]


def pderiv(p):
    return [i * p[i] for i in range(1, len(p))] or [Fr(0)]


def ptrim(p):
    p = p[:]
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def prem(p, d):
    p = ptrim(p)
    d = ptrim(d)
    while len(p) >= len(d) and any(p):
        c = p[-1] / d[-1]
        k = len(p) - len(d)
        for i in range(len(d)):
            p[i + k] -= c * d[i]
        p = ptrim(p[:-1]) if len(p) > 1 else [Fr(0)]
    return p


def sign_changes(vals):
    s = [v for v in vals if v != 0]
    return sum(1 for i in range(len(s) - 1) if (s[i] > 0) != (s[i + 1] > 0))


def roots_above(p, a):
    """Number of distinct real zeros of p in (a, +infinity), by Sturm's theorem on the Euclidean chain
    (p, p', -rem, ...).  Independent of the three-term recurrence.  Requires p(a) != 0."""
    chain = [ptrim(p), ptrim(pderiv(p))]
    while any(chain[-1]) and len(chain[-1]) > 1:
        r = prem(chain[-2], chain[-1])
        if not any(r):
            break
        chain.append(pscale(r, Fr(-1)))
    at_a = [pev(c, a) for c in chain]
    at_inf = [c[-1] for c in chain]                  # sign at +infinity = sign of the leading coefficient
    return sign_changes(at_a) - sign_changes(at_inf)


# ------------------------------------------------------------------ the chain of a finite symmetric measure
class Chain:
    def __init__(self, atoms, weights):
        self.x = [Fr(v) for v in atoms]
        self.w = [Fr(v) for v in weights]
        self.M = M = len(atoms)
        self.mu = [sum(2 * w * x ** (2 * k) for x, w in zip(self.x, self.w)) for k in range(2 * M + 2)]
        self.D = {s: [Fr(1)] + [det(self.tower(s, N)) for N in range(1, M + 1)] for s in (0, 1)}
        self.h = []
        for k in range(M):
            self.h.append(self.D[0][k + 1] / self.D[0][k])
            self.h.append(self.D[1][k + 1] / self.D[1][k])
        self.b = [None] + [self.h[n] / self.h[n - 1] for n in range(1, 2 * M)]      # b_1 .. b_(2M-1)
        self.pi = [[Fr(1)], [Fr(0), Fr(1)]]
        for n in range(1, 2 * M):
            self.pi.append(padd(pshift(self.pi[n]), pscale(self.pi[n - 1], -self.b[n])))   # pi_0 .. pi_(2M)
        self.rho = [[Fr(0)], [self.h[0]]]
        for n in range(1, 2 * M):
            self.rho.append(padd(pshift(self.rho[n]), pscale(self.rho[n - 1], -self.b[n])))

    def tower(self, s, N):
        return [[self.mu[i + j + s] for j in range(N)] for i in range(N)]

    def integral(self, fun):
        return sum(w * (fun(x) + fun(-x)) for x, w in zip(self.x, self.w))

    def flux(self, a):
        """f_1 .. f_(2M) as a list indexed from 1."""
        return [None] + [a * pev(self.pi[n], a) * pev(self.pi[n - 1], a) / self.h[n - 1] for n in range(1, 2 * self.M + 1)]

    def site(self, a):
        """s_0 .. s_(2M-1)."""
        return [a * a * pev(self.pi[n], a) ** 2 / self.h[n] for n in range(2 * self.M)]

    def q_hankel(self, a, n, power_shift=1):
        """q_n = Y^(1+s) u^T (H^(s)_N)^(-1) u straight from the tower, n = 2N - 1 + s."""
        if n == 0:
            return Fr(0)
        s = (n + 1) % 2
        N = (n + 1 - s) // 2
        Y = a * a
        u = [Y ** i for i in range(N)]
        sol = solve(self.tower(s, N), u)
        return Y ** (power_shift + s) * sum(ui * vi for ui, vi in zip(u, sol))

    def K(self, a):
        return sum(1 for x in self.x if x > a)


ATOMS = [Fr(1, 2), Fr(1, 3), Fr(1, 5), Fr(1, 7), Fr(1, 11), Fr(1, 13)]
UNIT = Chain(ATOMS, [x * x / 2 for x in ATOMS])                                   # unit weights x^2/2
GEN = Chain(ATOMS, [Fr(1, 3), Fr(2, 7), Fr(1, 10), Fr(3, 11), Fr(1, 5), Fr(1, 9)])   # arbitrary positive weights
MULT = Chain(ATOMS, [m * x * x / 2 for m, x in zip((2, 1, 3, 1, 1, 1), ATOMS)])   # unit weights with multiplicities
SMALL = Chain([Fr(1, 2), Fr(1, 3), Fr(1, 5)], [Fr(1, 8), Fr(1, 18), Fr(1, 50)])   # a three-pair example
# a non-positive (signed) even functional: one negative weight; all h_n nonzero, some negative
SIGNED = Chain([Fr(1, 2), Fr(1, 3), Fr(1, 5), Fr(1, 7)], [Fr(1, 8), Fr(-1, 18), Fr(1, 50), Fr(1, 98)])
# eight pairs 1/3 .. 1/10 with unit weights: here the two towers do fail apart, by 3 and by 5 orders
EIGHT = Chain([Fr(1, k) for k in range(3, 11)], [Fr(1, 2 * k * k) for k in range(3, 11)])
CHAINS = {"unit": UNIT, "general": GEN, "multiple": MULT, "three-pair": SMALL, "signed": SIGNED}
POSITIVE = {k: v for k, v in CHAINS.items() if k != "signed"}
PROBES = [Fr(3, 4), Fr(3, 5), Fr(2, 5), Fr(3, 10), Fr(1, 4), Fr(2, 9), Fr(1, 6), Fr(3, 20), Fr(1, 8), Fr(1, 9),
          Fr(1, 10), Fr(2, 23), Fr(1, 12), Fr(1, 14), Fr(1, 20), Fr(9, 100), Fr(23, 100), Fr(41, 100)]


def nonvanishing(ch, a):
    return all(pev(p, a) != 0 for p in ch.pi)


# Tags of the PASS lines name the statements of the note: P = Proposition, T = Theorem, C = Corollary, R = Remark.
# ------------------------------------------------------------------ Proposition 1: one chain, two towers
def c_factorization(broken=False):
    for ch in CHAINS.values():
        M = ch.M
        for m in range(1, 2 * M + 1):
            full = [[(ch.mu[(i + j) // 2] if (i + j) % 2 == 0 else Fr(0)) for j in range(m)] for i in range(m)]
            n0, n1 = (m + 1) // 2, m // 2
            if broken:
                n0, n1 = n1, n0
            if det(full) != ch.D[0][n0] * ch.D[1][n1]:
                return False
    return True


def c_norms(broken=False):
    """pi_n from the recurrence is orthogonal to lower powers, has norm h_n, parity (-1)^n."""
    for ch in CHAINS.values():
        for n in range(2 * ch.M):
            p = ch.pi[n]
            if any(ch.integral(lambda t: pev(p, t) * t ** i) != 0 for i in range(n)):
                return False
            target = ch.h[n] if not broken else ch.h[n ^ 1]         # twin: pivots of the two towers swapped
            if ch.integral(lambda t: pev(p, t) ** 2) != target:
                return False
            if any(p[i] != 0 for i in range(len(p)) if (i - n) % 2):
                return False
    return True


def c_last_polynomial(broken=False):
    """pi_(2M) vanishes exactly on the 2M atoms (the chain of a finite measure ends there)."""
    for ch in POSITIVE.values():
        p = ch.pi[2 * ch.M - (1 if broken else 0)]
        if any(pev(p, x) != 0 or pev(p, -x) != 0 for x in ch.x):
            return False
    return True


def c_square_split(broken=False):
    """Monic chain matrix T (1 above, b_n below the diagonal): T^2 has no entry between sites of opposite
    parity; on the even sites it is the monic Jacobi matrix of tower 0 (diagonal b_1, b_(2k) + b_(2k+1),
    product of off-diagonals b_(2k-1) b_(2k)); on the odd sites that of tower 1 (b_(2k-1) + b_(2k), b_(2k) b_(2k+1))."""
    for ch in CHAINS.values():
        n = 2 * ch.M
        T = [[Fr(0)] * n for _ in range(n)]
        for k in range(1, n):
            T[k - 1][k] = Fr(1)
            T[k][k - 1] = ch.b[k]
        T2 = matmul(T, T)
        b = ch.b + [Fr(0)]
        for i in range(n):
            for j in range(n):
                if (i + j) % 2 and T2[i][j] != 0:
                    return False
        for m in range(n):
            lo = b[m] if m >= 1 else Fr(0)
            hi = b[m + 1] if m + 1 <= n - 1 else Fr(0)
            if T2[m][m] != lo + hi:
                return False
            if m + 2 < n:
                want = b[m + 1] * b[m + 2] if not broken else b[m] * b[m + 1] if m >= 1 else Fr(-1)
                if T2[m][m + 2] * T2[m + 2][m] != want:
                    return False
        # spectrum on the even sites = squares of the atoms, each once (characteristic polynomial at test points)
        E = [[T2[2 * i][2 * j] for j in range(ch.M)] for i in range(ch.M)]
        for X0 in (Fr(1), Fr(2, 7), Fr(-3, 5)):
            lhs = det([[(X0 if i == j else 0) - E[i][j] for j in range(ch.M)] for i in range(ch.M)])
            rhs = Fr(1)
            for x in ch.x:
                rhs *= X0 - x * x
            if lhs != rhs:
                return False
    return True


def c_s_fraction(broken=False):
    """sum_j 2 w_j / (1 + x_j^2 x) = h_0 / (1 + b_1 x / (1 + b_2 x / ( ... / (1 + b_(2M-1) x))))."""
    for ch in CHAINS.values():
        order = list(range(1, 2 * ch.M))
        if broken:
            order = order[::-1]
        for xx in (Fr(1), Fr(1, 3), Fr(5, 2), Fr(7, 11)):
            cf = Fr(1)
            for n in reversed(order):
                cf = 1 + ch.b[n] * xx / cf
            if ch.h[0] / cf != sum(2 * w / (1 + x * x * xx) for x, w in zip(ch.x, ch.w)):
                return False
    return True


# ------------------------------------------------------------------ Theorem 3: the bond-flux identities
def c_q_parity_sum(broken=False):
    """q_n (from the tower) = sum of s_j over j < n, j = n - 1 mod 2."""
    for ch in CHAINS.values():
        for a in PROBES[:8]:
            s = ch.site(a)
            for n in range(1, 2 * ch.M + 1):
                q = ch.q_hankel(a, n, power_shift=0 if broken else 1)
                if q != sum(s[j] for j in range(n) if (j - (n - 1)) % 2 == 0):
                    return False
    return True


def c_site_is_two_bonds(broken=False):
    """f_n + f_(n+1) = s_n, and f_1 = s_0."""
    for ch in CHAINS.values():
        for a in PROBES:
            f, s = ch.flux(a), ch.site(a)
            if f[1] != s[0]:
                return False
            for n in range(1, 2 * ch.M):
                if f[n] + f[n + 1] != (s[n] if not broken else s[n - 1]):
                    return False
    return True


def c_flux_is_increment(broken=False):
    """q_n - q_(n-1) = f_n with q from the towers; the running sum."""
    for ch in CHAINS.values():
        for a in PROBES[:8]:
            f = ch.flux(a)
            if broken:      # twin: normalise the bond by h_n instead of h_(n-1)
                f = [None] + [a * pev(ch.pi[n], a) * pev(ch.pi[n - 1], a) / ch.h[min(n, 2 * ch.M - 1)] for n in range(1, 2 * ch.M + 1)]
            q = [ch.q_hankel(a, n) for n in range(2 * ch.M + 1)]
            run = Fr(0)
            for n in range(1, 2 * ch.M + 1):
                run += f[n]
                if q[n] - q[n - 1] != f[n] or q[n] != run:
                    return False
    return True


def c_christoffel_sum(broken=False):
    """q_n + q_(n-1) = a^2 sum_(j<n) pi_j(a)^2 / h_j, and Christoffel-Darboux at the pair (a, -a)."""
    for ch in CHAINS.values():
        for a in PROBES[:8]:
            f, s = ch.flux(a), ch.site(a)
            for n in range(1, 2 * ch.M + 1):
                if ch.q_hankel(a, n) + ch.q_hankel(a, n - 1) != sum(s[:n]):
                    return False
                alt = sum((-1) ** j * s[j] for j in range(n))
                sgn = (-1) ** (n - 1) if not broken else (-1) ** n
                if alt != sgn * f[n]:
                    return False
    return True


def c_determinant_update(broken=False):
    """det of the tower of tau minus the unit pair at a = det of the tower of tau times (1 - q_n)."""
    for ch in CHAINS.values():
        for a in PROBES[:6]:
            Y = a * a
            for n in range(1, 2 * ch.M + 1):
                s = (n + 1) % 2
                N = (n + 1 - s) // 2
                removed = Y if not broken else Fr(1)             # twin: remove total mass 1 instead of the unit pair
                H = ch.tower(s, N)
                Hm = [[H[i][j] - removed * Y ** (i + j + s) for j in range(N)] for i in range(N)]
                if det(Hm) != det(H) * (1 - ch.q_hankel(a, n)):
                    return False
    return True


# ------------------------------------------------------------------ Corollary 4 and Theorems 5, 6: signs
def c_isolated_reversals(broken=False):
    """A negative flux is flanked by fluxes larger than the adjacent site populations."""
    seen = 0
    for ch in POSITIVE.values():
        for a in PROBES:
            f, s = ch.flux(a), ch.site(a)
            for n in range(2, 2 * ch.M):
                if f[n] < 0:
                    seen += 1
                    if broken:
                        if not (f[n + 1] < s[n]):
                            return False
                    elif not (f[n - 1] > s[n - 1] and f[n + 1] > s[n]):
                        return False
    return seen > 20


def c_sturm(broken=False):
    """Number of negative fluxes among f_1..f_n = number of zeros of pi_n above a (zeros counted by an
    independent Sturm chain of pi_n and its derivative)."""
    tested = 0
    for ch in POSITIVE.values():
        for a in PROBES:
            if not nonvanishing(ch, a):
                continue
            f = ch.flux(a)
            for n in range(1, 2 * ch.M + 1):
                neg = sum(1 for k in range(1, n + 1) if f[k] < 0)
                zeros = roots_above(ch.pi[n], a if not broken else -a)
                tested += 1
                if neg != zeros:
                    return False
    return tested > 400


def c_count_atoms(broken=False):
    """At the end of the chain the reversals number exactly the atoms above a, and never exceed it before."""
    for ch in POSITIVE.values():
        for a in PROBES:
            if not nonvanishing(ch, a):
                continue
            f = ch.flux(a)
            K = ch.K(a) if not broken else sum(1 for x in ch.x if x < a)
            run = 0
            for n in range(1, 2 * ch.M + 1):
                run += 1 if f[n] < 0 else 0
                if run > K:
                    return False
            if run != K:
                return False
    return True


# ------------------------------------------------------------------ Proposition 7: the step and the two towers
def first_failure(ch, a, s):
    """Least size N at which the tower s of tau minus the unit pair at a is not positive definite
    (leading minors, exact), or None."""
    Y = a * a
    for N in range(1, ch.M + 1):
        H = ch.tower(s, N)
        Hm = [[H[i][j] - Y ** (i + j + s + 1) for j in range(N)] for i in range(N)]
        if det(Hm) <= 0:
            return N
    return None


STEP_PROBES = [Fr(k, 200) for k in range(11, 150)]
EIGHT_PROBES = [Fr(k, 1200) for k in range(20, 500)]


def c_step(broken=False):
    """The tower of parity n* fails at order n*; the other fails at n* + 1 exactly when q_n* + f_(n*+1) >= 1,
    and in general at the first later order of its parity with q >= 1.  Against leading minors."""
    steps = consecutive = apart = 0
    gaps = {}
    for ch, probes in ((UNIT, STEP_PROBES), (MULT, STEP_PROBES), (GEN, STEP_PROBES), (EIGHT, EIGHT_PROBES)):
        for a in probes:
            if a in ch.x:
                continue
            f = ch.flux(a)
            q = [Fr(0)]
            for n in range(1, 2 * ch.M + 1):
                q.append(q[-1] + f[n])
            nstar = next((n for n in range(1, 2 * ch.M + 1) if q[n] >= 1), None)
            fail = {s: first_failure(ch, a, s) for s in (0, 1)}
            order = {s: (2 * fail[s] - 1 + s if fail[s] is not None else None) for s in (0, 1)}
            if nstar is None:
                if any(v is not None for v in order.values()):
                    return False
                continue
            steps += 1
            s_first = (nstar + 1) % 2
            if order[s_first] != nstar or not f[nstar] > 0:
                return False
            other = order[1 - s_first]
            if nstar + 1 > 2 * ch.M:
                continue
            crit = q[nstar] + f[nstar + 1] >= 1
            predicted = next((m for m in range(nstar + 1, 2 * ch.M + 1, 2) if q[m] >= 1), None)
            if broken:
                predicted = nstar + 1                 # twin: "the two towers always fail at consecutive orders"
            if other != predicted:
                return False
            if crit:
                consecutive += 1
                Q, d = divmod(nstar, 2)
                if (fail[0], fail[1]) != (Q + 1, Q + d):
                    return False
            else:
                apart += 1
                if not f[nstar + 1] < 0 or (nstar + 2 <= 2 * ch.M and not f[nstar + 2] > 0):
                    return False
                if other is not None:
                    gaps[other - nstar] = gaps.get(other - nstar, 0) + 1
    c_step.counts = (steps, consecutive, apart, dict(sorted(gaps.items())))
    return steps > 100 and apart > 0


def c_no_step_on_atom(broken=False):
    """Removing the unit pair at an atom of weight >= unit leaves a positive measure: q_n <= 1 throughout,
    with q_n < 1 while the remaining measure still has more atoms than the tower's size."""
    ch = UNIT if not broken else GEN
    for x in ch.x:
        f = ch.flux(x)
        q = Fr(0)
        for n in range(1, 2 * ch.M + 1):
            q += f[n]
            if n <= 2 * ch.M - 2 and not q < 1:
                return False
            if n >= 2 * ch.M - 1 and q != 1:
                return False
    return True


# ------------------------------------------------------------------ Propositions 8, 10, Theorem 9: reciprocal fluxes
def c_second_kind(broken=False):
    """rho_n from the recurrence = integral of (pi_n(z) - pi_n(t))/(z - t); Wronskian pi_(n-1) rho_n - pi_n rho_(n-1) = h_(n-1)."""
    for ch in CHAINS.values():
        for z in (Fr(3, 4), Fr(2, 9), Fr(-5, 7)):
            for n in range(0, 2 * ch.M + 1):
                p = ch.pi[n]
                direct = ch.integral(lambda t: (pev(p, z) - pev(p, t)) / (z - t))
                if pev(ch.rho[n], z) != direct:
                    return False
            for n in range(1, 2 * ch.M + 1):
                wr = pev(ch.pi[n - 1], z) * pev(ch.rho[n], z) - pev(ch.pi[n], z) * pev(ch.rho[n - 1], z)
                if wr != (ch.h[n - 1] if not broken else ch.h[min(n, 2 * ch.M - 1)]):
                    return False
    return True


def c_reciprocal_partial(broken=False):
    """sum_(k<=n) 1/f_k = rho_n(a) / (a pi_n(a))."""
    for ch in CHAINS.values():
        for a in PROBES:
            if not nonvanishing(ch, a):
                continue
            f = ch.flux(a)
            run = Fr(0)
            for n in range(1, 2 * ch.M + 1):
                run += 1 / f[n]
                rhs = pev(ch.rho[n], a) / (a * pev(ch.pi[n], a))
                if broken:
                    rhs *= a
                if run != rhs:
                    return False
    return True


def c_reciprocal_total(broken=False):
    """Over the whole (finite) chain: sum_k 1/f_k = (1/a) integral dtau/(a - t) = sum_j 2 w_j/(a^2 - x_j^2):
    the masses w_j enter, so a multiple atom is counted with its multiplicity."""
    for name, ch in CHAINS.items():
        for a in PROBES:
            if not nonvanishing(ch, a):
                continue
            total = sum(1 / v for v in ch.flux(a)[1:])
            if total != ch.integral(lambda t: 1 / (a - t)) / a:
                return False
            if broken:
                rhs = sum(x * x / (a * a - x * x) for x in ch.x)          # twin: every atom counted once
            else:
                rhs = sum(2 * w / (a * a - x * x) for x, w in zip(ch.x, ch.w))
            if name == "multiple" and total != rhs:
                return False
    return True


def c_gauss_node(broken=False):
    """At a zero z of pi_n: f_n = f_(n+1) = 0 and q_(n-1) = q_n (= q_(n+1)) = (z^2/2) / (Gauss weight).
    Checked at n = 2M, where the zeros are the atoms (rational) and the Gauss weights are the masses w_j.
    At the other orders the zeros are irrational; there the statement is the identity
    q_n + q_(n-1) = a^2 K_n(a, a) of the check T3iii+ read at a zero."""
    for ch in POSITIVE.values():
        n = 2 * ch.M
        for x, w in zip(ch.x, ch.w):
            f = ch.flux(x)
            if f[n] != 0:
                return False
            qa, qb = ch.q_hankel(x, n - 1), ch.q_hankel(x, n)
            want = (x * x / 2) / w if not broken else (x * x) / w
            if qa != qb or qa != want:
                return False
    return True


def c_node_masses(broken=False):
    """Total Gauss mass h_0 against total unit mass of the nodes: sum of squares of the zeros of pi_n is
    2 sum_(k<n) b_k (from the coefficient of t^(n-2)), so sum over positive nodes of (2 lambda - z^2) is
    h_0 - sum_(k<n) b_k.  At the end of a finite chain: sum_k b_k = sum_j x_j^2, whatever the weights, which
    equals h_0 exactly when every weight is the unit x_j^2/2."""
    for name, ch in POSITIVE.items():
        for n in range(2, 2 * ch.M + 1):
            p = ch.pi[n]
            if -p[n - 2] != sum(ch.b[1:n]):              # e_2 of the zeros = -(1/2) sum z^2
                return False
        tot = sum(ch.b[1:])
        if tot != sum(x * x for x in ch.x):
            return False
        equal_h0 = tot == ch.h[0]
        unit_weights = all(w == x * x / 2 for x, w in zip(ch.x, ch.w))
        if broken:
            if not equal_h0:                              # twin: "the sum rule holds for every weighting"
                return False
        elif equal_h0 != unit_weights:
            return False
    return True


def c_truncated_determinant(broken=False):
    """D_n(z) = det(I - z J_n) by d_n = d_(n-1) - z^2 b_(n-1) d_(n-2); at n = 2M it is prod_j (1 - z^2 x_j^2),
    each atom once whatever its mass; and it is z^n pi_n(1/z)."""
    for name, ch in POSITIVE.items():
        mult = (2, 1, 3, 1, 1, 1)
        for z in (Fr(1), Fr(3, 2), Fr(-7, 3), Fr(10)):
            dm, dn = Fr(1), Fr(1)
            for n in range(2, 2 * ch.M + 1):
                dm, dn = dn, dn - z * z * ch.b[n - 1] * dm
                if dn != z ** n * pev(ch.pi[n], 1 / z):
                    return False
            prod = Fr(1)
            for j, x in enumerate(ch.x):
                e = mult[j] if (broken and name == "multiple") else 1
                prod *= (1 - z * z * x * x) ** e
            if dn != prod:
                return False
    return True


def c_resolvent_trace(broken=False):
    """Trace of the resolvent of the even block: Tr (X0 - J^2|even)^(-1) = sum_j 1/(X0 - x_j^2), each atom
    once whatever its mass (monic form of the block; same spectrum)."""
    for name, ch in POSITIVE.items():
        M = ch.M
        b = ch.b + [Fr(0)]
        E = [[Fr(0)] * M for _ in range(M)]
        for k in range(M):
            E[k][k] = (b[2 * k] if k >= 1 else Fr(0)) + (b[2 * k + 1] if 2 * k + 1 <= 2 * M - 1 else Fr(0))
            if k + 1 < M:
                E[k][k + 1] = Fr(1)
                E[k + 1][k] = b[2 * k + 1] * b[2 * k + 2]
        mult = (2, 1, 3, 1, 1, 1)
        for X0 in (Fr(1), Fr(1, 50), Fr(-2, 3)):
            R = inverse([[(X0 if i == j else 0) - E[i][j] for j in range(M)] for i in range(M)])
            tr = sum(R[i][i] for i in range(M))
            rhs = sum((mult[j] if (broken and name == "multiple") else 1) / (X0 - x * x) for j, x in enumerate(ch.x))
            if tr != rhs:
                return False
    return True


def c_cauchy_schwarz(broken=False):
    """Above the support every flux is positive and the step is at most ceil(sqrt(L)), L = sum_j 2w_j/(a^2-x_j^2)."""
    tested = 0
    for ch in POSITIVE.values():
        for a in [Fr(k, 100) for k in range(51, 140, 3)]:
            f = ch.flux(a)
            if any(v <= 0 for v in f[1:]):
                return False
            L = sum(2 * w / (a * a - x * x) for x, w in zip(ch.x, ch.w))
            if broken:
                L = L / 4
            q = Fr(0)
            nstar = None
            for n in range(1, 2 * ch.M + 1):
                q += f[n]
                if q >= 1:
                    nstar = n
                    break
            # ceil(sqrt(L)) for rational L: least integer c with c^2 >= L
            c = isqrt(L.numerator // L.denominator)
            while Fr(c * c) < L:
                c += 1
            if c > 2 * ch.M:
                continue
            tested += 1
            if nstar is None or nstar > c:
                return False
    return tested > 30


# ------------------------------------------------------------------ Theorem 11 and Corollary 12: the site-cut count
def green(ch, n, a):
    """<delta_n, (a - J)^(-1) delta_n> = integral of P_n^2 dtau/(a - t) = integral pi_n^2 dtau/(a - t) / h_n."""
    return ch.integral(lambda t: pev(ch.pi[n], t) ** 2 / (a - t)) / ch.h[n]


def right_block_count(ch, n, a):
    """Eigenvalues above a of the chain on the sites n+1 .. 2M-1 (Sturm count of its own monic sequence);
    None if a is one of its eigenvalues."""
    last = 2 * ch.M - 1
    if n + 1 > last:
        return 0
    r = [Fr(1), a]
    for k in range(n + 2, last + 1):
        r.append(a * r[-1] - ch.b[k] * r[-2])
    if r[-1] == 0:
        return None
    return sign_changes(r)


def c_site_cut(broken=False):
    """K = (zeros of pi_n above a) + (eigenvalues above a of the chain beyond site n) + [G_n(a) < 0],
    and G_n(a) = a P_n(a)^2 * sum_(k>n) 1/f_k."""
    tested = bits = 0
    for ch in POSITIVE.values():
        for a in PROBES:
            if a in ch.x or not nonvanishing(ch, a):
                continue
            f = ch.flux(a)
            K = ch.K(a)
            for n in range(0, 2 * ch.M):
                t = right_block_count(ch, n, a)
                if t is None:
                    continue
                z = sum(1 for k in range(1, n + 1) if f[k] < 0)
                G = green(ch, n, a)
                rem = sum(1 / f[k] for k in range(n + 1, 2 * ch.M + 1))
                if G != a * pev(ch.pi[n], a) ** 2 / ch.h[n] * rem:
                    return False
                g = 1 if G < 0 else 0
                if broken:
                    g = 0
                bits += 1 if G < 0 else 0
                tested += 1
                if z + t + g != K:
                    return False
    c_site_cut.counts = (tested, bits)
    return tested > 400 and bits > 20


def c_site_weights(broken=False):
    """Weights of the site-n spectral measure: p_j = 2 w_j P_n(x_j)^2 for the pair +-x_j (the residue of
    G_n at x_j alone is half of it); sum_j p_j = 1 and G_n(a) = a sum_j p_j / (a^2 - x_j^2)."""
    for ch in POSITIVE.values():
        for n in range(2 * ch.M):
            res = [w * pev(ch.pi[n], x) ** 2 / ch.h[n] for x, w in zip(ch.x, ch.w)]      # residue at +x_j
            p = [(1 if broken else 2) * r for r in res]
            if sum(p) != 1:
                return False
            for a in PROBES[:5]:
                if a in ch.x:
                    continue
                if green(ch, n, a) != a * sum(pj / (a * a - x * x) for pj, x in zip(p, ch.x)):
                    return False
    return True


def c_first_site_zero(broken=False):
    """L(a) = 0 exactly on the spectrum of the chain with its first site removed: the numerator of
    rho_(2M)/pi_(2M) is h_0 times the characteristic polynomial of the sites 1 .. 2M-1."""
    for ch in POSITIVE.values():
        last = 2 * ch.M - 1
        start = 1 if not broken else 2
        r = [[Fr(1)], [Fr(0), Fr(1)]]
        for k in range(start + 1, last + 1):
            r.append(padd(pshift(r[-1]), pscale(r[-2], -ch.b[k])))
        char = pscale(r[-1], ch.h[0])
        if ptrim(char) != ptrim(ch.rho[2 * ch.M]):
            return False
    return True


# ------------------------------------------------------------------ the coefficient reading of the same removed atom
def c_partial_products(broken=False):
    """Coefficient k of prod_j (1 + X_j z)/(1 + Y z) = (-Y)^k times the k-th partial sum of
    prod_j (1 - X_j/Y) expanded in powers of 1/Y."""
    for ch in POSITIVE.values():
        X = [x * x for x in ch.x]
        e = [Fr(1)]
        for v in X:
            e = [(e[i] if i < len(e) else 0) + (v * e[i - 1] if i >= 1 else 0) for i in range(len(e) + 1)]
        for a in PROBES[:6]:
            Y = a * a
            c = Fr(1)
            for k in range(1, len(e) + 4):
                ek = e[k] if k < len(e) else Fr(0)
                c = ek - Y * c
                part = sum((e[i] if i < len(e) else 0) * (-1 / Y) ** i for i in range(k + 1))
                sign = (-Y) ** k if not broken else Y ** k
                if c != sign * part:
                    return False
            full = Fr(1)
            for v in X:
                full *= 1 - v / Y
            if part != full:
                return False
    return True


CHECKS = [
    ("P1a", c_factorization, "full Hankel determinant = product of the two tower determinants (sizes ceil, floor)"),
    ("P1b", c_norms, "pi_n is orthogonal, of parity (-1)^n, with norm h_n = pivots of towers 0 and 1 taken alternately"),
    ("P1c", c_last_polynomial, "the chain of a finite measure ends at pi_(2M), which vanishes on the atoms"),
    ("P1d", c_square_split, "the square of the chain splits over even and odd sites into the Jacobi matrices of the two towers"),
    ("R2", c_s_fraction, "Stieltjes continued fraction with coefficients b_n = Stieltjes transform of the even half"),
    ("T3i", c_q_parity_sum, "q_n = Y^(1+s) u^T H^-1 u is the sum of site populations of parity n - 1 below n"),
    ("T3ii", c_site_is_two_bonds, "f_n + f_(n+1) = a^2 pi_n(a)^2 / h_n, f_1 = s_0"),
    ("T3iii", c_flux_is_increment, "q_n - q_(n-1) = f_n and q_n = sum of the fluxes"),
    ("T3iii+", c_christoffel_sum, "q_n + q_(n-1) = a^2 K_n(a,a); alternating sum = Christoffel-Darboux at (a,-a)"),
    ("T3iv", c_determinant_update, "tower determinant after removing the unit pair = determinant times (1 - q_n)"),
    ("C4", c_isolated_reversals, "a negative flux is isolated and both neighbours exceed their site populations"),
    ("T5", c_sturm, "negative fluxes through order n = zeros of pi_n above a (independent Sturm chain)"),
    ("T6", c_count_atoms, "reversals never exceed, and at the end equal, the number of atoms above a"),
    ("P7abc", c_step, "step and the order at which each tower fails, against exact leading minors"),
    ("P7d", c_no_step_on_atom, "no step when the removed unit pair sits on an atom of unit weight"),
    ("P8a", c_second_kind, "second-kind polynomials and the Wronskian pi_(n-1) rho_n - pi_n rho_(n-1) = h_(n-1)"),
    ("P8b", c_reciprocal_partial, "sum of reciprocal fluxes through n = rho_n(a) / (a pi_n(a))"),
    ("T9/T15i", c_reciprocal_total, "sum of all reciprocal fluxes = (1/a) Stieltjes transform, masses (multiplicities) included"),
    ("P10a", c_gauss_node, "at a zero of pi_n: q_(n-1) = q_n = (z^2/2) / Gauss weight"),
    ("P10d/T15iii", c_node_masses, "sum of z^2 over nodes = 2 sum b_k; sum of all b_k = sum x_j^2; equals h_0 only for unit weights"),
    ("P10c/T15iv", c_truncated_determinant, "det(I - z J_n) by recurrence; at the end prod (1 - z^2 x_j^2), each atom once"),
    ("T11a", c_site_cut, "site-cut count K = z_n + t_n + g_n and the remaining reciprocal flux"),
    ("T11b", c_site_weights, "site-n spectral weights: pair weight 2 w_j P_n(x_j)^2 sums to 1 (single residue is half)"),
    ("C12a", c_first_site_zero, "numerator of the reciprocal-flux total = characteristic polynomial of the chain without its first site"),
    ("C12b", c_cauchy_schwarz, "above the support: all fluxes positive and step <= ceil(sqrt(L))"),
    ("T15v", c_resolvent_trace, "resolvent trace of the even block = sum 1/(X0 - x_j^2), each atom once"),
    ("R16", c_partial_products, "coefficients of prod(1 + X_j z)/(1 + Y z) are (-Y)^k times partial sums of prod(1 - X_j/Y)"),
]

if __name__ == "__main__":
    for tag, fn, msg in CHECKS:
        report(tag, fn(False), fn(True), msg)
    st = getattr(c_step, "counts", None)
    sc = getattr(c_site_cut, "counts", None)
    if st:
        print(f"   P7abc detail: {st[0]} places with a step; towers fail at consecutive orders at {st[1]}, apart at {st[2]}"
              f" (orders between the two failures, where the second is within the chain: {st[3]})")
    if sc:
        print(f"   T11a detail: {sc[0]} place-order combinations; site bit 1 at {sc[1]}")
    print(f"{sum(RESULTS)} of {len(RESULTS)} checks pass (each = statement holds and its broken twin fails)")
    if all(RESULTS):
        print("ALL EXACT CHECKS PASSED")
        sys.exit(0)
    sys.exit(1)
