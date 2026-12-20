# Upstream CAS Audit & PR Brief (`B3-SYMPY-CONFLUENT`): Division-Free Confluent Cauchy–Jacobi Pole Recovery & Essential Index Splitting

> **Target Ecosystems:** `sympy/sympy` (`sympy.polys.polyfuncs` / `sympy.polys.numberfields`) and `mpmath/mpmath`
> **Source Demonstrators (Verified Standalone in Empty Dir):**
> - [coalescing_nodes_divided_differences.py](../verify/coalescing_nodes_divided_differences.py) (`PASS` standalone)
> - `demonstrators/prime_constants_lenses_and_ideal_splitting.py` in the companion `dossiers` repository (`PASS` standalone)

---

## 1. Live API Gap Audit (`mpmath 1.4.1` & `SymPy`)

| Capability | Existing Upstream Coverage | Verified Gap / Surgical Contribution |
| :--- | :--- | :--- |
| **Single-point Padé approximant** | `mpmath.pade` exists (floating-point / single-point Taylor series only) | **Gap:** Neither `mpmath` nor `sympy.polys` provides **multi-point confluent / Hermite divided-difference rational pole inversion** over exact `QQ` (`Leibniz–Hankel` annihilation `sum D_s Q * D_{r-s} R = 0`) that unifies distinct nodes, Hermite jets, and fully coalesced nodes with zero $0/0$ cancellation. |
| **Division-free polynomial divided differences** | Classical Newton table divides by `(x_j - x_i)` (`0/0` at coalescing nodes) | **Surgical addition (~25 LOC):** Carl de Boor complete homogeneous symmetric expansion `D_r P(X_0..X_r) = sum_{n >= r} c_n h_{n-r}(X_0..X_r)` works over any commutative ring (`ZZ`, `QQ`, `GF(p)`) with **zero divisions**. |
| **Dedekind–Kummer prime ideal splitting at essential index divisors** | `sympy.polys.numberfields.primes.prime_decomp` already handles non-monogenic / essential index divisors via round-2 / Cohen Algorithm 6.2.9 | **Honest PR Pivot:** Do **NOT** pitch Dedekind's 1878 cubic (`x^3 + x^2 - 2x + 8` at `p = 2`) as missing in `SymPy` — verify against `sympy.polys.numberfields.primes` first. Instead, lead with **(a) `confluent_divided_difference` + `rational_pole_invert_confluent`** (clear genuine gap in `sympy.polys` & `mpmath`) and **(b) `{0, 1}` cyclotomic divided-difference classifier `Q_n(X) = (Phi_n(X) - Phi_n(1))/(X - 1)`** as an optional educational/number-theory utility. |

---

### When the degrees themselves have not been discerned

For degree bounds $p,q\ge0$, the observed Taylor coefficients $y_{z,k}=R^{(k)}(z)/k!$ at each actual node $z$ with multiplicity $m_z$ give homogeneous **linear** equations in candidate $P,Q$:
 
$$D_kP(z)=\sum_{\ell=0}^k D_\ell Q(z)y_{z,k-\ell},\qquad 0\le k<m_z.$$

Here $D_kP(z)$ is the Taylor coefficient of the polynomial at $z$, not a divided difference with repeated denominators. Suppose $\sum_z m_z\ge p+q+1$ and a genuine $P_*/Q_*$ of degrees at most $p,q$ is defined at every node. For any nonzero solution the polynomial $PQ_*-P_*Q$ vanishes at every node with at least its observed multiplicity, while its degree is at most $p+q$. It is zero identically. A nonzero solution cannot have $Q=0$, since then $P$ alone has more zeros than its degree. Thus the homogeneous solution space may be multidimensional but **every** nonzero solution represents the same rational function after cancelling common factors. It need not have degree exactly $q$. Return that reduced expression and validate that it is defined and matches every jet; if no nonzero solution or validation fails, the record is incompatible with the bounds. This proves uniqueness and sufficiency of the validation without assuming that the unreduced denominator has no zeros at the sampled nodes.

A direct exact implementation, \`rational_interpolate_bounded_jets\` in [the existing demonstrator](../verify/coalescing_nodes_divided_differences.py), uses rectangular rational row reduction, polynomial cancellation, and a final independent jet check. A true degree-(1,2) law can be recovered with degree bounds (3,4) from mixed distinct and repeated nodes even though the monic fixed-degree system has redundant polynomial factors. Polynomials, constants and zero fall under the same calculation. This extends the fixed-degree confluent proposal rather than claiming that a failure of its square system is itself a pole. No upstream pull request is made without the existing review gate.

### Positive support without a supplied pole count

A positive Stieltjes scene $R(x)=\int (x+\lambda)^{-1}d\mu(\lambda)$ on $\lambda\ge0$ permits unknown, even infinite support. Read consecutive Taylor jets $y_{i,k}=R^{(k)}(x_i)/k!$ at arbitrary positive nodes $x_i$, with multiplicities $n_i$ and $N=\sum_i n_i$. Let $Q(\lambda)=\prod_i(\lambda+x_i)^{n_i}$ and $Q_i=Q/(\lambda+x_i)^{n_i}$. The first $N$ polynomial moments of $d\rho=d\mu/Q$ are

$$s_r=\sum_i\sum_{k=0}^{n_i-1}(-1)^k y_{i,k}\,
D_{n_i-1-k}\left(\lambda^r/Q_i(\lambda)\right)\big|_{\lambda=-x_i},
\qquad 0\le r<N.$$

The partial fraction expansion of $\lambda^r/Q$ has these local Taylor coefficients: subtract all the principal parts and the remaining proper rational function has no poles, hence is zero. The original normalized derivatives equal $(-1)^k\int(\lambda+x_i)^{-k-1}d\mu$, by differentiation under the integral (positive nodes bound each derivative by a constant times the finite original integral). Substitution proves the formula even at repeated nodes. It reduces to the [arbitrary distinct-node identity](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md#an-unknown-positive-stieltjes-support-can-be-read-from-arbitrary-sampling-locations).

For $h=\lfloor(N+1)/2\rfloor$, the matrix $(s_{i+j})_{i,j<h}$ has rank equal to the support size whenever deficient, because its kernel consists of polynomials vanishing on the actual positive support. The first zero Gram pivot gives the minimum-degree monic annihilating polynomial. For rational roots, solve the Vandermonde moment equations for weights of $\rho$, multiply by $Q(\lambda)$ to obtain weights of $\mu$, and check every original derivative. A positive finite fit of fewer than $h$ atoms is unique among **all** positive measures, without a competitor support bound. A full-rank moment matrix by itself does not establish feasibility. An annihilator with nonrational roots requires real-root/weight validation before a positive support can be claimed.

The existing demonstrator's \`positive_stieltjes_support\` implements precisely this with rational arithmetic and actual mixed or repeated observations. It also corrects the rational-root extractor so that a root at zero cannot hide other nonzero rational roots. The classical [rational moment problem](https://lirias.kuleuven.be/1946219) supplies context; the present return is an exact, implementable certificate in the actual confluent reading scene.

## 2. Minimal PR Plan (Zero Jargon, Classical Citations Only)

1. **PR-1 (`sympy/sympy` `sympy.polys.polyfuncs`):** Add `divided_difference_poly(f, nodes)` using `complete_homogeneous_h` (citing Carl de Boor, *Surveys in Approximation Theory* 2005) — ~25 lines, exact over `ZZ`/`QQ`, zero `0/0` division when nodes coalesce.
2. **PR-2 (`sympy/sympy` or `mpmath`):** Add `confluent_rational_interpolate(nodes, jets, p, q)` solving the exact `q x q` Leibniz–Hankel system for monic denominator `Q(x)` and numerator `P(x)` over `QQ` (unifying Cauchy rational interpolation and Padé approximation in one ~60-line function).
3. **Human/Env Gate Before Opening PR:** Install `sympy` dev branch in a local venv, inspect `sympy/polys/polyfuncs.py` and `sympy/polys/numberfields/primes.py` directly, and run `pytest sympy/polys/` so the PR conforms 100% to `DomainMatrix` conventions.
