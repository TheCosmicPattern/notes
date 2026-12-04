# Upstream CAS Audit & PR Brief (`B3-SYMPY-CONFLUENT`): Division-Free Confluent Cauchy–Jacobi Pole Recovery & Essential Index Splitting

> **Target Ecosystems:** `sympy/sympy` (`sympy.polys.polyfuncs` / `sympy.polys.numberfields`) and `mpmath/mpmath`
> **Source Demonstrators (Verified Standalone in Empty Dir):**
> - [coalescing_nodes_divided_differences.py](../demonstrators/coalescing_nodes_divided_differences.py) (`PASS` standalone in `670.6 ms`)
> - [prime_constants_lenses_and_ideal_splitting.py](../demonstrators/prime_constants_lenses_and_ideal_splitting.py) (`PASS` standalone in `119.8 ms`)

---

## 1. Live API Gap Audit (`mpmath 1.4.1` & `SymPy`)

| Capability | Existing Upstream Coverage | Verified Gap / Surgical Contribution |
| :--- | :--- | :--- |
| **Single-point Padé approximant** | `mpmath.pade` exists (floating-point / single-point Taylor series only) | **Gap:** Neither `mpmath` nor `sympy.polys` provides **multi-point confluent / Hermite divided-difference rational pole inversion** over exact `QQ` (`Leibniz–Hankel` annihilation `sum D_s Q * D_{r-s} R = 0`) that unifies distinct nodes, Hermite jets, and fully coalesced nodes with zero $0/0$ cancellation. |
| **Division-free polynomial divided differences** | Classical Newton table divides by `(x_j - x_i)` (`0/0` at coalescing nodes) | **Surgical addition (~25 LOC):** Carl de Boor complete homogeneous symmetric expansion `D_r P(X_0..X_r) = sum_{n >= r} c_n h_{n-r}(X_0..X_r)` works over any commutative ring (`ZZ`, `QQ`, `GF(p)`) with **zero divisions**. |
| **Dedekind–Kummer prime ideal splitting at essential index divisors** | `sympy.polys.numberfields.primes.prime_decomp` already handles non-monogenic / essential index divisors via round-2 / Cohen Algorithm 6.2.9 | **Honest PR Pivot:** Do **NOT** pitch Dedekind's 1878 cubic (`x^3 + x^2 - 2x + 8` at `p = 2`) as missing in `SymPy` — verify against `sympy.polys.numberfields.primes` first. Instead, lead with **(a) `confluent_divided_difference` + `rational_pole_invert_confluent`** (clear genuine gap in `sympy.polys` & `mpmath`) and **(b) `{0, 1}` cyclotomic divided-difference classifier `Q_n(X) = (Phi_n(X) - Phi_n(1))/(X - 1)`** as an optional educational/number-theory utility. |

---

## 2. Minimal PR Plan (Zero Jargon, Classical Citations Only)

1. **PR-1 (`sympy/sympy` `sympy.polys.polyfuncs`):** Add `divided_difference_poly(f, nodes)` using `complete_homogeneous_h` (citing Carl de Boor, *Surveys in Approximation Theory* 2005) — ~25 lines, exact over `ZZ`/`QQ`, zero `0/0` division when nodes coalesce.
2. **PR-2 (`sympy/sympy` or `mpmath`):** Add `confluent_rational_interpolate(nodes, jets, p, q)` solving the exact `q x q` Leibniz–Hankel system for monic denominator `Q(x)` and numerator `P(x)` over `QQ` (unifying Cauchy rational interpolation and Padé approximation in one ~60-line function).
3. **Human/Env Gate Before Opening PR:** Install `sympy` dev branch in a local venv, inspect `sympy/polys/polyfuncs.py` and `sympy/polys/numberfields/primes.py` directly, and run `pytest sympy/polys/` so the PR conforms 100% to `DomainMatrix` conventions.
