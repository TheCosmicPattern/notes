# notes — Self-Contained Tier-II Mathematical Notes & Exact Verifiers

> **Status: draft working form.** Each note in this repository is a standalone Tier-II result: complete in itself, stating every hypothesis up front, and accompanied by a zero-float or standard-library exact verifier (plus failing twins where noted). Tier-IV / unvalidated lines are excluded here.

## Verify All Notes

```bash
make verify   # compile all 8 LaTeX sources with tectonic and run every exact Python verifier
```

Alternatively run compilation or exact verification separately:

```bash
make pdf      # compile tex/*.tex -> build/*.pdf via tectonic
make check    # run all 10 standalone Python verifiers under python3 -B
```

Requires only `tectonic` (for PDF compilation) and Python 3 (standard library only — zero external packages).

---

## Inventory of Standalone Notes (Tier II)

| Note | LaTeX / Code | Exact Verifier (`verify/`) | Result Summary & Footing |
| :--- | :--- | :--- | :--- |
| **U1 + U5: Obstruction Persistence & Gram Threshold** | [`tex/obstruction_persistence_and_gram_phase.tex`](tex/obstruction_persistence_and_gram_phase.tex) | [`verify_notes_exact.py`](verify/verify_notes_exact.py), [`verify_obstruction_transfer_exact.py`](verify/verify_obstruction_transfer_exact.py) | **unconditional**: Separates coboundary / non-trivial cohomology / negative inertia; $3 \times 3$ Hermitian Gram threshold $r \le 1/2$; signed rank-one inertia update |
| **U3: Stieltjes–Jacobi Chain Identities** | [`tex/stieltjes_jacobi_chain_identities.tex`](tex/stieltjes_jacobi_chain_identities.tex) | [`verify_chain_identities_exact.py`](verify/verify_chain_identities_exact.py) | **identities unconditional**; $\Xi$ read-outs explicitly conditioned on Hypothesis (P) |
| **U6 + F1: Honda Valuation & Fixed-Tile Exclusion** | [`tex/honda_valuation_and_fixed_tile_exclusion.tex`](tex/honda_valuation_and_fixed_tile_exclusion.tex) | [`honda_height_h_exact.py`](verify/honda_height_h_exact.py), [`verify_obstruction_transfer_exact.py`](verify/verify_obstruction_transfer_exact.py) | **unconditional** (self-contained: proves vertical-progression nonvanishing directly in Lemma~6 with no external input); exact $v_p(c_{1+mq}) = m(p^h-p)/(p-1)$ |
| **Obstruction Calculus & $V_4$ Syzygies** | [`tex/obstruction_calculus_and_finite_witnesses.tex`](tex/obstruction_calculus_and_finite_witnesses.tex) | [`verify_obstruction_calculus_exact.py`](verify/verify_obstruction_calculus_exact.py) | **unconditional**: Exact residual transport cocycle, differential cancellation, $V_4$ joint-image functionals |
| **Collatz Continuation & Involution Duality** | [`tex/collatz_continuation_duality_and_order.tex`](tex/collatz_continuation_duality_and_order.tex) | [`verify_collatz_duality_and_order_exact.py`](verify/verify_collatz_duality_and_order_exact.py) | **unconditional**: All-scope $w^r$ integer descent, $T_{3,q} + \overline{T}_q = 2I \iff q=1$, pure-order inversions |
| **D2: Pure-Order Downward Inversions & Carrier Collapse** | [`tex/D2_Carrier_Bias_Order_Note.tex`](tex/D2_Carrier_Bias_Order_Note.tex) | [`verify_two_sided_ladder.py`](verify/verify_two_sided_ladder.py) | **unconditional**: Carrier-projection theorem separating intrinsic order inversions from radix/modulus aliasing |
| **E2: Infinite-Fock Thermal Bose–Fermi Equivalence** | [`tex/E2_Bose_Fermi_QEC_Letter.tex`](tex/E2_Bose_Fermi_QEC_Letter.tex) ([brief](notes/E2_BOSE_FERMI_LETTER_BRIEF.md)) | [`boson_fermion_stabilizer_and_symplectic_pauli.py`](verify/boson_fermion_stabilizer_and_symplectic_pauli.py) | **unconditional** under stated diagonal thermal product state boundary; eliminates odd-cutoff $N_{\max}$ bias |
| **E3: Cographic Cut-Distance SLAM Fault Isolation** | [`tex/E3_Cographic_Holonomy_SLAM_Letter.tex`](tex/E3_Cographic_Holonomy_SLAM_Letter.tex) ([brief](notes/E3_SLAM_HOLONOMY_BRIEF.md)) | [`nonabelian_gauge_holonomy_and_cographic_faults.py`](verify/nonabelian_gauge_holonomy_and_cographic_faults.py) | **unconditional**: Syndrome-first projection isolates up to $\lfloor(\lambda(G)-1)/2\rfloor$ faults without $L^2$ smearing |
| **B1: Rectangular BBP Shrinkage Drop-in** | [`notes/nordic_rectangular_bbp_shrink.m`](notes/nordic_rectangular_bbp_shrink.m) | [`notes/test_nordic_rectangular_bbp_shrink.m`](notes/test_nordic_rectangular_bbp_shrink.m) | **unconditional** (MATLAB/Octave drop-in for NORDIC MRI denoising) |
| **B3: Confluent Cauchy–Jacobi & Cyclotomic Shunts** | [`notes/B3_SYMPY_CONFLUENT_AUDIT.md`](notes/B3_SYMPY_CONFLUENT_AUDIT.md) | [`coalescing_nodes_divided_differences.py`](verify/coalescing_nodes_divided_differences.py) | **unconditional**: Divided-difference Leibniz–Hankel pole inversion & cyclotomic gap classifiers |

---

## Licence & Attribution

Apache-2.0 ([`LICENSE`](LICENSE)). See [`NOTICE`](NOTICE), [`CITATION.cff`](CITATION.cff), [`AI_USE.md`](AI_USE.md), [`CONTRIBUTING.md`](CONTRIBUTING.md), and [`SECURITY.md`](SECURITY.md).
