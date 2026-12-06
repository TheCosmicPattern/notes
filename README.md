# notes — Applied Engineering Letters & Standalone Verification Notes

> **Status: public working release.** Each letter or note in this repository is a self-contained applied engineering or standalone verification note complementing [`dossiers`](https://github.com/TheCosmicPattern/dossiers) and [`exact-residuals`](https://github.com/TheCosmicPattern/exact-residuals), stating every hypothesis up front and accompanied by a zero-float, standard-library exact verifier (plus explicit failing twins where noted). Pure-theory foundations are hosted in `relational-distinction`.

## Verify All Notes

```bash
make verify   # compile all 3 LaTeX letters with tectonic and run all 4 exact Python verifiers
```

Alternatively run compilation or exact verification separately:

```bash
make pdf      # compile tex/*.tex -> build/*.pdf via tectonic
make check    # run all 4 standalone Python verifiers under python3 -B
```

Requires only `tectonic` (for PDF compilation) and Python 3 (standard library only — zero external packages).

---

## Inventory of Applied Engineering Letters & Standalone Notes

| Note | LaTeX / Code | Exact Verifier (`verify/`) | Result Summary & Footing |
| :--- | :--- | :--- | :--- |
| **D2: Pure-Order Downward Inversions & Carrier Collapse** | [`tex/D2_Carrier_Bias_Order_Note.tex`](tex/D2_Carrier_Bias_Order_Note.tex) | [`verify_two_sided_ladder.py`](verify/verify_two_sided_ladder.py) | **unconditional**: Carrier-projection theorem separating intrinsic order inversions from radix/modulus aliasing |
| **E2: Infinite-Fock Thermal Bose–Fermi Equivalence** | [`tex/E2_Bose_Fermi_QEC_Letter.tex`](tex/E2_Bose_Fermi_QEC_Letter.tex) ([brief](notes/E2_BOSE_FERMI_LETTER_BRIEF.md)) | [`boson_fermion_stabilizer_and_symplectic_pauli.py`](verify/boson_fermion_stabilizer_and_symplectic_pauli.py) | **unconditional** under stated diagonal thermal product state boundary; eliminates odd-cutoff $N_{\max}$ bias |
| **E3: Cographic Cut-Distance SLAM Fault Isolation** | [`tex/E3_Cographic_Holonomy_SLAM_Letter.tex`](tex/E3_Cographic_Holonomy_SLAM_Letter.tex) ([brief](notes/E3_SLAM_HOLONOMY_BRIEF.md)) | [`nonabelian_gauge_holonomy_and_cographic_faults.py`](verify/nonabelian_gauge_holonomy_and_cographic_faults.py) | **unconditional**: Syndrome-first projection isolates up to $\lfloor(\lambda(G)-1)/2\rfloor$ faults without $L^2$ smearing |
| **B1: Rectangular BBP Shrinkage Drop-in** | [`notes/nordic_rectangular_bbp_shrink.m`](notes/nordic_rectangular_bbp_shrink.m) | [`notes/test_nordic_rectangular_bbp_shrink.m`](notes/test_nordic_rectangular_bbp_shrink.m) | **unconditional** (MATLAB/Octave drop-in for NORDIC MRI denoising) |
| **B3: Confluent Cauchy–Jacobi & Cyclotomic Shunts** | [`notes/B3_SYMPY_CONFLUENT_AUDIT.md`](notes/B3_SYMPY_CONFLUENT_AUDIT.md) | [`coalescing_nodes_divided_differences.py`](verify/coalescing_nodes_divided_differences.py) | **unconditional**: Divided-difference Leibniz–Hankel pole inversion & cyclotomic gap classifiers |

---

## Licence & Attribution

Apache-2.0 ([`LICENSE`](LICENSE)). See [`NOTICE`](NOTICE), [`CITATION.cff`](CITATION.cff), [`AI_USE.md`](AI_USE.md), [`CONTRIBUTING.md`](CONTRIBUTING.md), and [`SECURITY.md`](SECURITY.md).

## Open-Source & Iterative

*"The universe is open source now."* This repository is maintained like living open-source software — iterated continuously in the open as new tests, proofs, and refinements turn up, rather than waiting for a final static paper. You are welcome to use, fork, or build on anything here; if you do, linking back and feeding findings, counterexamples, or improvements back in helps make the shared work better for everyone.
