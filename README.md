# notes — Applied Engineering Letters & Standalone Verification Notes

**Why this exists:** Technical papers and engineering notes routinely drift from the code that supposedly backs them — assumptions get smoothed over in prose, edge cases disappear behind floating-point examples, and duplicated files get counted as independent confirmations. Conservation of claims means a derivation and its exact verifier must travel together byte-for-byte, with failing twins proving what breaks when a hypothesis is dropped.

**Checkable in one command (`make check`, or `make verify` with `tectonic`):** five self-contained technical letters paired directly with zero-float, standard-library Python/Octave verifiers and failing twins:

- **Five executable results:** unrestricted pure-order halving uniqueness and radix/modulus carrier collapse (`D2`), infinite-Fock thermal Bose–Fermi equivalence eliminating odd-cutoff bias (`E2`), cographic cut-distance SLAM fault isolation with zero $L^2$ smear (`E3`), rectangular BBP shrinkage drop-in for NORDIC MRI (`B1`), and confluent Cauchy–Jacobi pole inversion at `0/0` coalescing nodes (`B3`).
- **No double-counted confirmations:** nine files here are byte-identical to their home in `dossiers` or `collatz` — tracked explicitly below as *one* shared file rather than two independent checks, with CI failing if bytes ever diverge.

> **Status: public working release.** Complements [`dossiers`](https://github.com/TheCosmicPattern/dossiers), [`collatz`](https://github.com/TheCosmicPattern/collatz), and [`exact-residuals`](https://github.com/TheCosmicPattern/exact-residuals); pure-theory foundations live in [`relational-distinction`](https://github.com/TheCosmicPattern/relational-distinction) and [`axioms`](https://github.com/TheCosmicPattern/axioms).

## Verify All Notes

```bash
make verify   # compile all 3 LaTeX letters with tectonic and run all 4 exact Python verifiers
```

Alternatively run compilation or exact verification separately:

```bash
make pdf      # compile tex/*.tex -> build/*.pdf via tectonic
make check    # run all 4 standalone Python verifiers under python3 -B
# Optional (requires GNU Octave or MATLAB for B1):
octave --no-gui notes/test_nordic_rectangular_bbp_shrink.m
```

Requires only `tectonic` (for PDF compilation) and Python 3 (standard library only — zero external packages); GNU Octave or MATLAB is optional for the B1 drop-in test.

---

## Inventory of Applied Engineering Letters & Standalone Notes

| Note | LaTeX / Code | Exact Verifier (`verify/`) | Result Summary & Footing |
| :--- | :--- | :--- | :--- |
| **D2: Pure-Order Downward Inversions & Carrier Collapse** | [`tex/D2_Carrier_Bias_Order_Note.tex`](tex/D2_Carrier_Bias_Order_Note.tex) | [`verify_two_sided_ladder.py`](verify/verify_two_sided_ladder.py) | **unconditional**: Unrestricted all-map pure-order halving uniqueness (zero affine or odd-monotonicity assumption), $2$-adic complement-carry ruler remark, and radix/modulus carrier-collapse theorem |
| **E2: Infinite-Fock Thermal Bose–Fermi Equivalence** | [`tex/E2_Bose_Fermi_QEC_Letter.tex`](tex/E2_Bose_Fermi_QEC_Letter.tex) ([brief](notes/E2_BOSE_FERMI_LETTER_BRIEF.md)) | [`boson_fermion_stabilizer_and_symplectic_pauli.py`](verify/boson_fermion_stabilizer_and_symplectic_pauli.py) | **unconditional** under stated diagonal thermal product state boundary; eliminates odd-cutoff $N_{\max}$ bias |
| **E3: Cographic Cut-Distance SLAM Fault Isolation** | [`tex/E3_Cographic_Holonomy_SLAM_Letter.tex`](tex/E3_Cographic_Holonomy_SLAM_Letter.tex) ([brief](notes/E3_SLAM_HOLONOMY_BRIEF.md)) | [`nonabelian_gauge_holonomy_and_cographic_faults.py`](verify/nonabelian_gauge_holonomy_and_cographic_faults.py) | **unconditional**: Syndrome-first projection isolates up to $\lfloor(\lambda(G)-1)/2\rfloor$ faults without $L^2$ smearing |
| **B1: Rectangular BBP Shrinkage Drop-in** | [`notes/nordic_rectangular_bbp_shrink.m`](notes/nordic_rectangular_bbp_shrink.m) | [`notes/test_nordic_rectangular_bbp_shrink.m`](notes/test_nordic_rectangular_bbp_shrink.m) | **unconditional** (MATLAB/Octave drop-in for NORDIC MRI denoising) |
| **B3: Confluent Cauchy–Jacobi & Cyclotomic Shunts** | [`notes/B3_SYMPY_CONFLUENT_AUDIT.md`](notes/B3_SYMPY_CONFLUENT_AUDIT.md) | [`coalescing_nodes_divided_differences.py`](verify/coalescing_nodes_divided_differences.py) | **unconditional**: Divided-difference Leibniz–Hankel pole inversion & cyclotomic gap classifiers |

---

## Files shared with other repositories

Nine files here are the same bytes as a file in another public repository of this account. A shared file is one file, not a second check that happens to agree: each has one home, the other copy is copied from it byte for byte, and the release checks stop if the two ever part.

| file here | the same bytes in | home |
| :--- | :--- | :--- |
| `tex/E2_Bose_Fermi_QEC_Letter.tex`, `tex/E3_Cographic_Holonomy_SLAM_Letter.tex` | [`dossiers`](https://github.com/TheCosmicPattern/dossiers) `shipping_pack/` | here: this repository's CI compiles them, and the PDFs in `dossiers` are built from them |
| `verify/boson_fermion_stabilizer_and_symplectic_pauli.py`, `verify/nonabelian_gauge_holonomy_and_cographic_faults.py`, `verify/coalescing_nodes_divided_differences.py` | [`dossiers`](https://github.com/TheCosmicPattern/dossiers) `demonstrators/` | `dossiers`: copied from there |
| `notes/nordic_rectangular_bbp_shrink.m`, `notes/test_nordic_rectangular_bbp_shrink.m` | [`dossiers`](https://github.com/TheCosmicPattern/dossiers) `shipping_pack/` | `dossiers`: copied from there |
| `tex/D2_Carrier_Bias_Order_Note.tex` | [`collatz`](https://github.com/TheCosmicPattern/collatz) `shipping_pack/` | `collatz`: copied from there |
| `verify/verify_two_sided_ladder.py` | [`collatz`](https://github.com/TheCosmicPattern/collatz) `explore/verification/` | `collatz`: copied from there |

---

## Licence & Attribution

Apache-2.0 ([`LICENSE`](LICENSE)). See [`NOTICE`](NOTICE), [`CITATION.cff`](CITATION.cff), [`AI_USE.md`](AI_USE.md), [`CONTRIBUTING.md`](CONTRIBUTING.md), and [`SECURITY.md`](SECURITY.md).
