# Notes — mathematical and engineering letters

Focused derivations with standalone verification, organized around a single engineering or mathematical question. Graph faults, SVD shrinkage, coalescing poles, Fock cutoffs, and halving each supply a different scene for the inquiry.

**A bad loop-closure measurement need not smear into every estimated position: a graph with edge connectivity `λ` can identify and correct up to `floor((λ−1)/2)` additive edge faults exactly.** The E3 letter derives that bound and pairs it with a runnable witness. Neighboring letters retain the terms that remove odd Fock-cutoff bias, define rectangular SVD shrinkage, and recover rational poles when ordinary divided differences encounter `0/0`.

Start with the [E3 brief](notes/E3_SLAM_HOLONOMY_BRIEF.md), then run `make check`. The graph result extends to [arbitrary group-valued link faults](https://github.com/TheCosmicPattern/exact-residuals/blob/main/docs/PROOFS_AND_PLAYBOOKS.md) when relative states and coherent measurements use that group's actual composition law. The additive letter uses its stated fault model and connectivity hypotheses; the other results retain their own assumptions in the [letter table](#inventory-of-applied-engineering-letters--standalone-notes). Five letters and notes (`D2`, `E2`, `E3`, `B1`, `B3`) connect those proofs to Python/Octave checks, including the pure-order halving characterization in `D2`.

Nine files here are byte-identical to their home in [`dossiers`](https://github.com/TheCosmicPattern/dossiers) or [`collatz`](https://github.com/TheCosmicPattern/collatz) — tracked explicitly below as *one* shared file rather than double-counted checks, with the [cross-repository evidence check](https://github.com/TheCosmicPattern/TheCosmicPattern/actions/workflows/atlas.yml) comparing the actual public branches together.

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
| **D2: Pure-Order Downward Inversions & Carrier Collapse** | [`tex/D2_Carrier_Bias_Order_Note.tex`](tex/D2_Carrier_Bias_Order_Note.tex) | [`verify_two_sided_ladder.py`](verify/verify_two_sided_ladder.py) | **unconditional**: Unrestricted all-map pure-order halving uniqueness (extended across all radices $b \ge 2$ with 4-way multiplicity-of-exclusivity interlock isolating $b = 2$ and post-duality multi-branch inward-coalescence comparator), cone-free partial-order virtual-lens collapse, zero-seam odd/even $(u, 3u+1)$ pair collapse, $2$-adic complement-carry ruler remark, and radix/modulus carrier-collapse theorem |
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

[Explore connected scenes](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#what-can-be-certified-when-the-source-remains-unknown) · [Workshop map](https://github.com/TheCosmicPattern/TheCosmicPattern).
