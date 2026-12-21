# Notes — mathematical and engineering letters

Focused derivations with standalone verification, organized around a single engineering or mathematical question. Graph faults, SVD shrinkage, coalescing poles, Fock cutoffs, and halving each supply a different scene for the inquiry.

**A bad loop-closure measurement need not smear into every estimated position: a graph with edge connectivity `λ` can identify and correct up to `floor((λ−1)/2)` additive edge faults exactly.** The E3 letter derives that bound and pairs it with a runnable witness. Neighboring letters retain the terms that remove odd Fock-cutoff bias, define rectangular SVD shrinkage, and recover rational poles when ordinary divided differences encounter `0/0`.

Start with the [E3 brief](notes/E3_SLAM_HOLONOMY_BRIEF.md), then run `make check`. The graph result extends to [arbitrary group-valued link faults](https://github.com/TheCosmicPattern/exact-residuals/blob/main/docs/PROOFS_AND_PLAYBOOKS.md) when relative states and coherent measurements use that group's actual composition law. The additive letter uses its stated fault model and connectivity hypotheses; the other results retain their own assumptions in the [letter table](#inventory-of-applied-engineering-letters--standalone-notes).

The [nine shared release files](#files-shared-with-other-repositories) have distinct publication paths but are not independent mathematical evidence. Foundations and wider investigations are in the [Atlas](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md).

## Verify All Notes

```bash
make verify   # build the three letters and run the Python and Octave checks
```

Alternatively run compilation or exact verification separately:

```bash
make pdf      # compile tex/*.tex -> build/*.pdf via tectonic
make check    # run all 4 standalone Python verifiers under python3 -B
make check-octave  # test the B1 shrinker above, at and below the threshold
```

The full run uses Tectonic, Python 3 (standard library) and GNU Octave. With MATLAB, add the `notes` directory to the path and call `test_nordic_rectangular_bbp_shrink()` to run the same numerical checks.

---

## Inventory of Applied Engineering Letters & Standalone Notes

| Note | LaTeX / Code | Runnable checks | What the result establishes |
| :--- | :--- | :--- | :--- |
| **D2 · Order inversions and halving** | [Paper and proof](tex/D2_Carrier_Bias_Order_Note.tex) | [First crossings and translated starts](verify/verify_two_sided_ladder.py) | Among positive-integer maps that halve even inputs, the number of downward inversions at each odd input characterizes the compressed Collatz map when that count equals the input. The paper also examines other radices, partial orders and identifications of residue classes. The executable checks finite trajectory and translation identities. |
| **E2: Infinite-Fock Thermal Bose–Fermi Equivalence** | [`tex/E2_Bose_Fermi_QEC_Letter.tex`](tex/E2_Bose_Fermi_QEC_Letter.tex) ([brief](notes/E2_BOSE_FERMI_LETTER_BRIEF.md)) | [`boson_fermion_stabilizer_and_symplectic_pauli.py`](verify/boson_fermion_stabilizer_and_symplectic_pauli.py) | For independent thermal modes, six retained states (occupations 0 through 5) preserve the infinite parity law. Five states add an unpaired even occupation. The effect on a measured check depends on which modes it reads. |
| **E3: Cographic Cut-Distance SLAM Fault Isolation** | [`tex/E3_Cographic_Holonomy_SLAM_Letter.tex`](tex/E3_Cographic_Holonomy_SLAM_Letter.tex) ([brief](notes/E3_SLAM_HOLONOMY_BRIEF.md)) | [`nonabelian_gauge_holonomy_and_cographic_faults.py`](verify/nonabelian_gauge_holonomy_and_cographic_faults.py) | **unconditional**: Syndrome-first projection isolates up to $\lfloor(\lambda(G)-1)/2\rfloor$ faults without $L^2$ smearing |
| **B1: Rectangular BBP Shrinkage Drop-in** | [`notes/nordic_rectangular_bbp_shrink.m`](notes/nordic_rectangular_bbp_shrink.m) | [`notes/test_nordic_rectangular_bbp_shrink.m`](notes/test_nordic_rectangular_bbp_shrink.m) | **unconditional** (MATLAB/Octave drop-in for NORDIC MRI denoising) |
| **B3: Confluent Cauchy–Jacobi & Cyclotomic Shunts** | [`notes/B3_SYMPY_CONFLUENT_AUDIT.md`](notes/B3_SYMPY_CONFLUENT_AUDIT.md) | [`coalescing_nodes_divided_differences.py`](verify/coalescing_nodes_divided_differences.py) | **unconditional**: Divided-difference Leibniz–Hankel pole inversion & cyclotomic gap classifiers |

The D2 verifier illustrates why the starting position matters. Under the odd rule $(3x+5)/2$ and even halving, the two-step path from 2 ends at 4. Adding four to the start adds three to the arrival. For a start $u$ and arrival $v$, write $e=v-u$ and $b=2u+5v$. The equation $23e+b=70$ admits $(3,1)$, but the corresponding start is $-2$. The nonnegative starts with $e\ge0$ are 2, 6 and 10. Run `python3 -B verify/verify_two_sided_ladder.py` to check which translations each rule admits.

---

## Files shared with other repositories

Nine files here have byte-identical copies in other repositories. The release needs the local paths; the mathematics needs only one maintained source per item. The table identifies that source. The [cross-repository evidence check](https://github.com/TheCosmicPattern/TheCosmicPattern/actions/workflows/atlas.yml) compares the actual public branches rather than counting agreement between copies as independent verification.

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
