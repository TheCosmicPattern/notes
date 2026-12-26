# Notes — Independently Executable Mathematical & Engineering Letters

> **Navigation:** [`TheCosmicPattern`](https://github.com/TheCosmicPattern/TheCosmicPattern) › [Scene Atlas: Unknown source, certifiable target](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#what-can-be-certified-when-the-source-remains-unknown) › **`notes`** · [`E3` Brief](notes/E3_SLAM_HOLONOMY_BRIEF.md) · [`E2` Brief](notes/E2_BOSE_FERMI_LETTER_BRIEF.md) · [`tex/`](tex/) · [`verify/`](verify/) · Peers: [`dossiers`](https://github.com/TheCosmicPattern/dossiers) · [`collatz`](https://github.com/TheCosmicPattern/collatz) · [`exact-residuals`](https://github.com/TheCosmicPattern/exact-residuals)

**A bad loop-closure measurement need not smear into every estimated position: a graph with edge connectivity $\lambda$ isolates and corrects up to $\lfloor(\lambda - 1)/2\rfloor$ additive edge faults with `0` smearing, and overlapping rotation circuits jointly bound consistent correction cost even without sparse faults.** The common method is to distinguish competing explanations through the conditions they cannot jointly satisfy, then return the attained distinction to the engineering problem. Five compact, self-contained LaTeX letters paired with zero-dependency Python and MATLAB/Octave drop-ins each address a distinct mathematical or engineering scene — graph faults (`E3`), thermal Fock cutoffs (`E2`), rectangular SVD shrinkage (`B1`), coalescing poles (`B3`), and pure-order halving (`D2`) — compiling via Tectonic and checking directly via `make verify`.

### Which cut matters?

A cut of size $k$ supports a change of additive vertex heights that moves exactly $k$ edge readings. Splitting these changes between two explanations hides the distinction at fault budget $\lceil k/2\rceil$. For an unknown routing tree the cut plays another role. If both sides are connected, two different crossing edges can route precisely the same measured demands whenever every probe balances separately on those sides. Giving every nonroot vertex unit demand over the rationals breaks every such tie at once. [Proof and characteristic-two failure](https://github.com/TheCosmicPattern/exact-residuals/blob/main/docs/PROOFS_AND_PLAYBOOKS.md#which-tree-carried-the-correction). The instrument that distinguishes the tree relies on observing the edge flow, whereas the fault guarantee concerns corrupted edge differences.

On the **same** observed edges, two height assignments modulo constants can be distinguished exactly when the observed edges connect the graph. Two routing trees under that one rational demand can be distinguished exactly when the hidden edges form a forest. The first distance is the fewest observed edges on a cut, the second the fewest on a cycle. For heights take a level set of a nonconstant difference and reverse the argument with a step across a minimum cut. For flows use [the cycle exchange proof](https://github.com/TheCosmicPattern/exact-residuals/blob/main/docs/PROOFS_AND_PLAYBOOKS.md#which-tree-carried-the-correction). On four vertices forming a complete graph, observing a star recovers heights and hides a triangle. Observing the triangle reveals the routing tree and loses the fourth height. Observing a path through all four vertices succeeds at both.

> **Jump straight to a letter brief or drop-in:** **[`E3` SLAM Holonomy Brief](notes/E3_SLAM_HOLONOMY_BRIEF.md)** (`0`-smearing graph & $\mathrm{SO}(3,\mathbb{Q})$ loops) · **[`E2` Bose–Fermi QEC Brief](notes/E2_BOSE_FERMI_LETTER_BRIEF.md)** (even-cutoff parity) · **[`B1` NORDIC MRI Shrinker (`nordic_rectangular_bbp_shrink.m`)](notes/nordic_rectangular_bbp_shrink.m)** · **[`B3` Confluent Poles Audit](notes/B3_SYMPY_CONFLUENT_AUDIT.md)** · **[`D2` Collatz Order Note](tex/D2_Carrier_Bias_Order_Note.tex)**

---

<a id="inventory-of-applied-engineering-letters--standalone-notes"></a>

## Outstanding Findings & Letter Inventory

Each letter appears **once** below with its standing, bottom-line verified result, source files, and executable verifier:

| Letter & Standing | Bottom-Line Verified Result | LaTeX / Code | Runnable Verifier |
| :--- | :--- | :--- | :--- |
| **E3 · Cographic SLAM Fault Isolation** *(unconditional)* | Cycle-syndrome projection isolates up to **`⌊(λ(G) − 1)/2⌋`** corrupted loop-closure edges with **`0` smearing** (where $L^2$ least squares shifts healthy nodes), extending to rational non-abelian $\mathrm{SO}(3,\mathbb{Q})$ loops and arbitrary group-valued links with tight overlapping-circuit bounds. | [`tex/E3_Cographic_Holonomy_SLAM_Letter.tex`](tex/E3_Cographic_Holonomy_SLAM_Letter.tex) ([brief](notes/E3_SLAM_HOLONOMY_BRIEF.md)) | [`nonabelian_gauge_holonomy_and_cographic_faults.py`](verify/nonabelian_gauge_holonomy_and_cographic_faults.py) |
| **E2 · Thermal Bose–Fermi QEC Equivalence** *(unconditional)* | Infinite-Fock thermal bosonic cavity syndromes match finite fermionic syndromes identically under **even** Fock truncation (`6` states `0..5`), whereas odd truncation (`5` states) injects an unpaired even occupation and parity bias depending on which modes are read. | [`tex/E2_Bose_Fermi_QEC_Letter.tex`](tex/E2_Bose_Fermi_QEC_Letter.tex) ([brief](notes/E2_BOSE_FERMI_LETTER_BRIEF.md)) | [`boson_fermion_stabilizer_and_symplectic_pauli.py`](verify/boson_fermion_stabilizer_and_symplectic_pauli.py) |
| **B1 · Rectangular BBP Shrinkage Drop-In** *(unconditional)* | Exact rectangular Marchenko–Pastur Frobenius shrinker ($\eta_{\mathrm{GD}}(y) = \sqrt{(y^2-\lambda_+^2)(y^2-\lambda_-^2)}/y$) drops straight into NORDIC MRI denoising pipelines, removing hard-threshold noise inflation and square-matrix aspect bias — and showing at `16 × 9` how shrinking the same amplitude lowers Frobenius loss (`52 → 751/50`) while simultaneously lowering retained signal gain (`7/16 → 49/800`, formalized in `bbp_shrinkage_loss_vs_signal_inversion`). | [`notes/nordic_rectangular_bbp_shrink.m`](notes/nordic_rectangular_bbp_shrink.m) | [`notes/test_nordic_rectangular_bbp_shrink.m`](notes/test_nordic_rectangular_bbp_shrink.m) |
| **B3 · Confluent Cauchy–Jacobi Poles** *(unconditional)* | Confluent Leibniz–Hankel pole inversion recovers exact rational denominators over $\mathbb{Q}$ at coalescing nodes (**`0` error** where divided differences hit `0/0` and Newton interpolation explodes to `397.21`) plus `{0,1}` cyclotomic gap classifiers. | [`notes/B3_SYMPY_CONFLUENT_AUDIT.md`](notes/B3_SYMPY_CONFLUENT_AUDIT.md) | [`coalescing_nodes_divided_differences.py`](verify/coalescing_nodes_divided_differences.py) |
| **D2 · All-Map Collatz Order Uniqueness** *(unconditional)* | Among all positive-integer maps halving even inputs, downward inversion count equaling the input uniquely characterizes the compressed Collatz map with **zero affine assumptions**, separating it from higher-base cycles and shifted rules. | [`tex/D2_Carrier_Bias_Order_Note.tex`](tex/D2_Carrier_Bias_Order_Note.tex) | [`verify_two_sided_ladder.py`](verify/verify_two_sided_ladder.py) |

The `E3` graph result extends to [arbitrary group-valued link faults](https://github.com/TheCosmicPattern/exact-residuals/blob/main/docs/PROOFS_AND_PLAYBOOKS.md) when relative states and measurements obey that group's composition law, and all five letters share one evaluation-order discipline — retain loop holonomy (`E3`), even parity cutoffs (`E2`), both rectangular spectrum edges (`B1`), confluent pole multiplicity (`B3`), and complement-pair carries (`D2`) *before* projecting onto a scalar readout. Their core algebraic witnesses (`E3`, `E2`, `B1`, `D2`, including `complement_pair_conservation_iff_3x_plus_1`) are formalized in [`relational-distinction`](https://github.com/TheCosmicPattern/relational-distinction) (`190` bare-`Init` Lean 4 theorems · [`CROSS_KERNEL_MAP.md`](https://github.com/TheCosmicPattern/relational-distinction/blob/main/lean/CROSS_KERNEL_MAP.md)); each letter retains its own stated hypotheses.

**Why starting position matters (`D2` worked translation check):** Under odd rule $(3x+5)/2$ and even halving, the two-step path from `2` arrives at `4`, and adding `4` to the start adds `3` to the arrival. Writing $e = v - u$ and $b = 2u + 5v$, the equation $23e + b = 70$ admits $(3, 1)$ only at start $u = -2$; nonnegative starts with $e \ge 0$ are `2, 6, 10`. Run `python3 -B verify/verify_two_sided_ladder.py` to test admissible translations across rules.

---

## Verify All Notes

```bash
make verify        # build the three LaTeX letters and run all Python and Octave checks
```

Or run compilation and checks individually (requires Tectonic, Python 3 stdlib, and GNU Octave; in MATLAB, add `notes/` to the path and call `test_nordic_rectangular_bbp_shrink()`):

```bash
make pdf           # compile tex/*.tex -> build/*.pdf via tectonic
make check         # run all 4 standalone Python verifiers under python3 -B
make check-octave  # test the B1 shrinker above, at, and below threshold
```

---

## Files Shared With Other Repositories

Nine files here are byte-identical to copies in [`dossiers`](https://github.com/TheCosmicPattern/dossiers) and [`collatz`](https://github.com/TheCosmicPattern/collatz). Release packaging needs local paths while the mathematics keeps one maintained source per item; [the cross-repository evidence workflow](https://github.com/TheCosmicPattern/TheCosmicPattern/actions/workflows/atlas.yml) checks live byte equality across public branches rather than counting copies as independent evidence:

| File here | Byte-identical copy in | Authoritative home |
| :--- | :--- | :--- |
| `tex/E2_Bose_Fermi_QEC_Letter.tex`, `tex/E3_Cographic_Holonomy_SLAM_Letter.tex` | [`dossiers`](https://github.com/TheCosmicPattern/dossiers) `shipping_pack/` | **`notes`** (compiled here; PDFs in `dossiers` build from them) |
| `verify/boson_fermion_stabilizer_and_symplectic_pauli.py`, `verify/nonabelian_gauge_holonomy_and_cographic_faults.py`, `verify/coalescing_nodes_divided_differences.py` | [`dossiers`](https://github.com/TheCosmicPattern/dossiers) `demonstrators/` | **`dossiers`** |
| `notes/nordic_rectangular_bbp_shrink.m`, `notes/test_nordic_rectangular_bbp_shrink.m` | [`dossiers`](https://github.com/TheCosmicPattern/dossiers) `shipping_pack/` | **`dossiers`** |
| `tex/D2_Carrier_Bias_Order_Note.tex` | [`collatz`](https://github.com/TheCosmicPattern/collatz) `shipping_pack/` | **`collatz`** |
| `verify/verify_two_sided_ladder.py` | [`collatz`](https://github.com/TheCosmicPattern/collatz) `explore/verification/` | **`collatz`** |

---

## Licence & Attribution

Apache-2.0 ([`LICENSE`](LICENSE)). See [`NOTICE`](NOTICE), [`CITATION.cff`](CITATION.cff), [`AI_USE.md`](AI_USE.md), [`CONTRIBUTING.md`](CONTRIBUTING.md), and [`SECURITY.md`](SECURITY.md).

[Explore connected scenes](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#what-can-be-certified-when-the-source-remains-unknown) · [Workshop Root (`TheCosmicPattern`)](https://github.com/TheCosmicPattern/TheCosmicPattern)
