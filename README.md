# Notes · What can you still recover?

[Account atlas](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#what-can-be-certified-when-the-source-remains-unknown) · [Letters and examples](#outstanding-findings--letter-inventory) · [Run the checks](#verify-all-notes) · [Where to make a correction](#files-shared-with-other-repositories)

## What survives when two repairs work?

Two paths up a hill give a rise of 10 metres on one side and 15 on the other. A crosspiece joins the two intermediate sites. **Can we determine its rise before anyone goes back to the summit?**

Read each arrow as the height at its end minus the height at its start. Site 0 is at zero. Exactly one report is wrong in each row.

| Survey | 0 → 1 | 1 → 3 | 0 → 2 | 2 → 3 | 1 → 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 3 | 7 | 7 | 8 | 4 |
| B | 8 | 7 | 7 | 3 | 4 |

From 1 to 2 the routes through 0, through 3 and directly give **4, −1, 4** in A and **−1, 4, 4** in B. They share no edge. One wrong report can spoil only one route. The crosspiece must rise four metres in both surveys.

In A the triangle through 0 closes, fixing the two heights at 3 and 7. In B the triangle through 3 closes. Now both (3, 7, 10) and (8, 12, 15) work for sites 1, 2 and 3. A reliable measurement from 1 to 3 can settle A. In B it gives 7 in either repair. Which line would settle both? [Try a return trip](https://github.com/TheCosmicPattern/dossiers/blob/main/benchmarks/README.md#which-way-should-the-surveyor-go), [allow measurement error](https://github.com/TheCosmicPattern/exact-residuals/blob/main/docs/PROOFS_AND_PLAYBOOKS.md#which-reading-would-settle-the-tie) or [keep only the totals across surveys](https://github.com/TheCosmicPattern/notes/issues/1).

## Which cut matters?

For exact additive measurements on a connected graph, changing every height on one side of a cut by the same nonzero amount changes just the crossing readings. Conversely any nonconstant change crosses a level cut. Thus if the smallest cut has size $\lambda$, the fewest readings separating two different height assignments up to translation is $\lambda$. Up to $t$ arbitrary errors are always correctable exactly when $2t<\lambda$. Otherwise split a minimum cut between two repairs. A particular report can still fix a particular rise. The [group version](notes/E3_SLAM_HOLONOMY_BRIEF.md#what-remains-certain-when-both-heights-change) spells out the assumptions for rotations.

Change the question. Which spanning tree carried one unit of demand to every nonroot site, balanced at the root? Over the rationals every tree edge carries the size of the component away from the root, up to sign. Distinct flows differ on at least one cycle. A single exchange can realize just that cycle. So observing a set of edges identifies every tree exactly when the hidden edges form a forest. [Proof, balanced demands and the failure in characteristic two](https://github.com/TheCosmicPattern/exact-residuals/blob/main/docs/PROOFS_AND_PLAYBOOKS.md#which-tree-carried-the-correction).

On the complete graph on four vertices observe three edges. A star recovers the heights and hides a cycle. A triangle identifies the tree and loses the fourth height. A path through all four does both. These exhaust the possibilities. A connected selection is a tree, and the only tree shapes on four sites are the star and the path. The three edges outside a path form another path.

<a id="inventory-of-applied-engineering-letters--standalone-notes"></a>

## Outstanding Findings & Letter Inventory

| Work | Read | Run | Try changing one condition |
| --- | --- | --- | --- |
| E3 · Graph faults | [Letter](tex/E3_Cographic_Holonomy_SLAM_Letter.tex) · [Brief](notes/E3_SLAM_HOLONOMY_BRIEF.md) | [Survey and rotations](verify/nonabelian_gauge_holonomy_and_cographic_faults.py) | Replace the rises by rotations. Let 12 report a half-turn and every other link report identity. The loop inequalities allow cost 4. The least sum of squared Frobenius distances is 8. Count 12 twice and the minimum becomes 12 over real rotations. No rational rotation assignment attains it. |
| E2 · Thermal parity | [Letter](tex/E2_Bose_Fermi_QEC_Letter.tex) · [Brief](notes/E2_BOSE_FERMI_LETTER_BRIEF.md) | [Cavity and fermion checks](verify/boson_fermion_stabilizer_and_symplectic_pauli.py) | Keeping occupations 0 through 5 preserves the thermal parity law. Stop at 4 on just one mode. Can its missing partner reveal which mode contributed? |
| B1 · Rectangular shrinkage | [Octave or MATLAB function](notes/nordic_rectangular_bbp_shrink.m) | [Threshold and gain](notes/test_nordic_rectangular_bbp_shrink.m) | In the 16 × 9 example the squared error falls from 52 to 751/50. The signal gain also falls, from 7/16 to 49/800. Which loss do you want to reduce? |
| B3 · Coalescing nodes | [Proof](notes/B3_SYMPY_CONFLUENT_AUDIT.md) | [Taylor data and poles](verify/coalescing_nodes_divided_differences.py) | With degree bounds $p,q$ and at least $p+q+1$ Taylor coefficients counted with multiplicity, several polynomial pairs may represent one rational function. Cancel common factors and check that the result is defined and matches every observation. |
| D2 · Order inversions | [Letter](tex/D2_Carrier_Bias_Order_Note.tex) | [Translated starts](verify/verify_two_sided_ladder.py) | Among positive integer maps halving even inputs, count the later inputs with smaller output. If that count equals the input at every odd place, the odd rule is forced to be $(3x+1)/2$. This identifies a rule and leaves universal convergence open. |

[Lean proofs in Relational Distinction](https://github.com/TheCosmicPattern/relational-distinction/blob/main/lean/CROSS_KERNEL_MAP.md) isolate steps such as the two inequalities in B1. The [matrix test](notes/test_nordic_rectangular_bbp_shrink.m) also has to obtain the numbers being compared.

**Try a different odd rule in D2.** With $(3x+5)/2$ and even halving, two steps take $u=2$ to $v=4$. Adding four to the start adds three to the arrival. Write $e=v-u$ and $b=2u+5v$. Then $23e+b=70$ admits $(3,1)$, but $u=(b-5e)/7=-2$. For nonnegative starts in that progression with $e\ge0$, only 2, 6 and 10 work. Compare the [oriented differences](https://github.com/TheCosmicPattern/collatz/blob/main/explore/verification/verify_oriented_b6k4_closure.py) and the [orbit checks](https://github.com/TheCosmicPattern/collatz/blob/main/manuscript/collatz_companion.py) at the corresponding Collatz revision.

## Verify All Notes

```bash
make verify        # all three tasks below
make pdf           # build the three letters in build/
make check         # check local inputs and run the Python programs
make check-octave  # test B1 below, at and above the threshold
```

The full run uses Tectonic, Python 3.9 or later (standard library) and GNU Octave. With MATLAB, add the `notes` directory to the path and call `test_nordic_rectangular_bbp_shrink()` to run the same numerical checks.

**E2.** Two photon modes have the same column in a parity check. Their separate contributions can change while their product stays fixed. Select the first mode alone. Record the probability of even parity minus the probability of odd parity for a check that includes it. Use first an even number of occupation states, then three and five states, holding the other factors fixed.

```pycon
>>> from fractions import Fraction as F
>>> from verify.boson_fermion_stabilizer_and_symplectic_pauli import fugacity_from_cutoffs
>>> a = F(1, 5)
>>> fugacity_from_cutoffs(a, F(14, 65), F(122, 605), column=2, mask=2)
Fraction(1, 3)
>>> fugacity_from_cutoffs(a, a, a, column=2, mask=2)
Fraction(0, 1)
>>> fugacity_from_cutoffs(a, a, a, column=2, mask=1) is None
True
>>> fugacity_from_cutoffs(a, F(14, 65), a, column=2, mask=2)
Traceback (most recent call last):
...
ValueError: no common fugacity for these cutoff changes

```

In the middle trials the same three readings identify the vacuum when the check sees the mode and leave its fugacity open when it misses. The last trial mixes individually possible readings from different assignments. A single changed cutoff already determines a [power of the fugacity](tex/E2_Bose_Fermi_QEC_Letter.tex). The second tests whether the answers can belong together. Run `python3 -B verify/boson_fermion_stabilizer_and_symplectic_pauli.py --json` for the exact fractions in `steane_cutoff_l1` and the contrasts that give them.

For E3 alone, run `python3 -B verify/nonabelian_gauge_holonomy_and_cographic_faults.py --json`. Or start Python here and try three level sites. If the fewest possible reports are wrong, which heights are certain? If two reports can be wrong, which heights are still certain?

```pycon
>>> from verify.nonabelian_gauge_holonomy_and_cographic_faults import cographic_sparse_fault_decode, shared_half_turn
>>> triangle = cographic_sparse_fault_decode(3, [(0, 1), (1, 2), (2, 0)], [0, 0, 0], 2)
>>> triangle["minimum_exact_vertices"], triangle["certified_exact_vertices"]
([0, 1, 2], [0])
>>> cost, steps = shared_half_turn(paths=2, weight=2)
>>> cost == 12, len(steps)
(True, 0)

```

Site 0 stays fixed by definition. Either other site can move if both incident readings are wrong. The rotation example asks a different question. An empty tuple of steps means **no rational repair attains the infimum**.

## Files shared with other repositories

Correct the E2 and E3 letters here. [Dossiers](https://github.com/TheCosmicPattern/dossiers/tree/main/shipping_pack) distributes their TeX and print editions. Dossiers supplies the programs accompanying E2, E3, B1 and B3. The B3 proof lives here. [Collatz](https://github.com/TheCosmicPattern/collatz) supplies D2 and its verifier. The briefs are compared separately and excluded from automatic replacement.

Use `python3 -B tools/sync_shared_files.py --check` to see the [import paths](tools/sync_shared_files.py) and exact upstream revisions. Run `make check` on the files in hand even if the editions differ. The [account check](https://github.com/TheCosmicPattern/TheCosmicPattern/actions/workflows/atlas.yml) compares deliveries. Two matching copies can share the same mistake.

## Licence & Attribution

Apache-2.0 ([License](LICENSE)) · [Notice](NOTICE) · [Cite this work](CITATION.cff) · [AI use](AI_USE.md) · [Contribute](CONTRIBUTING.md) · [Security](SECURITY.md)

[TheCosmicPattern](https://github.com/TheCosmicPattern/TheCosmicPattern) · [Axioms](https://github.com/TheCosmicPattern/axioms) · [Relational Distinction](https://github.com/TheCosmicPattern/relational-distinction)
