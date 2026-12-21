# Applied Robotics & Signal Processing Letter Brief (`E3-COGRAPHIC-HOLONOMY`): Cographic Cut-Distance Outlier Isolation & Non-Abelian `SO(3)` Loop-Holonomy Repair

> **Target Venues:** *IEEE Signal Processing Letters (SPL)* (`4+1` pages, fast review) or *IEEE Robotics and Automation Letters (RA-L)* (`arXiv cs.RO / eess.SP`).
> **Source Demonstrator:** [nonabelian_gauge_holonomy_and_cographic_faults.py](https://github.com/TheCosmicPattern/dossiers/blob/main/demonstrators/nonabelian_gauge_holonomy_and_cographic_faults.py) (`PASS` standalone, recorded run `91.0 ms`, zero dependencies).

From the Dossiers root, run `python3 -B demonstrators/nonabelian_gauge_holonomy_and_cographic_faults.py`. In Notes, run `python3 -B verify/nonabelian_gauge_holonomy_and_cographic_faults.py`.

---

## 1. Which relationships survive a faulty link?

In pose-graph SLAM (`GTSAM`, `g2o`) and distributed sensor networks a least-squares solution of $(B W B^\top)\phi = B W y$ can spread a localized error across many vertices. An exact cycle constraint can still certify a particular displacement. In the diamond below the rise from 1 to 2 survives any one faulty link, even when neither height is certain.

For additive potentials the cycle sum $s = C_{\mathrm{fund}} y = C_{\mathrm{fund}} e$ cancels every potential. For rotations the rooted chord holonomy $H_c = g_v^{-1} T_{u\to v} g_u$ compares the chord with the tree transports. Consistent circuits have identity holonomy. Changing the common frame conjugates the loop discrepancy and preserves the identity test.
1. **Exact Cut-Distance Guarantee (Abelian):** Over $\mathbb{Q}$, $d_{\min}(\ker_{\mathbb{Q}} C_{\mathrm{fund}}) = \lambda(G)$ (global edge-connectivity via Stoer–Wagner). Whenever $2|\operatorname{supp}(e)| < \lambda(G)$, sparse syndrome decoding recovers the exact fault vector with **zero $L^2$ smearing**:
   - On $K_4$ the cycle check recovers the fault on each of the six links. With height 0 fixed, least squares shifts all three other heights when the faulty link touches vertex 0. On link $1\to2$, for example, an error of $19/5$ leaves vertices 0 and 3 fixed and shifts heights 1 and 2 by $-19/20$ and $19/20$.
   - $K_6$ ($\lambda = 5$, radius $2$): simultaneous 2-edge rational faults recovered exact while $L^2$ Hodge pollutes `5/5` non-root nodes.
   - Diamond ($\lambda = 2$, boundary tie): even when single-fault localization ties across a 2-edge cut, cographic cut-coset intersection certifies unaffected subnetwork potentials ($\phi_1 = 3, \phi_2 = 7$) bit-exact while $L^2$ smears them to `29/8` and `51/8`.
2. **Which rotation measurement is wrong?** Consider one faulty edge, with all other rotations exact. Each chord closes a loop through the spanning tree. The loops with $H_c\ne I$ are exactly those that traverse the faulty edge. When $\lambda(G)\ge3$, each edge belongs to a different set of these loops, so this set identifies the fault. If the edge is a chord, the original tree is already healthy. If it is a tree edge, replace it with a chord from one of the affected loops. Rotations along the healthy tree give the true reading and the multiplicative error $\Delta=T_{e^*}^{\mathrm{obs}}(T_{e^*}^{\mathrm{true}})^{-1}$. On $K_4$, the verifier recovers the exact matrix on all six possible faulty edges.

This identification assumes a single fault can explain the observations. On the four-vertex complete graph, let tree links 01, 02 and 03 and chord 23 read identity. Let chords 12 and 13 read nonidentity rotations. Their two active loops point to tree link 01. Correcting 01 can explain both chords only if their rotations agree: vertices 2 and 3 already share a pose. Quarter-turns about different axes therefore rule out every single-edge repair. Conversely, a reading on a bridge belongs to no circuit. Consistent loops allow both a healthy bridge and an undetected change there. The decoder reports these outcomes separately.

---

### A fault can be ambiguous while two heights are certain

Ground vertex 0 at height zero. The readings along 0 → 1 → 3 are 3 and 7. Along 0 → 2 → 3 they are 7 and 8. The extra link from 1 to 2 reads 4. If exactly one measurement is wrong and the others are exact, the closed triangle 0 → 1 → 2 → 0 excludes a fault on any of its three edges. That certifies heights 3 and 7. It leaves two possible height vectors.

| Faulty link | Correct rise on that link | Heights in vertex order |
| --- | --- | --- |
| 1 → 3 | 12 | (0, 3, 7, 15) |
| 2 → 3 | 3 | (0, 3, 7, 10) |

Both corrections clear every cycle. Their difference changes only vertex 3 and its two incident links. Measuring the rise from 1 to 3 independently distinguishes 12 from 7 when the healthy readings are exact.

Allow each healthy reading to err by at most 1/5. If the direct link is faulty, the route through vertex 2 gives a rise between 11.6 and 12.4. If the other link is faulty, the direct reading gives 6.8 to 7.2. The nearest ends are 4.4 apart. An independent instrument with error below 2.2 can always tell which range applies. At error 2.2, a reading of 9.4 fits both. A reading of 7 ± 2 fits only the second range and identifies link 2 → 3. [Run the example and check the bounds](https://github.com/TheCosmicPattern/exact-residuals/blob/main/docs/PROOFS_AND_PLAYBOOKS.md#which-reading-would-settle-the-tie).

At tolerance 5/4 there are three possible faulty links. For any single rise, two compatible assignments give the same value. A fresh joint measurement of vertices 1, 2 and 3 separates them: its readings are 5/8 for link 1 → 3, −5/8 for 2 → 3 and zero for 1 → 2. Zero identifies the third link because the other two discrepancies fall within tolerance while the triangle still fails to close. [Joint measurement and exact error limit](https://github.com/TheCosmicPattern/exact-residuals/blob/d8a4cfd/docs/PROOFS_AND_PLAYBOOKS.md#which-reading-would-settle-the-tie).

---

### What remains certain when both heights change?

Move the same +5 error to the first link. In edge order 01, 13, 02, 23, 12 the report is now **8, 7, 7, 3, 4**. Correcting 01 permits (0, 3, 7, 10). Correcting 02 permits (0, 8, 12, 15). No nonzero vertex has a fixed height. Yet the rise from 1 to 2 is **4** in both. In fact the routes through 0, through 3 and directly report $7-8=-1$, $7-3=4$ and $4$. A single faulty edge can disturb only one route. This also explains why the original heights could be certified on one report while only their difference is guaranteed across all such reports.

Leave link 02 unread. The other links still supply two edge-disjoint routes from 1 to 2. With at most one faulty reading, at least one route must give the true rise. The standalone program above checks all three reports below.

| Readings on 01, 13, 02, 23, 12 | Rises via 0, via 3, directly | Compatible rise from 1 to 2 |
|---|---|---|
| 3, 7, —, 3, 4 | —, 4, 4 | 4 |
| 3, 7, —, 3, 5 | —, 4, 5 | 4 or 5 |
| 3, 7, 0, 3, 5 | −3, 4, 5 | None |

In the middle row the triangle on vertices 1, 2 and 3 fails to close. Its faulty side must be 12, 23 or 13. In that order the compatible heights are $(0,3,7,10)$, $(0,3,8,10)$ and $(0,3,8,11)$. Each remaining set of healthy links connects all four vertices, fixing the heights once vertex 0 is grounded. A rise of 4 identifies the faulty link. A rise of 5 still leaves two different repairs.

In the last row a measured zero on 02 supplies a third route, with rise $0-3=-3$. Whichever rise is proposed, at least two routes disagree with it. A single bad link cannot account for both disagreements. In `diamond_transport`, pass `None` for an unread link and `allow_erasures=True` to leave its route value unobserved.

**Why the guarantee is sharp.** Use any nontrivial group and freely varying poses. Remove known erasures. Each surviving link records $T_{uv}=g_v g_u^{-1}$ in this implementation. A reversed traversal uses the inverse and later transports multiply on the left. This convention matters for rotations.

For another assignment $h_v=g_vk_v$, the edge readings agree precisely where $k_u=k_v$. If the transport from $a$ to $b$ changes, the boundary of the vertices with $k_v=k_a$ separates them. Conversely, right-multiplying the poses on one side of any separating cut by a common nonidentity element changes exactly the crossing readings and the required transport. Its minimum possible number of changes is therefore the minimum size of an $a$–$b$ cut.

With at most $t$ arbitrary replacements, two explanations of a single report can disagree at no more than $2t$ links. Conversely divide any cut of at most $2t$ links into two parts of at most $t$ each. Use the readings from opposite assignments on the two parts. The resulting report fits both explanations. Thus every admissible report certifies the transport exactly when the cut size exceeds $2t$. In the diamond the three edge-disjoint routes attain the cut of size three around vertex 1. Every other vertex combination can be separated by isolating 0 or 3 with two edges.

**When failures share a cause.** Suppose an incident permits arbitrary changes on a specified set of links. Include the empty set for no incident. The exact criterion is that after removing the union of any two allowed sets, $a$ and $b$ remain connected. A surviving route agrees in both explanations. A disconnect permits the cut construction above with disagreements assigned to the sets that cover them. The two sets concern rival explanations of one report. They need never fail simultaneously. Inferred links add no independent measurements.

The [account atlas](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#what-can-be-certified-when-the-source-remains-unknown) compares this obstruction with marked erasures in a binary code. The fault assumptions below are different.

**Which cut?** In an oriented triangle with rises 1, 0, 0, subtracting 1 on *any* edge closes the cycle. Every vertex difference varies across the three repairs. Checking a single minimum cut would certify the wrong quantity. In general at $2t=\lambda$, two distinct repairs of size at most $t$ differ by a gradient supported on at least $\lambda$ edges. Equality forces disjoint supports and their union is exactly a minimum cut by thresholding that gradient. Compare every competing repair.

**Which deletions tie?** Ground vertex 0. Read links 01, 12 and 02 as 0, 0 and 3. The least-squares heights are 0, 1 and 2, with squared residuals summing to 3. Now read links 03, 13 and 23 as 0, 5 and 6. If two of these **last three** links are removed, vertex 3 can fit the survivor exactly at height 0, 6 or 8. Every choice leaves the same cost of 3. The fit alone gives no preference among those heights.

Allow any two of the six links to be removed. The minimum falls to 1/3. Exactly three deletion sets attain it: {01, 02}, {01, 03} and {02, 03}. Each retained graph has one circuit. If its signed readings sum to $s$ over $k$ links, least squares assigns residuals of magnitude $|s|/k$ on that circuit and zero elsewhere. The cost is $s^2/k$. The standalone verifier compares this calculation with all 15 fitted graphs. A tie among deletions at one vertex need not survive the other admissible deletions.

### Design the additional reading for every admissible fault, not one observed tie

The graph criterion also decides which new instrument makes every transport recoverable. Let the reliable side information consist of exact transports along specified extra links. In a rival explanation these edges cannot change, so their ends must have equal right-gauge shifts. For arbitrary allowed fault sets on the original graph, remove their pairwise union as before, **but retain every reliable link**. All transports between a,b are guaranteed iff a,b are joined in every such augmented remaining graph. Proof: propagate equality of the relative right-gauge shifts along the surviving and reliable edges. Conversely, on disconnected components choose different common right shifts; this changes the desired transport and only original edges in the allowed union, so the two reports can be made identical. Exact absolute pose anchors are reliable transports to an added fixed reference vertex; the same test covers either absolute or relative targets.

In the actual five-link diamond, the only cuts with at most two edges are those isolating vertex 0 or vertex 3 (or their complements). An independent link **0→3** crosses both, whereas 1→3 crosses only the latter. Thus 0→3 is the unique new undirected endpoint pair capable by itself of certifying *all* transports against one arbitrary bad original link. If the additional link is itself subject to the same one-fault budget it still works: the graph becomes K4, whose minimum cut is three. This changes an actual design decision from resolving one observed ambiguity to guaranteeing the stated target on every admissible report.

**What about a whole linear reading of the poses?** In the additive rational scene, let $Lx$ be any linear target of the vertex potentials, possibly several readings at once. For every union $U$ of two permitted fault supports, keep the original edges outside $U$ and all reliable side links and anchors. Write its connected components as $C$. Two explanations of one report can differ only by a constant on each such component, with zero constant on a component containing an exact anchor. Hence the target is guaranteed for every admissible report iff $L\mathbf1_C=0$ for every unanchored component of every such remaining graph. Necessity: if one such indicator has nonzero target, add it to any potential assignment, and use the two allowed supports to realize the same observed original edge reports, as in the cut argument. Sufficiency follows because every rival difference is a linear combination of the indicated vectors. This tests whole weighted configurations and multiple targets without replacing them with a global connectivity threshold or individual height readings. The [actual trace relation](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md#when-differences-and-traces-retain-nonuniform-freedom) additionally counts surviving choices when the mark sets of the potentials are restricted; the free-potential necessity construction here requires free rational potentials.

The exact side-reading principle is proved for general finite reporting scenes in [Face IV](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md#recompute-rival-explanations-before-closing-their-ambiguity). Here the group and link incidence supply the sharp construction. By contrast, symmetric edge masses and vertex imbalances leave the [cycle-flow residual](https://github.com/TheCosmicPattern/dossiers/blob/main/PRESENTATION/PRES_06_FIVE_MASKED_BIASES_DECONVOLUTION_DOSSIER.md#when-is-the-discarded-direction-recoverable), with two chord readings needed on this diamond. That is flow reconstruction, not pose transport recovery.

## 2. Noisy 20-node pose graph

The original simulation report describes a ring of 20 poses with ten additional links. All 30 links had distinct cycle signatures. Across 100 trials, the report describes 1° isotropic Gaussian rotation jitter and one randomly placed 45° outlier on a tree edge or a chord. The table gives its reported aggregate results.

| Metric (`100` Noisy 3D Trials, `1°` Healthy Jitter + `45°` Outlier) | Standard $L^2$ Gauss–Newton | Cographic Loop-Holonomy Isolation + Pruned GN |
| :--- | :---: | :---: |
| **Exact Outlier Edge Isolation Rate** | N/A (smears globally) | **`100 / 100` (`100.0%`)** |
| **Mean Worst-Case Pose Error across 20 Nodes** | `19.02°` | **`1.64°` (`11.6×` reduction)** |

For each trial the error is the largest orientation error among its 20 poses. The table reports the mean of those 100 maxima. Dividing the two printed means gives 11.6 to one decimal place. Reproducing either mean requires the trial inputs or generator, the fit settings and the individual trial outputs. The accompanying rational verifier checks the small graphs above.

The reported isolation rule uses a cycle-angle threshold of $3\sqrt{L_{\max}}\,\sigma$. With noisy measurements, the exact single-fault theorem alone gives no success probability for that threshold. Several outliers would require a separate evaluation, for example with pairwise consistency maximization or graduated non-convexity.

### When a loop constrains a residue

The [cyclic carry equations](https://github.com/TheCosmicPattern/dossiers/blob/main/NUMERALS/NUM_11_REPTEND_CARRY_AND_RADIX_DILATION_DOSSIER.md#which-carries-can-be-recovered-from-a-closed-sequence) distinguish compatibility from an identity test. Modulo 12, $x=5x+4$ and $x=5x$ each have four solutions, but no common solution. The first equation is not an identity and is satisfied at four residues. In a freely acting pose group the analogous fixed-point relation is attained only by the identity. This is a difference in the admitted relations, not in how a circuit is traversed.

For reversible affine pair relations on a connected residue graph, one may eliminate variables using any spanning tree; the remaining equations in one coordinate are $(P_i-1)x=R_i$. If jointly consistent they admit $\gcd(M,P_1-1,\ldots,P_h-1)$ assignments, because the differences annihilate every remaining coefficient. This is a special evaluation of the [general simultaneous-relation theorem](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md#which-joint-relations-determine-a-target), which also treats nonunit and nonpairwise affine equations with no chosen orientation. Neither the tree nor the order of elimination supplies the compatibility law.

**What does a collection of inconsistent circuits require of any correction?** For observed orthogonal edge matrices $T_e$, let $S_e$ be any consistent relative-state assignment on the same graph, with $d_e=\|T_e-S_e\|_F$. Choose any finite collection of closed words $C$ of oriented edges, with observed loop products $H_C$ and occurrence counts $n_{Ce}$ (including inverse occurrences). The product of the corresponding $S_e$ along each word is $I$. Telescoping the two products and using Frobenius norm invariance under left and right orthogonal multiplication gives $\|H_C-I\|_F\le\sum_e n_{Ce}d_e$; inverse occurrences cost the same as forward occurrences. Therefore for every positive edge weight $w_e$ and every nonnegative collection $\alpha_C$ with nonzero denominator,

$$\sum_e w_e d_e^2 \ge \frac{(\sum_C\alpha_C\|H_C-I\|_F)^2}{\sum_e(\sum_C\alpha_C n_{Ce})^2/w_e}.$$

Multiply each circuit inequality by its weight and apply weighted Cauchy–Schwarz to the sum. This bounds the cost of any consistent correction, however many edges change. If two circuits use the same edge, its occurrences enter the same squared term.

Take two triangles sharing one edge. That edge records the half-turn $\operatorname{diag}(-1,-1,1)$ and the other four record the identity. Give every edge unit cost. Both circuit discrepancies have squared norm 8. With circuit weights $a,b$, the bound is $8(a+b)^2/((a+b)^2+2a^2+2b^2)$. Either triangle alone yields $8/3$. Equal positive weights yield 4, the largest bound in this family since $2a^2+2b^2\ge(a+b)^2$. Whether the minimum correction cost attains that bound is a separate question.

Repeating a circuit adds its weight to the weight already there. Starting with weights $(3,1)$, counting the second triangle once more at unit weight raises the bound from $32/9$ to $200/51$. It gives exactly the value for $(3,2)$ on the original two circuits. Thus duplication can change a particular calculation. Optimizing over all nonnegative weights gives the same best bound with or without the duplicate.

In [Fourier reflection](https://github.com/TheCosmicPattern/navier-stokes/blob/main/docs/analysis/trajectory_return.md#which-actual-fourier-phases-admit-one-reflection), the analogous compatibility concerns phases that commute. The proof above also covers rotations whose products depend on order.

