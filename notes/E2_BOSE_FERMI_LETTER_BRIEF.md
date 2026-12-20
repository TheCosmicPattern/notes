# Letter Extraction Brief (`E2-BOSE-FERMI-QEC`): Exact Infinite-Fock Thermal Bose–Fermi Stabilizer Syndrome Equivalence

> **Target Venues:** *Quantum* (community diamond/low-cost OA), *Physical Review A (PRA)*, or `arXiv quant-ph` + companion runnable notebook for `Stim` / `Qiskit` users.
> **Source Demonstrator:** [boson_fermion_stabilizer_and_symplectic_pauli.py](../verify/boson_fermion_stabilizer_and_symplectic_pauli.py) (zero external dependencies, exact `int`/`Fraction` assertions).

---

## 1. Core Exact Theorem (Strictly Scoped to Thermal Product States — Zero Overclaim)

Consider $n$ independent bosonic modes in a thermal product state $\rho = \bigotimes_{j=1}^n (1 - x_j) x_j^{\hat{n}_j}$ with mode fugacities $x_j = e^{-\beta \omega_j} \in [0, 1)$ (mean photon number $\bar{n}_j = x_j / (1 - x_j)$), and any binary parity-check matrix $H \in \mathbb{F}_2^{r \times n}$ (e.g., `[[5, 1, 3]]`, Steane `[[7, 1, 3]]`, or surface-code parity checks).

Because the parity-projected bosonic partition sum splits cleanly into even and odd Fock occupations,
$$P(n_j \equiv 1 \pmod 2) = \frac{\sum_{m \ge 0} x_j^{2m+1}}{\sum_{m \ge 0} x_j^m} = \frac{x_j / (1 - x_j^2)}{1 / (1 - x_j)} = \frac{x_j}{1 + x_j} =: p_j,$$
which is identically the **Fermi–Dirac occupation probability** $p_j$, the infinite-dimensional bosonic syndrome distribution equals the finite-dimensional fermionic syndrome distribution identically:
$$\Pr_{\mathrm{Bose}}\bigl(H n \equiv s \pmod 2\bigr) \;=\; \Pr_{\mathrm{Fermi}}\bigl(H \varepsilon \equiv s \pmod 2\bigr) \qquad (\forall\, s \in \mathbb{F}_2^r).$$

### Exact Operational Consequences
1. **Zero Fock-Cutoff Truncation Error in $O(2^r n)$ Arithmetic (`8,317×` Measured Speedup on Steane `[[7, 1, 3]]`):** Standard Fock-space tensor-product summation over $N_{\max}^n$ occupation tuples explodes exponentially (`N_max = 6` already requires `6^7 = 279,936` states). In our standalone probe on Steane `[[7, 1, 3]]`, the Walsh–Hadamard / binary parity transform evaluates the **exact $N_{\max} \to \infty$** syndrome distribution in **`25.9 µs` vs. `215.0 ms` (`8,317×` faster)** using `8 × 7 = 56` arithmetic operations.
2. **Sharp Cutoff-Parity Bias Theorem (Why Odd Fock Cutoffs Fail Systematically):** Under a finite Fock cutoff $n_j \in \{0, 1, \dots, N_{\max}-1\}$, the truncated single-mode odd-parity probability is:
   $$p_j(N_{\max}) = \begin{cases} \dfrac{x_j}{1 + x_j} = p_j(\infty) & \text{if } N_{\max} = 2M \text{ is EVEN } \bigl((1 - x_j^{2M})\text{ cancels identically!}\bigr), \\[8pt] \dfrac{x_j (1 - x_j^{2M})}{1 - x_j^{2M+1}} < p_j(\infty) & \text{if } N_{\max} = 2M + 1 \text{ is ODD.} \end{cases}$$
   Consequently, **even complete cutoffs preserve the declared parity reading on thermal product states**, whereas **odd Fock cutoffs on positive-fugacity modes with nonzero check columns** (e.g., `N_max = 5, 7`, standard in cavity-QED QuTiP scripts when truncating at $n \le 4$ or $n \le 6$) injects systematic parity bias into multi-mode stabilizer syndromes (measured $L_1$ error on Steane `[[7, 1, 3]]`: at `N_max = 5`, `0.003661` for $\bar{n}=0.5$, `0.006139` for $\bar{n}=1.0$, `0.005279` for $\bar{n}=2.0$; at `N_max = 7`, `0.000401`, `0.001393`, `0.001674`). The exact Bose–Fermi reduction removes both the exponential blowup and the odd-cutoff bias at once.
3. **Wrapped Photon-Remainder Thermometry:** Even when an overflow counter discards quotient $Q = \lfloor n / L \rfloor$ modulo $L \ge 2$, the low remainder bins obey $P(R = 1) / P(R = 0) = x_j$, recovering exact mode temperature without unwrapping high photon counts.
4. **Balanced-Homodyne Port-Sum Gain Self-Calibration:** Retaining the normally discarded port sum $S_{\mathrm{meas}} = I_+ + I_-$ alongside the difference $D_{\mathrm{meas}} = I_+ - I_-$ removes gain imbalance $\varepsilon$ algebraically:
   $$D_\theta = \frac{D_{\mathrm{meas}} - \varepsilon S_{\mathrm{meas}}}{1 - \varepsilon^2}.$$
5. **Order-6 Contragredient Symplectic Split (`256 = 136 + 120`):** Over $(\mathbb{C}^2)^{\otimes 4}$, the `256` Hermitian Pauli operators $i^{x \cdot \alpha} X^x Z^\alpha$ partition invariantly under contragredient $\mathrm{GL}_4(\mathbb{F}_2)$ transport into `136` symmetric two-boson operators ($x \cdot \alpha \equiv 0 \pmod 2$) and `120` antisymmetric two-fermion operators ($x \cdot \alpha \equiv 1 \pmod 2$).

### Recover which modes are actually discernible from the syndrome

For the stated independent geometric modes, write $h_j$ for the actual column of $H$, $d_j=(1-x_j)/(1+x_j)\in(0,1]$, and let $\chi(a)=\sum_s(-1)^{a\cdot s}\Pr(s)$. Independence gives $\chi(a)=\prod_{j:a\cdot h_j=1}d_j>0$. For each nonzero column value $h$, the whole syndrome distribution recovers exactly the group attenuation $D_h=\prod_{j:h_j=h}d_j$:

$$D_h^{\,2^{r-1}}=
\frac{\prod_{a:a\cdot h=1}\chi(a)}
     {\prod_{a:a\cdot h=0}\chi(a)}.$$

Indeed the exponent of a factor $d_j$ on the right is $\sum_{a:a\cdot h_j=1}(2\mathbf1_{a\cdot h=1}-1)$, equal to $2^{r-1}$ if $h_j=h$, zero otherwise (distinct nonzero linear forms take their four joint values equally often). The positive root is unique. If each nonzero column occurs once, each such $x_j=(1-D_h)/(1+D_h)$ is determined. Repeated columns give a genuine family of different fugacities with the same product, and zero columns are invisible to the syndrome. Conversely equality of every $D_h$ gives equality of the complete distribution by the character formula. The reconstruction is exact even though no individual Fock quotient was measured. If a common inverse temperature and fixed known positive frequencies are actually supplied as the admissible thermodynamic family, $d_j=\tanh(\beta\omega_j/2)$ and every nonempty group product increases strictly with finite $\beta>0$ from zero to one. One attained nontrivial group product then determines that shared inverse temperature; all other groups must agree. The freely varying fugacity witnesses below concern independent admissible fugacities (or unspecified mode frequencies), not arbitrary choices at a fixed known spectrum and common temperature.

For example columns $(10,01,11,10)$ with fugacities $(1/3,1/2,1/5,1/4)$ yield $D_{10}=3/10$, $D_{01}=1/3$, $D_{11}=2/3$; their three nontrivial character readings are $1/5,2/9,1/10$. All four fugacities are not discernible: a cold mode and a mode of fugacity $7/13$ in the two repeated columns give the same product $3/10$. Different supplied parity matrices on the same unchanged independent modes provide further exact group-product equations (linear in the logarithms of the positive attenuations), rather than independent parameter guesses. The observed distribution alone does not prove independence.

The odd-cutoff result can also be made exact at the level of the **whole syndrome**, not only an individual mode. Each hot mode ($x_j>0$) with odd cutoff has a strictly increased attenuation $1-2p_j(N_j)$, whereas a cold mode or a complete even cutoff leaves it unchanged. Every factor is positive. Thus the full independent-product syndrome is biased iff at least one hot mode with odd cutoff has a nonzero check column: choose a character reading that column; none of the other changed factors can cancel its strict increase. An odd cutoff on an unread or cold occupation need not bias the syndrome.

For correlated diagonal Fock states no geometric factorization is assumed. With arbitrary positive integral block widths $L_j$, write $n_j=L_jq_j+r_j$ with $0\le r_j<L_j$, and let $w(q,s)$ be the actual mass in quotient block $q$ giving the declared reading $s$ (e.g. binary parity when the widths preserve it). Write $w(q)=\sum_s w(q,s)$. The infinite reading law $p_s$ is preserved by **every** positive-mass rectangular cutoff consisting of complete blocks iff $w(q,s)=p_s w(q)$ for every block. Necessity follows by subtracting the cumulative rectangular masses in each coordinate (finite inclusion–exclusion isolates one block); sufficiency follows by summing. Zero-mass blocks impose no inferred conditional distribution. This allows correlated states whose reading is independent of the retained block, but tests that actual independence rather than identifying all such states with a Fermi product. Complete block independence of the syndrome need not imply independence of the full remainder vector.


---

## 2. Explicit Scope Guard (Preventing Reviewer Misunderstanding)
- **Where it holds identically:** Independent thermal (geometric) bosonic modes measured by binary parity checks $H n \bmod 2$ (where parity decouples the infinite Fock ladder cleanly into $p_j = x_j / (1 + x_j)$).
- **Where it does NOT apply automatically:** Coherent superpositions, squeezed states, or non-diagonal GKP logical channels where off-diagonal Fock coherences $\langle n | \rho | n' \rangle$ ($n \neq n'$) couple across parity sectors. Stating this boundary in paragraph 1 makes the paper bullet-proof in `PRA` / *Quantum* peer review.
