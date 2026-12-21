# What a parity measurement preserves in a thermal photon distribution

> **Target Venues:** *Quantum* (community diamond/low-cost OA), *Physical Review A (PRA)*, or `arXiv quant-ph` + companion runnable notebook for `Stim` / `Qiskit` users.
> **Source Demonstrator:** [boson_fermion_stabilizer_and_symplectic_pauli.py](https://github.com/TheCosmicPattern/dossiers/blob/main/demonstrators/boson_fermion_stabilizer_and_symplectic_pauli.py) (zero external dependencies, exact `int`/`Fraction` assertions).

From the Dossiers root, run `python3 -B demonstrators/boson_fermion_stabilizer_and_symplectic_pauli.py`. In Notes, run `python3 -B verify/boson_fermion_stabilizer_and_symplectic_pauli.py`.

## From photon counts to parity

Consider $n$ independent bosonic modes in a thermal product state $\rho = \bigotimes_{j=1}^n (1 - x_j) x_j^{\hat{n}_j}$ with mode fugacities $x_j = e^{-\beta \omega_j} \in [0, 1)$ (mean photon number $\bar{n}_j = x_j / (1 - x_j)$), and any binary parity-check matrix $H \in \mathbb{F}_2^{r \times n}$ (e.g., `[[5, 1, 3]]`, Steane `[[7, 1, 3]]`, or surface-code parity checks).

The odd occupations have total probability

$$P(n_j \equiv 1 \pmod 2) = \frac{\sum_{m \ge 0} x_j^{2m+1}}{\sum_{m \ge 0} x_j^m} = \frac{x_j / (1 - x_j^2)}{1 / (1 - x_j)} = \frac{x_j}{1 + x_j} =: p_j,$$

This equals the occupation probability of a binary Fermi mode at the same fugacity. Independence across modes then gives

$$\Pr_{\mathrm{Bose}}\bigl(H n \equiv s \pmod 2\bigr) \;=\; \Pr_{\mathrm{Fermi}}\bigl(H \varepsilon \equiv s \pmod 2\bigr) \qquad (\forall\, s \in \mathbb{F}_2^r).$$

Here the measurement is diagonal in the number basis. It depends on the probabilities of the occupancies. The independent thermal model guarantees the displayed equality. Other states can share its parity probabilities, so those probabilities alone establish neither a thermal product state nor the outcome of a measurement sensitive to coherence.

## What changes at a finite cutoff?

**Count the states before testing parity.** The letter uses $D=N_{\max}$ states, numbered $0,\dots,D-1$. An API that asks for the highest occupied basis index takes $D-1$. For example, indices 0 through 5 give six states and no thermal parity bias. For $0<x_j<1$, the probability of odd occupation depends on the last pair.

- With $D=2M$ states, $p_j(D)=x_j/(1+x_j)$, exactly its infinite value.
- With $D=2M+1$ states, $p_j(D)=\dfrac{x_j(1-x_j^{2M})}{(1+x_j)(1-x_j^{2M+1})}$, strictly below its infinite value.

For $D=3$ and $x_j=1/2$, the weights are $1,1/2,1/4$. The odd probability is $2/7$, below the infinite value $1/3$. The parity expectation $1-2p_j$ therefore rises. At $x_j=0$ every dimension gives the vacuum.

**The same calculation covers any remainder modulo $L$.** At positive fugacity below one, each complete block of $L$ occupations contributes the same vector $(1,x_j,\dots,x_j^{L-1})$ times a common power of $x_j^L$. Normalizing cancels that factor. A final partial block adds positive weight to a proper prefix only, so the full remainder distribution agrees with the infinite law exactly when $L$ divides $D$. A downstream check can still ignore the affected coordinate.

In the Steane example all seven modes have the same fugacity. Lowering the odd probability changes the chance of each syndrome. Each nonzero three-bit character reads exactly four of the seven modes. With $a_D=1-2p_j(D)$ the zero syndrome has probability $(1+7a_D^4)/8$, and each other syndrome has probability $(1-a_D^4)/8$. The total absolute change is $7|a_D^4-a_\infty^4|/4$. The verifier's `--json` output gives all twelve errors under `steane_cutoff_l1`, indexed by retained state count and then by mean occupation $1/2,1,2$.

For seven modes and three parity checks, a cutoff of six states admits 279,936 occupation tuples. The exact calculation evaluates eight character products on seven modes. The letter reports 25.9 µs for the parity calculation and 215.0 ms for the finite sum (approximately 8,300× at the printed precision). The 56 character–mode positions describe the product table. The full calculation also combines those products into probabilities.

### Recover which modes are actually discernible from the syndrome

For the stated independent geometric modes, write $h_j$ for the actual column of $H$, $d_j=(1-x_j)/(1+x_j)\in(0,1]$, and let $\chi(a)=\sum_s(-1)^{a\cdot s}\Pr(s)$. Independence gives $\chi(a)=\prod_{j:a\cdot h_j=1}d_j>0$. For each nonzero column value $h$, the whole syndrome distribution recovers exactly the group attenuation $D_h=\prod_{j:h_j=h}d_j$:

$$D_h^{\,2^{r-1}}=\frac{\prod_{a:a\cdot h=1}\chi(a)}{\prod_{a:a\cdot h=0}\chi(a)}.$$

Indeed the exponent of a factor $d_j$ on the right is $\sum_{a:a\cdot h_j=1}(2\mathbf1_{a\cdot h=1}-1)$, equal to $2^{r-1}$ if $h_j=h$, zero otherwise (distinct nonzero linear forms take their four joint values equally often). The positive root is unique. If each nonzero column occurs once, each such $x_j=(1-D_h)/(1+D_h)$ is determined. For a repeated column with $D_h<1$, different assignments of fugacities give the same product. At $D_h=1$ every factor must be one, so every mode in that group is cold. Zero columns are invisible to the syndrome. Conversely equality of every $D_h$ gives equality of the complete distribution by the character formula. The reconstruction is exact even though no individual Fock quotient was measured. If a common inverse temperature and fixed known positive frequencies are actually supplied as the admissible thermodynamic family, $d_j=\tanh(\beta\omega_j/2)$ and every nonempty group product increases strictly with finite $\beta>0$ from zero to one. One attained nontrivial group product then determines that shared inverse temperature; all other groups must agree. The freely varying fugacity witnesses below concern independent admissible fugacities (or unspecified mode frequencies), not arbitrary choices at a fixed known spectrum and common temperature.

For example columns $(10,01,11,10)$ with fugacities $(1/3,1/2,1/5,1/4)$ yield $D_{10}=3/10$, $D_{01}=1/3$, $D_{11}=2/3$; their three nontrivial character readings are $1/5,2/9,1/10$. All four fugacities are not discernible: a cold mode and a mode of fugacity $7/13$ in the two repeated columns give the same product $3/10$. Different supplied parity matrices on the same unchanged independent modes provide further exact group-product equations (linear in the logarithms of the positive attenuations), rather than independent parameter guesses. The observed distribution alone does not prove independence.

The odd-cutoff result can also be made exact at the level of the **whole syndrome**, not only an individual mode. Each hot mode ($x_j>0$) with odd cutoff has a strictly increased attenuation $1-2p_j(N_j)$, whereas a cold mode or a complete even cutoff leaves it unchanged. Every factor is positive. Thus the full independent-product syndrome is biased iff at least one hot mode with odd cutoff has a nonzero check column: choose a character reading that column; none of the other changed factors can cancel its strict increase. An odd cutoff on an unread or cold occupation need not bias the syndrome.

For correlated diagonal Fock states no geometric factorization is assumed. With arbitrary positive integral block widths $L_j$, write $n_j=L_jq_j+r_j$ with $0\le r_j<L_j$, and let $w(q,s)$ be the actual mass in quotient block $q$ giving the declared reading $s$ (e.g. binary parity when the widths preserve it). Write $w(q)=\sum_s w(q,s)$. The infinite reading law $p_s$ is preserved by **every** positive-mass rectangular cutoff consisting of complete blocks iff $w(q,s)=p_s w(q)$ for every block. Necessity follows by subtracting the cumulative rectangular masses in each coordinate (finite inclusion–exclusion isolates one block); sufficiency follows by summing. Zero-mass blocks impose no inferred conditional distribution. This allows correlated states whose reading is independent of the retained block, but tests that actual independence rather than identifying all such states with a Fermi product. Complete block independence of the syndrome need not imply independence of the full remainder vector.

## Other measurements in the letter

A wrapped photon count, a balanced homodyne detector and a Pauli operator table each retain a different quantity. Their assumptions enter separately.

- **Wrapped photon counts.** For $R=n\bmod L$ with $L\ge2$, the ratio $P(R=1)/P(R=0)$ gives the fugacity $x$. One known mode energy then gives the temperature. Two modes at the same finite inverse temperature need only a known energy spacing $\Delta=\omega_2-\omega_1>0$. Their ratios obey $x_1/x_2=e^{\beta\Delta}$, even if the counters wrap at different places. Unknown and independently varying temperatures leave the same bin probabilities compatible with different energies.
- **Balanced-Homodyne Port-Sum Gain Self-Calibration:** Retaining the normally discarded port sum $S_{\mathrm{meas}} = g_+ I_+ + g_- I_-$ alongside the difference $D_{\mathrm{meas}} = g_+ I_+ - g_- I_-$ for gains $g_\pm=1\pm\varepsilon$ allows correction when the imbalance $\varepsilon$ is known and $|\varepsilon|<1$. The corrected difference is
   $$D_\theta = \frac{D_{\mathrm{meas}} - \varepsilon S_{\mathrm{meas}}}{1 - \varepsilon^2}.$$
  For example, measured difference 2 and sum 8 give measured ports 5 and 3. These are compatible with ideal ports $(5,3)$ and equal gains, or $(4,4)$ and gains $(5/4,3/4)$. The true differences are 2 and 0 respectively.
  With the same signal, oscillator magnitude and gains across phases, the change in the measured sum equals $\varepsilon$ times the change in the measured difference. At phases $0,\pi/2$, a zero field and a nonzero field can give exactly the same two port readings under different gains. A third shot at $\pi$ distinguishes them. If all three differences agree, both signal quadratures vanish and the ratio of difference to sum gives the gain imbalance directly.
  If each port also has a fixed unknown baseline, those three shots still give the field directly. The midpoint of the first and last differences is their common offset. Subtract it from the first and middle differences and divide each by twice the oscillator magnitude. At zero field the gain can remain ambiguous even after arbitrarily many phases. A second known oscillator intensity distinguishes the gains when the baselines stay fixed. The letter derives the joint error bounds when the port errors can vary between shots.
  With unit oscillator magnitude and port errors up to $1/8$, suppose both ports read $5/8,3/8,3/8$ over the three phases. Their differences are all zero. Both ports fall by the largest change the errors alone permit, while any change of quadrature would raise one ideal port. This forces a zero field for every allowed gain. If both ports instead read $1/2,1/2,1/2$, the differences are still zero and a real field of $1/8$ fits too. The verifier returns the complete interval of possible baselines for each port.
- **Exchange symmetry of four-qubit Pauli matrices.** In the computational basis all 256 matrices are Hermitian. Transposition preserves 136 and negates 120. For example, $Y\otimes I^{\otimes3}$ changes sign under transpose and is unchanged under conjugate transpose. Recording matrix entry $P_{ij}$ as the amplitude at $|i\rangle\otimes|j\rangle$ turns transposition into exchange of the two 16-level factors. This identifies the two spans with the bosonic and fermionic two-particle spaces. The label change $(x,\alpha)\mapsto(Mx,M^{-T}\alpha)$ preserves the sign because it preserves $x\cdot\alpha$.
