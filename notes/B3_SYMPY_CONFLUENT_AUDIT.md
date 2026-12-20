# Discern rational functions and positive supports from mixed Taylor readings

The same exact unknown rational function may be read at distinct nodes, at coalescing nodes, or through derivatives. Its degrees, poles and positive support need not be supplied. [Runnable exact arithmetic](../verify/coalescing_nodes_divided_differences.py) includes recovery, incompatible observations, and explicit algebraic support certificates.

The division-free polynomial divided difference is the classical complete-homogeneous expression of Carl de Boor: $D_r P(X_0,\ldots,X_r)=\sum_{n\ge r}c_n h_{n-r}(X_0,\ldots,X_r)$. It works over a commutative ring, even when nodes coincide. For rational functions, the mixed Taylor equations below replace a fixed-degree pole model by the actual admitted observations.

### When the degrees themselves have not been discerned

For degree bounds $p,q\ge0$, the observed Taylor coefficients $y_{z,k}=R^{(k)}(z)/k!$ at each actual node $z$ with multiplicity $m_z$ give homogeneous **linear** equations in candidate $P,Q$:
 
$$D_kP(z)=\sum_{\ell=0}^k D_\ell Q(z)y_{z,k-\ell},\qquad 0\le k<m_z.$$

Here $D_kP(z)$ is the Taylor coefficient of the polynomial at $z$, not a divided difference with repeated denominators. Suppose $\sum_z m_z\ge p+q+1$ and a genuine $P_*/Q_*$ of degrees at most $p,q$ is defined at every node. For any nonzero solution the polynomial $PQ_*-P_*Q$ vanishes at every node with at least its observed multiplicity, while its degree is at most $p+q$. It is zero identically. A nonzero solution cannot have $Q=0$, since then $P$ alone has more zeros than its degree. Thus the homogeneous solution space may be multidimensional but **every** nonzero solution represents the same rational function after cancelling common factors. It need not have degree exactly $q$. Return that reduced expression and validate that it is defined and matches every jet; if no nonzero solution or validation fails, the record is incompatible with the bounds. This proves uniqueness and sufficiency of the validation without assuming that the unreduced denominator has no zeros at the sampled nodes.

The function `rational_interpolate_bounded_jets` uses rational row reduction, cancels common factors and checks the reduced expression against each supplied Taylor coefficient. These operations use Python’s standard library. For a function of degrees (1,2) and bounds (3,4), the unreduced system can admit several polynomial multiples of the same answer. Cancellation also covers polynomials, constants and zero. A singular fixed-degree system alone gives no evidence of a pole at a sampled node.

### Positive support without a supplied pole count

A positive Stieltjes scene $R(x)=\int (x+\lambda)^{-1}d\mu(\lambda)$ on $\lambda\ge0$ permits unknown, even infinite support. Read consecutive Taylor jets $y_{i,k}=R^{(k)}(x_i)/k!$ at arbitrary positive nodes $x_i$, with multiplicities $n_i$ and $N=\sum_i n_i$. Let $Q(\lambda)=\prod_i(\lambda+x_i)^{n_i}$ and $Q_i=Q/(\lambda+x_i)^{n_i}$. The first $N$ polynomial moments of $d\rho=d\mu/Q$ are

$$s_r=\sum_i\sum_{k=0}^{n_i-1}(-1)^k y_{i,k}\,
D_{n_i-1-k}\left(\lambda^r/Q_i(\lambda)\right)\big|_{\lambda=-x_i},
\qquad 0\le r<N.$$

The partial fraction expansion of $\lambda^r/Q$ has these local Taylor coefficients: subtract all the principal parts and the remaining proper rational function has no poles, hence is zero. The original normalized derivatives equal $(-1)^k\int(\lambda+x_i)^{-k-1}d\mu$, by differentiation under the integral (positive nodes bound each derivative by a constant times the finite original integral). Substitution proves the formula even at repeated nodes. It reduces to the [arbitrary distinct-node identity](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md#an-unknown-positive-stieltjes-support-can-be-read-from-arbitrary-sampling-locations).

For $h=\lfloor(N+1)/2\rfloor$, the matrix $(s_{i+j})_{i,j<h}$ has rank equal to the support size whenever deficient, because its kernel consists of polynomials vanishing on the actual positive support. The first zero Gram pivot gives the minimum-degree monic annihilator $P$ of degree $k<h$. **The data themselves can certify nonnegative algebraic support without root isolation.** Require the moment recurrence of $P$ for every supplied degree and the shifted matrix $H_1=(s_{i+j+1})_{i,j<k}$ positive semidefinite. Earlier pivots establish the leading Gram $H_0=(s_{i+j})_{i,j<k}$ positive definite. On polynomials of degree less than $k$, let $T$ be multiplication by $\lambda$ reduced modulo $P$. The recurrence gives $H_0T=H_1$, so $T$ is self-adjoint and positive in the $H_0$ inner product. The constant polynomial is cyclic because $1,T1,\ldots,T^{k-1}1$ are the monomial basis. Its spectral measure therefore has exactly $k$ distinct nonnegative real locations with strictly positive weights (the squared lengths of its projections onto the eigenspaces). Its first $k$ moments agree with the record by the Gram form, and its recurrence gives all the others. The case $k=0$ is the empty measure, admitted only if every moment is zero.

Multiplication by $Q$ recovers $\mu$. The partial-fraction change of coordinates is invertible, because the $N$ proper fractions at their actual poles form a basis, so this measure reproduces every supplied jet. A deficient positive Gram certificate is unique among **all** positive measures without competitor support bounds or a rational-root hypothesis. For rational locations, the Vandermonde solve gives explicit masses verified against the original jets. Otherwise $P,H_0,Q$ describe the unique measure exactly through $R(z)=\langle1,Q(T)(T+zI)^{-1}1\rangle_{H_0}$. Full rank alone does not establish feasibility.

Five normalized jets $(386,-90,22,-6,2)$ at $x=1$ give moments $(2,4,12,40,136)$. One can check the support by hand. Each of the last three moments is four times its predecessor minus twice the moment before that, giving the annihilator $\lambda^2-4\lambda+2$. The ordinary and shifted two-by-two Gram determinants are $2\cdot12-4^2=8$ and $4\cdot40-12^2=16$. Their leading entries are positive. The certificate therefore locates both atoms exactly at $2\pm\sqrt2$. In general, alternating derivative signs alone can still admit a negative location. The shifted Gram condition tests that possibility.

The existing demonstrator's `positive_stieltjes_support` implements precisely this with rational arithmetic and actual mixed or repeated observations. It also corrects the rational-root extractor so that a root at zero cannot hide other nonzero rational roots. The classical [rational moment problem](https://lirias.kuleuven.be/1946219) supplies context; the present return is an exact, implementable certificate in the actual confluent reading scene.

## Upstream use

The exact polynomial divided-difference and mixed-jet functions are possible integration candidates for SymPy or mpmath. The positive-measure certificate is a further mathematical application, not a claim that either library lacks equivalent functionality. Before proposing a PR, inspect its current source, test the native domain/matrix conventions and distinguish an implementation gap from an established result.

The separate [prime-ideal splitting demonstrator](https://github.com/TheCosmicPattern/dossiers/blob/main/demonstrators/prime_constants_lenses_and_ideal_splitting.py) includes Dedekind's cubic at prime 2; the former audit identified existing SymPy support for this kind of splitting, so it is not a proposed missing feature. Its broader number-theory checks remain in that native source.
