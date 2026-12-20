# AST-019 · Conditional gaps in the Banks–Ford–Tao sieve and CHL2

Phase C mathematical review · CHL2 v2.0.0 RC3 · 2026-12-19

Source baseline **c95c9ef** · [bibliography and version history](AST_019_BIBLIOGRAPHY.md) · [RC3 source](whitepaper.tex)

**Decision for review.** For the fixed sieve, the CHL1 ratio has an exact endpoint interpretation and the proposed two-gap factorization is correct on its domain. The CHL2 exponential uses a rescaled first moment in the second interval. The exact path correction also accounts for the information carried by the empty first interval. It can exceed one. Even after row normalization, no shared terminal tilt makes CHL2 equal to this fixed-sieve law at the audited cutoff and height on the full-window DS1 supports. The proof uses four pairs and no fit.

This finding rules out an exact identification with that particular law. It leaves the predictive accuracy of the approximation open. It does not contradict a measured likelihood gain. The scientific implementation, data, fitted parameters and manuscript remain frozen. No Phase D experiment or release decision is included.

## C01 · What BFT establishes

All BFT locators refer to Banks, Ford and Tao, [arXiv:1908.08613v3](https://arxiv.org/abs/1908.08613v3). Sections C02–C05 below give deductions for this review. In particular the two-gap kernel and the counterexamples are our deductions.

### One family of residue classes, two different sieves

Independently for every prime $p$, draw $a_p$ uniformly modulo $p$. Use the **same** $a_p$ at every integer tested. For finite $z$ define

$$
S_z=\{n\in\mathbb Z:n\not\equiv a_p\pmod p\ \text{for all primes }p\le z\}.
$$

Events at two positions generally depend on the same draws. For example, two positions congruent modulo $p$ share the identical survival decision at that prime. For distinct residues their joint local survival probability is $1-2/p$, whereas the product of their marginal probabilities is $(1-1/p)^2$.

In [§1.3, equations (1.5)–(1.10), pp. 4–5](https://arxiv.org/pdf/1908.08613v3#page=4), BFT uses this finite sieve to define a random set with **variable cutoff**

$$
\mathcal R=\{n\in\mathbb N:n\ge e^2,\ n\in S_{z(n)}\},\qquad
z(t)=\max\{p\text{ prime}:\Theta_p^{-1}\le\log t\}.
$$

Here $\Theta_z=\prod_{p\le z}(1-1/p)$. BFT (1.7) gives $z(t)\sim t^{e^{-\gamma}}$ and $\Theta_{z(t)}\sim1/\log t$. The staircase rule permits a small density mismatch even when $z=z(t)$.

For an integer origin $n\ge e^2$ and finite nonnegative offsets $H$, a direct consequence of the construction is

$$
V^{(n)}_H=\Pr(n+H\subseteq\mathcal R)
=\prod_{p\le \max_{h\in H} z(n+h)}
\left(1-\frac{\nu_p(H_p(n))}{p}\right),\qquad
H_p(n)=\{h\in H:p\le z(n+h)\}.
$$

The empty-set value is one. At prime $p$ only the active offsets constrain $a_p$, and translating them all by $n$ preserves their residue count $\nu_p$. Independence across primes proves the product. Substitution of these values in the inclusion–exclusion formulas below gives the variable-cutoff events at that origin. A common cutoff throughout the **whole tested window**, interiors included, suffices to recover the fixed-sieve formulas. Since $z(t)$ is nondecreasing, equality of the first and last cutoffs guarantees this condition. The fixed-sieve wheel argument below does not extend globally to $\mathcal R$.

### Scope of the results used

| Source | Status and use |
|---|---|
| [§§1.4–1.6, pp. 5–8](https://arxiv.org/pdf/1908.08613v3#page=5) | Theorem 1.1 bounds the largest gap of the random set almost surely using an extremal sieve function. Conjecture 1.2 concerns actual primes. Theorem 1.3 proves a uniform Hardy–Littlewood estimate almost surely for the random model in its stated range. Theorems 1.5 and 1.6 assume respectively uniform and averaged tuple-count estimates for a general set. |
| [§2.6, p. 12](https://arxiv.org/pdf/1908.08613v3#page=12) | Equation (2.3) concerns Poisson counts in Cramér's independent model. Equation (2.4) is a conjectural exponential tail for individual prime gaps on the logarithmic scale. Gallagher's implication requires suitable uniform Hardy–Littlewood estimates and uses the mean singular series (2.5). A marginal tail leaves the joint law of successive gaps undetermined. |
| [§§3–4, pp. 14–24](https://arxiv.org/pdf/1908.08613v3#page=14) | For $H\subset[0,y]$, $k=\#H$, Lemma 3.4 compares the truncated and full series with relative error $O(k^2/z)$ when $z>\max(y,k^2)$. Lemma 3.5 relates the local product at $z(t)$ to the full series divided by $(\log t)^k$ for admissible tuples with $z(t)>y$ and $k\le t^{1/100}$. Proposition 4.1 controls moments of counts of translated tuples. Its second moment must account for shared residues of two translates. These estimates give no blanket error bound for $Y=47$ and a long interior. |
| [§5, pp. 24–28](https://arxiv.org/pdf/1908.08613v3#page=24) | Under (5.2) the authors reveal primes progressively and control survivor counts through successive cutoffs. Buchstab decompositions, sieve bounds, Bennett and martingale estimates handle different ranges. Conditional expectation across a new prime range multiplies the current count by the corresponding density product. Concentration requires further argument. |
| [§6, pp. 28–33](https://arxiv.org/pdf/1908.08613v3#page=28) | For primes larger than the interval span, each new class can remove at most one candidate. Lemma 6.3 gives an approximate binomial count given earlier draws, with relative error $O(y^3/w)$ in v3. It requires $y^4\le w<z$, $y\ge\sqrt{\log x}$, primes in $(w,z]$ of reciprocal sum at least $1/10$, and at most $10y$ earlier survivors distinct modulo every selected prime. Lemma 6.5 treats empty survival under separate size and collision bounds. Neither argument licenses independent exclusion of all short-range candidates given CHL endpoints. |
| [§8, pp. 36–39](https://arxiv.org/pdf/1908.08613v3#page=36) | Lemma 8.1 bounds the number of empty translates by alternating truncations. The probability version conditional on a prescribed surviving tuple follows pointwise in C03. The large-gap conclusions for general sets require the additional hypotheses above. |

The large-gap and exceptional-zero proofs are outside this review. No assertion here transfers a random-model theorem to the primes.

## C02 · Endpoint survival and the implemented CHL1 ratio

Take finite $z\ge2$ and positive integer gaps $g_1,g_2$. Let $H_2=\{0,g_1\}$, $H_3=H_2\cup\{g_1+g_2\}$, and write $A_H=\{H\subseteq S_z\}$. Define $\nu_p(H)=\#(H\bmod p)$ for finite sets of distinct offsets. Counting allowed draws separately at each prime gives

$$
\Pr(A_H)=V_H(z)=\prod_{p\le z}\left(1-\frac{\nu_p(H)}p\right),\qquad
\mathfrak S_z(H)=\frac{V_H(z)}{\Theta_z^{\#H}}.
$$

The event is possible exactly when $\nu_p(H)<p$ at each included prime. If $V_{H_2}>0$, nesting and the one additional distinct endpoint give

$$
\Pr(A_{H_3}\mid A_{H_2})
=\frac{V_{H_3}}{V_{H_2}}
=\Theta_z\,R_z,\qquad
R_z=\frac{\mathfrak S_z(H_3)}{\mathfrak S_z(H_2)}.
$$

Equivalently, given $A_{H_2}$ each $a_p$ remains independent and uniform over the $p-\nu_p(H_2)$ permitted residues. A previously represented new endpoint residue costs a factor one. A new residue costs $1-1/(p-\nu_p(H_2))$. This gives the same product directly. If $V_{H_3}=0$ the endpoint probability is zero. If $V_{H_2}=0$ the conditional law is undefined.

At $z=Y$ the arithmetic factor used by CHL1 is exactly $R_Y$. The endpoint probability includes the additional multiplier $\Theta_Y$. The code computes $\log R_Y$, then adds the terminal tilt and normalizes. Endpoint events for different candidate gaps can coexist, so $\Theta_Y R_Y$ over those candidates need not sum to one. The two endpoints of the previous gap may themselves enclose other survivors.

## C03 · Exact empty interiors

Set $I_1=\{1,\ldots,g_1-1\}$ and $I_2=\{g_1+1,\ldots,g_1+g_2-1\}$. Write $B_I=\{I\cap S_z=\varnothing\}$. For finite $I$ and $V_H>0$, expanding the product of $1-\mathbf1_{i\in S_z}$ conditionally on $A_H$ gives

$$
Q_z(H,I)=\Pr(B_I\mid A_H)
=\sum_{J\subseteq I}(-1)^{\#J}\frac{V_{H\cup J}(z)}{V_H(z)}.
$$

For $z\ge2$ and even gaps, conditioning on survival of zero eliminates every odd offset through the prime 2. Thus only even interiors contribute. For $I=\varnothing$ the answer is one. An intersection $I\cap H\ne\varnothing$ forces zero.

**Existence and positivity.** Given $A_H$, each prime must avoid the endpoint residues. The probability $Q_z$ is positive exactly when some simultaneous choice of one allowed class per prime covers every member of $I$. Indeed each allowed vector has positive mass. Admissibility of $H$ alone is insufficient. Moreover $Q_z=1$ exactly when $V_{H\cup\{i\}}=0$ for every $i\in I$, by the finite union bound and its converse. For example at $z=2$ the surviving parity class has constant gap two. The pair $\{0,4\}$ is admissible but cannot be consecutive.

**Certified truncations.** Let $N_I=\#(I\cap S_z)$ and

$$
T_k=\sum_{\substack{J\subseteq I\\\#J=k}}\frac{V_{H\cup J}}{V_H}
=\mathbb E\!\left[\binom{N_I}{k}\mid A_H\right],\qquad
D_m=\sum_{k=0}^m(-1)^kT_k .
$$

For $n>0$ the partial alternating binomial sum equals $(-1)^m\binom{n-1}{m}$ with out-of-range coefficients zero. For $n=0$ it equals one. Taking conditional expectations proves

$$
\max(0,D_{2r+1})\le Q_z(H,I)\le\min(1,D_{2r}).
$$

Intersect all available bounds. In particular $1-T_1$ is a lower bound and $1-T_1+T_2$ an upper bound. An interval containing zero may be inconclusive. A zero upper bound certifies impossibility. When $V_H=0$ use the unconditioned sum for $\Pr(A_H\cap B_I)$ with no division.

## C04 · The conditional law of consecutive gaps

Define

$$
E_2=A_{H_2}\cap B_{I_1},\qquad
E_3=A_{H_3}\cap B_{I_1\cup I_2},\qquad
F(H,I)=\sum_{J\subseteq I}(-1)^{\#J}V_{H\cup J}.
$$

Since $E_3\subseteq E_2$, the necessary and sufficient condition for this row is $F(H_2,I_1)>0$. For every such row,

$$
K_z(g_2\mid g_1)
=\Pr(E_3\mid E_2)
=\frac{F(H_3,I_1\cup I_2)}{F(H_2,I_1)}.
$$

Put $Q_2=Q_z(H_2,I_1)$ and $Q_3=Q_z(H_3,I_1\cup I_2)$. If also $V_{H_3}>0$, factor each joint probability as $V_HQ_z(H,I)$ to obtain

$$
\boxed{K_z=\Theta_zR_zP_z,\qquad P_z=\frac{Q_3}{Q_2}.}
$$

The row condition implies $V_{H_2}>0$ and $Q_2>0$. If $V_{H_3}=0$, the joint formula gives $K_z=0$ and $Q_3$ is undefined. Multiplying zero by an undefined ratio is unnecessary. For admissible triples, $K_z>0$ exactly when the two interiors can be covered simultaneously under the triple constraints.

If $L_j\le Q_j\le U_j$ are the clipped C03 bounds and $L_2>0$, then

$$
\Theta_z R_z\frac{L_3}{U_2}\le K_z
\le\min\left(1,\Theta_z R_z\frac{U_3}{L_2}\right).
$$

If $L_2=0$, a separate positivity witness is required to establish the row unless one is already known. Given such a witness and $U_2>0$ the lower bound remains valid. Use one as the upper bound until a positive denominator bound is available.

### Independent proof by a uniform shift

Let $M=\prod_{p\le z}p$. The Chinese remainder theorem identifies the choices of all $a_p$ with one uniform $a\bmod M$. Consequently $S_z$ is the translate by $a$ of the periodic reduced residues modulo $M$. List those residues in increasing cyclic order, including the wrap to the next period, and write $d_i$ for their outgoing gaps. Define

$$
C(g)=\#\{i:d_i=g\},\qquad C(g,h)=\#\{i:d_i=g,\ d_{i+1}=h\}.
$$

For each starting residue exactly one shift places it at zero. Thus $\Pr(E_2)=C(g_1)/M$ and $\Pr(E_3)=C(g_1,g_2)/M$, proving the same kernel by counting, independently of inclusion–exclusion. This has three consequences.

- Every feasible row sums to one over all positive gaps, since every starting residue has exactly one successor gap after its first gap.
- The support is finite. Under the convention that Jacobsthal's function $j(M)$ is the least length forcing a coprime integer in every consecutive run, the maximum cyclic gap equals $j(M)$. A gap of length $d$ contains $d-1$ nonunits and the next endpoint is a unit.
- Reflection of the units gives $C(g,h)=C(h,g)$. Hence the one-step conditional kernel satisfies detailed balance with marginal $C(g)/\varphi(M)$. This does not imply a first-order Markov property for the entire cyclic sequence.

### Why conditioning on the previous gap matters

If $\Pr(A_{H_3}\cap B_{I_1})>0$, the chain rule gives

$$
P_z=
\frac{\Pr(B_{I_1}\mid A_{H_3})}{\Pr(B_{I_1}\mid A_{H_2})}
\Pr(B_{I_2}\mid A_{H_3},B_{I_1}).
$$

The first factor reweights the evidence that the earlier gap was empty when the new endpoint is added. Only the second factor is the subsequent void probability. If the conditioning event for that second factor has zero probability, use the joint formula directly. In general $P_z$ can exceed one, with $P_z\le\min(1/Q_2,1/(\Theta_zR_z))$ whenever defined. The exact proof below gives a strict example at the production cutoff.

## C05 · Implementation and comparison

### Which calculation was audited

The implementation has two relevant paths. The reusable kernel exposes single-row arithmetic. The likelihood producer A02 computes its own vectorized and cached values. The cross-check used both at the recorded revision.

| Source | Operational meaning |
|---|---|
| [SingularSeriesCache](../chl_kernel/singular_series.py#L53) and [CHLKernel](../chl_kernel/models.py#L38) | Distinct offsets, primes through $Y$ inclusive, local ratios accumulated in logs. The path weight uses log ratio minus intensity plus $\eta g_2$. The caller supplies the candidate list and tilt. |
| [A02 tuple calculation](../paper_audits/chl2_consecutive_exclusion_audit.py#L327) | The three residues are $0,g_1,g_1+g_2$ modulo each prime. The joint admissibility mask applies even to the returned pair log. For a rejected triple, that masked pair log cannot be used to decide whether the pair itself was admissible. |
| [A02 worker](../paper_audits/chl2_consecutive_exclusion_audit.py#L132), [serial calculation](../paper_audits/chl2_consecutive_exclusion_audit.py#L432) and [model selection](../paper_audits/chl2_consecutive_exclusion_audit.py#L715) | Both paths sum over the future even interior. The audit cache stores a zero placeholder for the intensity on invalid triples. The public kernel may return infinity there. Both discard invalid triples at the weight stage. The relevant A02 names are `CHL1_ratio_only_cond_eta` and `CHL2_path_excl_cond_eta`. The separate gap-only control uses different conditioning. |
| [Pair generator](../data_generation/generate_prime_gap_blocks.py#L175), [A02 anchor](../paper_audits/chl2_consecutive_exclusion_audit.py#L472) and [row scores](../paper_audits/chl2_consecutive_exclusion_audit.py#L558) | Block counts include observed pairs with both gaps at most 2400. A02 filters before solving the shared mean equation and normalizing each previous-gap row. A failed numerical bracket falls back to zero tilt in A02. Nonfinite observed scores get a scoring penalty. Neither convention defines a missing probabilistic row. |
| [A10 vertices](../paper_audits/chl2_factor_compatibility_audit.py#L80) and [common support](../paper_audits/chl2_factor_compatibility_audit.py#L691) | CHL1 and CHL2 have multiplicative design coordinates $(H,R,P)=(0,1,0)$ and $(0,1,1)$. The marginal pair factor is absent from both. The count column also called H in the data has a separate role. |

### First moment and path exclusion

Let $L=\max(1,\log x)$, reflecting the implementation guard. On an admissible triple with even gaps and $Y\ge2$,

$$
H_4(u)=H_3\cup\{g_1+u\},\qquad
\Omega_Y^{\rm path}=\frac1L
\sum_{\substack{2\le u<g_2\\u\ {\rm even}}}
\frac{\mathfrak S_Y(H_4(u))}{\mathfrak S_Y(H_3)}.
$$

Applying C02 once per interior point, then using linearity of expectation, gives an **exact first-moment identity** at a common cutoff

$$
\mu_2(H_3)=\mathbb E[N_{I_2}\mid A_{H_3}]
=\Theta_Y L\,\Omega_Y^{\rm path},\qquad
\exp(-\Omega_Y^{\rm path})=\exp(-c\mu_2(H_3)),\qquad
c=(L\Theta_Y)^{-1}.
$$

No independence assumption enters this identity. The count uses triple survival alone. The inclusion–exclusion terms of order two and higher contain joint survival of several added offsets. Even if $c=1$, the mean alone generally does not give the void probability. The exponential corresponds to the zero count of a Poisson variable of the chosen intensity. A second issue remains even for an exact second-interval void calculation, namely the previous-gap conditioning in C04.

To see the missing first-order term, introduce the finite polynomial $G_{H,I}(t)=\mathbb E[(1-t)^{N_I}\mid A_H]$. It equals one at zero and $Q_z(H,I)$ at one. With $\mu_1(H)=\mathbb E[N_{I_1}\mid A_H]$,

$$
\left.\frac{d}{dt}\log
\frac{G_{H_3,I_1\cup I_2}(t)}{G_{H_2,I_1}(t)}
\right|_{t=0}
=-\mu_2(H_3)-\big(\mu_1(H_3)-\mu_1(H_2)\big).
$$

This follows by differentiation of a finite expectation. It identifies an omitted history contribution even in a formal first-order expansion. It gives no remainder estimate at $t=1$. The auxiliary variable is only for the proof.

### Support, absolute mass and tilt

For a fixed model, block and filter, let $D_g$ be the admissible candidates present in row $g$. RC3 uses relative weights $W_1=R_Y$ and $W_2=R_Y\exp(-\Omega_Y^{\rm path})$. The reported probabilities are

$$
p_j(h\mid g)=
\frac{W_j(g,h)\exp(\eta_j h)}
{\sum_{v\in D_g}W_j(g,v)\exp(\eta_j v)},\qquad h\in D_g .
$$

The same $\eta_j$ applies to all rows in that cell. With empirical previous-gap frequencies $\rho_g$ it targets $\sum_g\rho_g\sum_h h\,p_j(h\mid g)=\bar g_{2,\rm obs}$. Its derivative with respect to the tilt is the weighted sum of row variances. It is strictly positive when at least one positively weighted row has two distinct positive-weight candidates. A finite solution then requires the target strictly inside the weighted attainable interval. CHL1 and CHL2 solve the constraint separately. No anchor was recomputed here.

For a feasible sieve row define $m_g=\sum_{h\in D_g}K_Y(h\mid g)$. The absolute mass outside the evaluated support is $1-m_g$. It includes missing candidates below the cap as well as larger gaps. If $m_g>0$, the comparison on the same support uses $K_Y/m_g$ there. If $m_g=0$, this restriction cannot be normalized. The empirical kernel alone cannot recover the missing mass. Likewise, the exact row is undefined if the preceding gap is impossible in the sieve.

At common cutoff and with matching support, $\Theta_Y$ cancels from the restricted row. Write $U_1=0$ and $U_2=\Omega_Y^{\rm path}$. Equality on a feasible restricted row is equivalent to

$$
P_Y(g,h)=b_g\exp(-U_j(g,h)+\eta_j h)
\quad\text{for all }h\in D_g,\qquad b_g>0.
$$

Indeed the shared positive factor $R_Y$ cancels from proportional weights. An exact zero inside $D_g$ is already an obstruction. With positive masses, $\log P_Y+U_j$ must be affine in $h$, with one common slope across rows. The next proof violates this necessary condition using only positive masses.

### An exact obstruction at $Y=47$

Take the fixed sieve at $Y=47$ and the DS1 scale $x=10^{11}$. The following is an analytical comparison on four entries. It does not use fitted tilts or a numerical sieve experiment. Define

$$
A=\prod_{5\le p\le47}\frac{p-3}{p-2},\qquad
B=\prod_{5\le p\le47}\frac{p-4}{p-3},
$$

where products run over primes. Then $0<B<A<1$ and $B\le(1/2)(3/4)=3/8$ from primes 5 and 7. Every triple below is admissible. In the table $Q_2$ and $Q_3$ refer to the events in C04, while $\mu_2$ counts future interior survivors given the triple.

| $(g_1,g_2)$ | $Q_2$ | $Q_3$ | $\mu_2(H_3)$ |
|---|---|---|---|
| $(6,2)$ | $1-A$ | $1-B$ | $0$ |
| $(6,4)$ | $1-A$ | $1-4B/3$ | $0$ |
| $(2,4)$ | $1$ | $1$ | $0$ |
| $(2,6)$ | $1$ | $1-B$ | $B$ |

**Derivation.** The prime 2 eliminates all odd positions. Given the pair $\{0,6\}$, the prime 3 allows exactly one of 2 and 4 to survive. Whichever remains has a new residue at every $p\ge5$ relative to the pair, so its probability of surviving the remaining draws is $A$. For the pair $\{0,2\}$ there is no even interior.

- For $\{0,6,8\}$, the prime 3 eliminates 4. Position 2 survives 3 and is new relative to three distinct endpoint residues at each $p\ge5$, giving survival $B$. The future interval has no even interior.
- For $\{0,6,10\}$, the prime 3 eliminates both 2 and 8. Position 4 remains. Modulo 5 the endpoints occupy just two residues, since 10 coincides with 0. The survival factor at 5 becomes $2/3$ in place of $1/2$. For every $p\ge7$ the three endpoints and 4 are distinct modulo $p$. This gives $4B/3$.
- For $\{0,2,6\}$, the only even interior point 4 is eliminated by 3. Here $P_Y=\exp(-\Omega_Y^{\rm path})=1$, a pointwise coincidence.
- For $\{0,2,8\}$, the prime 3 eliminates 4 and permits 6. Position 6 is distinct from the three distinct endpoint residues at every $p\ge5$. Its survival probability is $B$.

In particular,

$$
P_{47}(6,2)=\frac{1-B}{1-A}>1=\exp(-\Omega_{47}^{\rm path}(6,2;x)).
$$

Here the second gap cannot contain an interior survivor. The entire discrepancy arises from conditioning on the empty previous gap. The inequality holds for any common cutoff $Y\ge5$ with the corresponding products. The conditional kernel itself remains at most one.

**After normalization.** Restricting the exact law to any candidate lists retaining the two displayed entries of each row preserves their within-row odds. From the affine condition in C05 the two necessary values of $2\eta$ are

$$
\begin{aligned}
g_1=6:\quad &\log\frac{1-4B/3}{1-B},\\
g_1=2:\quad &\log(1-B)+cB.
\end{aligned}
$$

For CHL2, $\Theta_{47}=1605264998400/11573306655157>1/8$ and $\log(10^{11})>24$, hence $c<1/3$. For the CHL1 comparison put $c=0$ in these two slope equations. In either case the first slope requirement exceeds the second. Indeed for $r=(1-4B/3)/(1-B)^2>1$,

$$
\log r\ \ge\ 1-\frac1r
=B\frac{2/3-B}{1-4B/3}
\ \ge\ \frac{7B}{12}\ >\ cB.
$$

The middle ratio decreases on $0<B\le3/8$, with minimum $7/12$ at the upper endpoint. Thus the slope requirements are incompatible for each model even if its own shared tilt were arbitrary. The argument does not depend on other candidates, on row intercepts, or on how much exact mass lies outside the support.

As a symmetry check, reflection of the offsets for $(6,2)$ about the midpoint of the full span gives $(2,6)$. Their joint void factors $Q_3$ agree, as do their endpoint products, while their $Q_2$ denominators differ. This is precisely where treating the two-gap void as a future-only probability would lose information.

**Scope check against existing artifacts.** A02's recorded configuration has $Y=47$, $\log x=25.328436022934504$ and path exclusion enabled. Read-only inspection of the ten existing DS1 parent-wide block tables found positive counts for all four pairs in every block. For example B01 has counts 33,210, 48,373, 35,129 and 33,155 in the order of the table. These establish support membership only. The proof therefore applies to each ALL cell and also to the dense stratum retaining those pairs. It does not claim that every individual row differs, that the discrepancy is statistically important, or that the height-dependent BFT law has the same obstruction.

### Equivalences, differences and hypotheses

| Object | Finding | Condition or unresolved question |
|---|---|---|
| Endpoint ratio | Exact $\Pr(A_{H_3}\mid A_{H_2})=\Theta_Y R_Y$ | Common cutoff, positive pair probability, distinct new endpoint. |
| Consecutive gaps | Exact $K_Y=\Theta_YR_YP_Y$ | Feasible preceding gap and positive triple probability. Use the joint formula for forbidden triples. |
| Future intensity | Exact $\Omega_Y^{\rm path}=c\,\mu_2(H_3)$ | Triple survival, even gaps and common cutoff. The scale $c$ matters. |
| Previous void | Exact update ratio may exceed one | Missing from an intensity using only the new interior. |
| Joint exclusion | Inclusion–exclusion includes higher joint moments | No controlled Poisson error for this conditioning has been established. |
| Normalized rows | Exact equality fails jointly on the four entries at the audited cutoff | Holds even allowing a model-specific shared tilt. Magnitude on the full support remains open. |
| Support | Restriction changes absolute mass but preserves retained odds | Evaluate $1-m_g$ separately. A zero denominator must be reported. |
| Variable cutoff | The active-prime product gives exact joint survival at a fixed origin | A full comparison would specify origins and sampling weights. Pool joint event probabilities before dividing when origins are sampled before conditioning. |
| Real primes | DS1 supplies finite empirical scores and supports | Exact sieve identities cannot establish out-of-sample performance or asymptotic laws for primes. |

### Verification record and review boundary

The read-only support check selected the four ordered pairs above with positive count H in each
`data/ds1_1e11_w2e9_g2400/blocks/parent_wide_B01.csv.gz` through `parent_wide_B10.csv.gz`.
The recorded cutoff and height come from `outputs/v2_release_chl2_main/chl2_config.json`.
The SHA-256 of `chl2_metrics_by_block.csv` matches the source comment for RC3 Table 2.
The existing [kernel smoke test](../tests/test_kernel_smoke.py) passed once.
It checks basic operations and row normalization. The algebraic proof above
is independent of that test. No audit producer, numerical enumeration or simulation was run.

No additional marginal factor is warranted by the endpoint identity. The length confound in the [Holt follow-up](../supplemental_audits/holt_survival_interval_revised_interpretation.md) remains in force. This report identifies a structural difference between models, with no demonstrated code error in the audited path formula. Numerical error sizes, empirical comparisons and any proposal to change the scientific kernel await independent review. AST-019 remains a publication blocker.
