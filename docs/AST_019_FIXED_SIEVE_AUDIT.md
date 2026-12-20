# AST-019 · Numerical audit of the fixed sieve

Phase D · CHL2 v2.0.0 RC3 · 2026-12-20 · baseline **ab9e8e6**

[Phase C derivations](AST_019_BFT_CHL2_MATH.md) · [BFT v3 and version history](AST_019_BIBLIOGRAPHY.md) · [Reproduction environment](REPRODUCE_V2_0_0.md)

**Decision for review.** On even gaps 2 through 12 at $Y=47$, mean row total variation from the exact restricted law is **0.182606** for CHL2 without terminal tilt and **0.174839** with the ten frozen ALL tilts. CHL1 gives **0.226430** and **0.164386** respectively. The ordering changes with the terminal control. The largest mean absolute component of the raw CHL2 log discrepancy in the decomposition below is the intensity scale. Updating the previous void also matters, even where no future interior can survive. No error was found in the tested implementation of $R$ or $\Omega_{\rm path}$.

These are finite-sieve comparisons. We hold $x=10^{11}$ fixed for CHL at every cutoff. The reference is our Phase C deduction from the shared-residue process at one common cutoff. It does not evaluate BFT with a height-dependent cutoff or predict which model scores better on primes. The grid covers **13.4113%** of existing DS1 transitions. No empirical model score was computed. AST-019 remains a publication blocker.

## D01 · Independent calculations before the sweep

For primes through $Y$, write $M=\prod p$, $\Theta=\varphi(M)/M$. For a given origin, the random vector of forbidden residues is equivalent by CRT to a uniform translate of the reduced residues modulo $M$. Count all $M$ translates, preserving periodic repetitions if a span crosses the wheel boundary. For positive gaps $g,h$ put $H_2=\{0,g\}$, $H_3=\{0,g,g+h\}$. Write $A_j$ for survival of $H_j$, $B$ for no survivors strictly between $0,g$ and $U$ for none strictly between $g,g+h$.

- **A, direct.** Read cyclic gaps of units obtained by gcd. Count $C_g$ occurrences of $g$ and $C_{gh}$ ordered adjacencies, including wraparound. Test endpoint membership separately. Direct histograms of the number of future survivors under $A_3$ check all factorial moments used below. Direct counts of $A_3\cap B$ check the history update.
- **B, local.** Use $N(H)=\prod_p(p-\nu_p(H))$, $V(H)=N(H)/M$. For interior $I$ calculate $L_k=\sum_{J\subseteq I,\ |J|=k}N(H\cup J)$. The void count is $\sum_k(-1)^k L_k$. Divide by $L_0$ when positive. Odd partial sums bound the count below and even sums above. Intersect successive bounds with $[0,L_0]$. Eliminate impossible sites and stop after a zero order sum since all supersets of forbidden events have zero count. The tests compare the partial sums with A through exact closure.

Both procedures use the repository prime list. A never uses the local product for its counts. B never constructs the cyclic sequence. All counts and probability ratios above use integers or fractions.

| Y | M | Units | Max gap | Pairs checked | Positive joint | Forbidden triples |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 1 | 2 | 1 | 1 | 0 |
| 3 | 6 | 2 | 4 | 4 | 2 | 2 |
| 5 | 30 | 8 | 6 | 9 | 6 | 2 |
| 7 | 210 | 48 | 10 | 25 | 13 | 8 |
| 11 | 2310 | 480 | 14 | 49 | 27 | 13 |
| 13 | 30030 | 5760 | 22 | 121 | 48 | 32 |

The first D01 run passed eight tests in 0.90 s. Across the six full even rectangles through the wheel maximum, all 209 comparisons agreed, including 97 positive pairs and 57 forbidden triples. Every feasible full row sums to one. The final suite also checks the interior histograms and both CHL slope obstructions.

Define $Q_2=\Pr(B\mid A_2)$, $Q_3=\Pr(B\cap U\mid A_3)$, $R=V(H_3)/(\Theta V(H_2))$ and $P_{\rm BFT}=Q_3/Q_2$. With positive conditioning events,

$$
K(h\mid g)=C_{gh}/C_g=\Theta R P_{\rm BFT}.
$$

With $C_g=0$ the row is undefined. With $C_g>0$ but $V(H_3)=0$, use $K=0$ directly and leave $Q_3,P_{\rm BFT}$ undefined. With admissible endpoints and an impossible joint void, $K=P_{\rm BFT}=0$. At $Y=5$, examples are $(10,2)$, $(2,2)$ and $(6,6)$ respectively. The tests also include odd gaps, repeated offsets, an empty interior, forced intersection, the one-unit wheel and invalid inputs.

### Four Phase C checks at Y = 47

| g | h | Exact K, absolute | P_BFT | CHL2 path factor |
|---:|---:|---:|---:|---:|
| 6 | 2 | 30198319085/174780491018 | 1.141647354 | 1 |
| 6 | 4 | 20714997741/87390245509 | 1.044173895 | 1 |
| 2 | 4 | 318767104/1053138915 | 1 | 1 |
| 2 | 6 | 6039663817/25064706177 | 0.796090262 | 0.9436106 |

Local products reproduce the closed forms for $Q_2,Q_3,\mu$ in C05. At $(6,2)$ the whole correction comes from the previous gap. At $(2,4)$ both raw corrections equal one. On the two pairs in each row, matching exact odds requires $\eta_6=-0.0446231122$ for either CHL control. Row 2 requires $\eta_2=-0.0850004898$ for CHL2 and $-0.1140213527$ for CHL1. The tests substitute these analytical values into two-entry distributions only. They are incompatible within each model and were never used in the sweep.

## D02 · Progressive cutoff and support

After reporting D01, use the same $G=\{2,4,6,8,10,12\}$ for both coordinates at all 15 cutoffs. The largest span is 24 with at most ten even interior candidates and at most 1,024 subsets per joint void before pruning. This gives a common small comparison window with several nontrivial moments. No wheel was built above 13.

All **540/540** cells were classified exactly by B. There were 327 positive probabilities, 135 defined zeros and 78 undefined conditionals. Of the zeros, 31 had admissible triples and failed joint exclusion. No cell required an estimate, a bounds-only answer or an inconclusive classification. This coverage refers to the grid. It makes no claim to enumerate the full large wheel. The 209 checks above use a separate design with some overlapping pairs.

For each feasible row compare the positive support $G_g^+=\{h\in G:K(h\mid g)>0\}$ and the endpoint support $G_g^A=\{h\in G:V(H_3)>0\}$. Both retain the same exact mass $m_g=\sum_{h\in G}K(h\mid g)>0$. The exact outside probability $1-m_g$ uses normalization of the full periodic law. The endpoint comparison charges CHL for positive probability assigned to impossible paths. The positive comparison isolates shape after removing those paths.

Here +, 0 and NA count cells by K. Void counts defined zeros with surviving triples. Out is the maximum outside probability. TV1 and TV2 are unweighted row means on positive support at $\eta=0$. TV2-A uses endpoint support and Leak is the maximum CHL2 row mass there on impossible paths. Times include validation and both frozen controls where available.

| Y | + | 0 | NA | Void | Out | TV1 | TV2 | TV2-A | Leak | ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 5 | 30 | 5 | 0.000000 | 0.000000 | 0.000000 | 0.798794 | 0.798794 | 4.56 |
| 3 | 2 | 10 | 24 | 6 | 0.000000 | 0.000000 | 0.000000 | 0.703995 | 0.703995 | 3.44 |
| 5 | 6 | 12 | 18 | 8 | 0.000000 | 0.177778 | 0.163643 | 0.530210 | 0.677733 | 4.15 |
| 7 | 13 | 17 | 6 | 9 | 0.000000 | 0.189869 | 0.168678 | 0.486668 | 0.714102 | 5.48 |
| 11 | 25 | 11 | 0 | 3 | 0.014815 | 0.401491 | 0.363224 | 0.411211 | 0.328040 | 8.74 |
| 13 | 28 | 8 | 0 | 0 | 0.033670 | 0.385885 | 0.344673 | 0.344673 | 0.000000 | 10.53 |
| 17 | 28 | 8 | 0 | 0 | 0.051627 | 0.346408 | 0.303526 | 0.303526 | 0.000000 | 8.73 |
| 19 | 28 | 8 | 0 | 0 | 0.069902 | 0.315088 | 0.272653 | 0.272653 | 0.000000 | 9.59 |
| 23 | 28 | 8 | 0 | 0 | 0.086239 | 0.292137 | 0.249817 | 0.249817 | 0.000000 | 11.02 |
| 29 | 28 | 8 | 0 | 0 | 0.099801 | 0.275837 | 0.233396 | 0.233396 | 0.000000 | 12.72 |
| 31 | 28 | 8 | 0 | 0 | 0.112973 | 0.261729 | 0.219152 | 0.219152 | 0.000000 | 40.55 |
| 37 | 28 | 8 | 0 | 0 | 0.124267 | 0.251078 | 0.208054 | 0.208054 | 0.000000 | 13.3 |
| 41 | 28 | 8 | 0 | 0 | 0.134654 | 0.241968 | 0.198611 | 0.198611 | 0.000000 | 13.18 |
| 43 | 28 | 8 | 0 | 0 | 0.144730 | 0.233678 | 0.190057 | 0.190057 | 0.000000 | 10.47 |
| 47 | 28 | 8 | 0 | 0 | 0.154064 | 0.226430 | 0.182606 | 0.182606 | 0.000000 | 35.91 |

At 2 and 3 each positive row has a single choice. Its zero distance hides large support differences. Across all cutoffs, 13 neutral CHL2 endpoint rows have infinite reverse KL. From 13 on, within this grid every admissible triple supports a positive joint event. The increasing omitted mass limits conclusions about the full row.

## D03 · Factorial moments and history

Given $A_3$, let $N_U$ count future interior survivors and $p_i=V(H_3\cup\{i\})/V(H_3)$ for $g<i<g+h$. Put $T_k=E[\binom{N_U}{k}\mid A_3]$, evaluated as $L_k/L_0$ with the future interior. Then

$$
\begin{aligned}
\mu_{\rm future}&=T_1=\sum_i p_i, & c&=1/(\Theta\log x),\\
\Omega_{\rm path}&=c\mu_{\rm future}, & P_{\rm CHL2}&=\exp(-\Omega_{\rm path}),\\
Q_{\rm ind}&=\prod_i(1-p_i), & Q_{\rm future}&=\Pr(U\mid A_3)=1-\mu_{\rm future}+T_2+\sum_{k\ge3}(-1)^kT_k,\\
Q_{\rm future,history}&=\Pr(U\mid A_3,B), & F_{\rm history}&=\Pr(B\mid A_3)/Q_2 .
\end{aligned}
$$

The chain rule gives $P_{\rm BFT}=F_{\rm history}Q_{\rm future,history}$ whenever $Q_2>0$, $V(H_3)>0$ and $\Pr(B\mid A_3)>0$. If only the last probability vanishes, $P_{\rm BFT}=0$ directly and the conditional future is undefined. This last case did not occur on the feasible admissible grid. Exact multiplication checks the identity wherever defined. No product of zero with an undefined value is taken.

**First moment versus truncation.** Direct and local first moments agree on D01. The public intensity agrees with $c\mu$ to absolute tolerance $10^{-13}$ on admissible grid triples. At 47, $c=0.284644208$. This deterministic scale change is distinct from approximating a void by its first-order Bonferroni bound. Over 28 positive cells, the mean gap $Q_{\rm future}-(1-\mu)$ is 0.066703 using the unclipped bound. Mean $T_2$ is 0.069456. The mean signed remainder of orders three and higher is −0.002754, nonzero in five cases, all with $h=12$, reaching −0.022621 at $(8,12)$. These terms count joint events even under independence.

**Log differences.** Write $\mu=\mu_{\rm future}$. Successively replace the rescaled exponential by $\exp(-\mu)$, then the independent Bernoulli void, exact future void, history-conditioned future void and full correction. For positive K each intermediate factor is positive. Each line is the log of the next factor divided by the previous one. Only the signed components add to the total. The split is specific to this order of controls.

| Step | Mean | Mean absolute | Min | Max |
|---|---:|---:|---:|---:|
| scale | -0.306805 | 0.306805 | -0.745548 | 0.000000 |
| exponential | -0.079910 | 0.079910 | -0.256382 | 0.000000 |
| dependence | -0.056450 | 0.056450 | -0.267734 | 0.000000 |
| history_future | -0.072874 | 0.072874 | -0.305891 | 0.000000 |
| history_update | 0.067743 | 0.071364 | -0.046120 | 0.269205 |
| log_correction | -0.448296 | 0.500096 | -1.485605 | 0.269205 |

- **scale** is $\Omega_{\rm path}-\mu$. **exponential** is $\log Q_{\rm ind}+\mu$, isolating the exponential approximation at fixed single-site probabilities under independence.
- **dependence** is $\log(Q_{\rm future}/Q_{\rm ind})$. This isolates the aggregate effect of correlations beyond independent sites. The mean probability difference $Q_{\rm future}-Q_{\rm ind}$ is −0.020214.
- **history_future** is $\log(Q_{\rm future,history}/Q_{\rm future})$. Conditioning changes the future void in 14 of 28 cells. At $(12,8)$ it falls from 0.435785 to 0.320941, the largest absolute shift. **history_update** is $\log F_{\rm history}$. At this same pair $F_{\rm history}=1.049473$ and $P_{\rm BFT}=0.336819$.
- **log_correction** is $\log(P_{\rm BFT}/P_{\rm CHL2})$. The two history terms partially cancel on average. In six cells $P_{\rm BFT}>1$, reaching 1.308924 at $(12,2)$. Structural zeros stay separate throughout.

## D04–D05 · Discrepancy matrices

The reference raw weight is $w_*=R P_{\rm BFT}=K/\Theta$. The absolute probability is K. The restricted reference is $p_*=K/m_g$. Compare CHL1 $w=R e^{\eta h}$ and CHL2 $w=R P_{\rm CHL2} e^{\eta h}$ via the production log weights and normalized distributions. The four diagnostic weights multiply R by the corresponding factor in D03, with zero tilt. They serve only to measure differences between consecutive steps.

For any weight or probability $v$ report $v-v_*$, its absolute value, absolute relative error using $v_*$, and $\log(v/v_*)$ when positive. A zero reference leaves relative and log errors blank. In each row

$$
\log(p/p_*)=\log(w/w_*)+\log\!\left(\frac{\sum_h w_*}{\sum_h w}\right).
$$

At $(2,4)$ the raw weights agree for neutral CHL2, yet $K=0.302683$, $p_*=0.342042$ and $p=0.237851$. The row log normalization shift is −0.363290. Within-row odds cancel this shift. Use $p(h)/p(a)-p_*(h)/p_*(a)$ with $a=\min G_g^+$, including the zero difference at the anchor.

TV is half the sum of absolute probability errors per row. KL forward is $\sum_h p_*\log(p_*/p)$ in nats, reverse exchanges arguments. Zero numerator contributes zero, positive over zero gives infinity. No smoothing. Gap error is $\sum_h h(p-p_*)$. All means are unweighted across the indicated units. No DS1 frequencies enter these metrics.

### Positive support, Y = 47, neutral tilt

The first seven numeric columns average absolute errors over 28 cells for raw weights w, restricted probabilities p and anchored odds. Rel gives absolute relative error as a ratio. Log gives absolute log ratio. TV and gap error average over the six rows. Bal is the maximum absolute flow discrepancy defined in D06. The exact reference has zero errors throughout.

| Control | w abs | w rel | w log | p abs | p rel | p log | Odds | TV | Gap error | Bal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CHL1 | 0.931831 | 1.158817 | 0.621721 | 0.097041 | 0.631248 | 0.502160 | 0.559226 | 0.226430 | 1.672199 | 0.041987 |
| CHL2 | 0.666853 | 0.814612 | 0.500096 | 0.078260 | 0.504328 | 0.412341 | 0.408768 | 0.182606 | 1.340613 | 0.033148 |
| poisson | 0.221968 | 0.242752 | 0.204553 | 0.034434 | 0.215784 | 0.192922 | 0.153637 | 0.080346 | 0.547991 | 0.014424 |
| independent | 0.142323 | 0.140830 | 0.128537 | 0.022602 | 0.140856 | 0.129492 | 0.108514 | 0.052738 | 0.343316 | 0.010071 |
| future | 0.103715 | 0.083358 | 0.081490 | 0.015620 | 0.088985 | 0.084135 | 0.079311 | 0.036446 | 0.195468 | 0.007747 |
| conditional_future | 0.097651 | 0.066242 | 0.071364 | 0.010031 | 0.048514 | 0.047895 | 0.046335 | 0.023406 | 0.050152 | 0.004008 |

Here poisson uses $\exp(-\mu)$, independent uses $Q_{\rm ind}$, future uses $Q_{\rm future}$ and conditional_future uses $Q_{\rm future,history}$. The final update by $F_{\rm history}$ would recover the reference exactly. These distances are descriptive. The successive TV differences do not define independent additive errors.

### By preceding gap, Y = 47

Here n counts positive successors, Out is the absolute outside probability, and E* is the restricted exact mean. TV1/2 denote neutral CHL1/2. Gap error and both KL columns use neutral CHL2. The last two columns average TV over the ten frozen slopes of each model.

| g | n | Out | E* | TV1 | TV2 | Gap error | KL forward | KL reverse | Frozen 1 | Frozen 2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 0.115071 | 7.113722 | 0.193286 | 0.152049 | 1.025606 | 0.056918 | 0.060761 | 0.129614 | 0.143756 |
| 4 | 4 | 0.154064 | 5.421032 | 0.193044 | 0.148012 | 1.124417 | 0.061723 | 0.069724 | 0.133951 | 0.140495 |
| 6 | 6 | 0.107676 | 5.877792 | 0.195792 | 0.154365 | 1.257198 | 0.076901 | 0.083203 | 0.137699 | 0.147554 |
| 8 | 4 | 0.077019 | 6.637793 | 0.288644 | 0.238370 | 1.497441 | 0.135598 | 0.161862 | 0.225027 | 0.230093 |
| 10 | 4 | 0.101537 | 5.186496 | 0.227981 | 0.188257 | 1.594333 | 0.100087 | 0.102403 | 0.163668 | 0.180780 |
| 12 | 6 | 0.086396 | 5.689989 | 0.259835 | 0.214581 | 1.544683 | 0.120898 | 0.133710 | 0.196358 | 0.206356 |

### Frozen ALL terminal controls

Read the ten recorded slopes per model and cutoff from A04 at 31 and A02 at 47. Apply each unchanged to the small rows. The comparison reuses the fitted terminal multipliers on a restricted list. It does not reproduce original DS1 scores or full supports. Neutral means $\eta=0$ at the same cutoff. Min and max TV are extrema of the ten block means. Gap error, KL and frozen TV average over 60 block-rows per line. Bal is the maximum over them. No slopes were extrapolated to other cutoffs.

| Y | Model | Min eta | Max eta | Neutral TV | Frozen TV | Min TV | Max TV | Gap error | KL forward | KL reverse | Bal |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | CHL1 | -0.043521 | -0.043478 | 0.261729 | 0.201210 | 0.201182 | 0.201241 | 1.450391 | 0.113599 | 0.133391 | 0.035527 |
| 31 | CHL2 | -0.005437 | -0.005393 | 0.219152 | 0.211714 | 0.211684 | 0.211746 | 1.539485 | 0.124317 | 0.143690 | 0.037333 |
| 47 | CHL1 | -0.043567 | -0.043525 | 0.226430 | 0.164386 | 0.164358 | 0.164416 | 1.188911 | 0.075966 | 0.085474 | 0.029712 |
| 47 | CHL2 | -0.005676 | -0.005632 | 0.182606 | 0.174839 | 0.174810 | 0.174871 | 1.278426 | 0.084615 | 0.093804 | 0.031683 |

For both cutoffs the stronger negative CHL1 tilt reduces its TV more than the frozen CHL2 tilt reduces CHL2 TV. At 47, CHL2 has lower neutral TV in every row, while CHL1 has lower block-averaged frozen TV in every row. Each model uses its own recorded slopes. The comparison therefore measures the combined effect of shape and terminal control.

### By successor and pair coordinates

At 47 on positive support for neutral CHL2, group the same 28 cells separately by $h$, $S=g+h$ and signed $D=h-g$. Values are means within each group. Each projection counts each pair once.

| Axis | Value | n | w abs | p abs | p signed |
|---|---:|---:|---:|---:|---:|
| h | 2 | 4 | 0.280397 | 0.121725 | -0.121725 |
| h | 4 | 4 | 0.039954 | 0.088320 | -0.088320 |
| h | 6 | 6 | 0.420182 | 0.043493 | -0.041658 |
| h | 8 | 4 | 0.751201 | 0.045584 | 0.045584 |
| h | 10 | 4 | 0.984616 | 0.052738 | 0.052738 |
| h | 12 | 6 | 1.321019 | 0.116140 | 0.116140 |
| S | 6 | 2 | 0.000000 | 0.105264 | -0.105264 |
| S | 8 | 2 | 0.238237 | 0.059761 | -0.059761 |
| S | 10 | 2 | 0.359242 | 0.062187 | -0.062187 |
| S | 12 | 5 | 0.622347 | 0.078580 | -0.040434 |
| S | 14 | 4 | 0.528458 | 0.089424 | -0.035442 |
| S | 16 | 4 | 0.636346 | 0.053671 | 0.025116 |
| S | 18 | 4 | 0.953509 | 0.068904 | 0.050489 |
| S | 20 | 2 | 1.348657 | 0.114833 | 0.114833 |
| S | 22 | 2 | 1.005552 | 0.077262 | 0.077262 |
| S | 24 | 1 | 1.183519 | 0.111754 | 0.111754 |
| D | -10 | 1 | 0.421338 | 0.120640 | -0.120640 |
| D | -8 | 2 | 0.311616 | 0.122683 | -0.122683 |
| D | -6 | 1 | 0.315555 | 0.036831 | -0.036831 |
| D | -4 | 4 | 0.408757 | 0.063208 | -0.027263 |
| D | -2 | 5 | 0.350305 | 0.083732 | -0.043519 |
| D | 0 | 2 | 0.874557 | 0.056166 | 0.056166 |
| D | 2 | 5 | 0.750542 | 0.068729 | 0.010383 |
| D | 4 | 4 | 0.937488 | 0.077424 | 0.053495 |
| D | 6 | 1 | 1.100879 | 0.098448 | 0.098448 |
| D | 8 | 2 | 1.128550 | 0.074148 | 0.074148 |
| D | 10 | 1 | 1.315446 | 0.104514 | 0.104514 |

Longer successors receive excess probability in this window. These projections mix row, length and support effects. They do not establish an additional arithmetic mechanism or reopen the [Holt length confound](../supplemental_audits/holt_survival_interval_revised_interpretation.md).

## D06 · Reflection, reversibility and memory

Reflection of the wheel reverses each adjacent pair. A counts both orientations directly and B evaluates both ordered events separately. The integer residual $C_{gh}-C_{hg}$ vanishes throughout D01 and the sweep. For the full law with $\pi_g=C_g/\varphi(M)$,

$$
\pi_g K(h\mid g)=C_{gh}/\varphi(M)=\pi_h K(g\mid h).
$$

The rational balance residual is exactly zero on every tested feasible pair, including at the larger cutoffs where the full wheels were never materialized. For restricted transitions use $\pi_g^G=\sum_{h\in G}C_{gh}/\sum_{u,v\in G}C_{uv}$. This accounts for the change in normalization and again gives zero exact residual. In the matrices Bal measures $\max_{g,h}|\pi_g^G p(h\mid g)-\pi_h^G p(g\mid h)|$ for the comparison model with zero flow from unsupported rows. A nonzero residual measures departure from **this** marginal. It does not rule out a different reversible measure for the model.

At $Y=5$, $K(2\mid6)=1/2$ and $K(6\mid2)=1/3$. Joint symmetry allows asymmetry of conditional probabilities. On the cyclic sequence, after the two gaps $(6,4)$ the next gap is 2 with probability one, whereas $K(2\mid4)=2/3$. Thus the pair kernel is reversible while the observed gap sequence fails the first-order Markov property. A later CHL4 review could use this as a check on interpretations of memory and orientation. CHL4 remains unchanged.

## D07 · Coverage, cost and validation boundary

The only DS1 frequency operation was to sum existing positive counts and count occupied pairs in the ten parent-wide tables. The grid contains 28 of 9,435 distinct observed pairs, 280 of 67,241 occupied block-pairs and **10,586,182 of 78,934,825** transitions. All observed grid pairs are positive in the fixed sieve at 47. The remaining 86.5887% of transitions are outside this comparison window. This empirical coverage is distinct from the conditional sieve tail in D02. In particular it cannot be inferred by averaging Out.

### Reproduce with the existing pytest suite

Use the repository environment in the project root. With the optional research root unset the audit runs without DS1 or saved parameters. In a fresh PowerShell session run

~~~powershell
$env:AST019_EXPORT = '1'
python -B -X utf8 -m pytest -p no:cacheprovider -q -s tests/test_ast019_oracles.py
python -B -X utf8 -m pytest -p no:cacheprovider -q -s tests/test_ast019_comparison.py
~~~

For the reviewed frozen run, set the root containing the existing local artifacts. Use the current directory if they are present in this checkout. Otherwise substitute the path to the research checkout.

~~~powershell
$env:AST019_RESEARCH_ROOT = (Get-Location).Path
$env:AST019_EXPORT = '1'
python -B -X utf8 -m pytest -p no:cacheprovider -q --tb=short
~~~

The frozen mode checks Y, path activation and log height in `chl2_config.json`, SHA-256 of `chl2_metrics_by_block.csv`, ten finite ALL slopes for each of `CHL1_ratio_only_cond_eta` and `CHL2_path_excl_cond_eta`, and the total transition count. Missing or changed inputs must be investigated before reusing the tables.

| Directory under `outputs/` | SHA-256 of metrics |
|---|---|
| `v2_release_chl2_y_sweep/Y31` | `eed05e02ebbd7b98f03f445a9107f87237c03a168fd2e1418ef32ed3b60b88f9` |
| `v2_release_chl2_main` | `56d3f2a32ed0308fdb22a08f9d040b27ca6736fd4633da9f02bd26db3dd0a3c1` |

The aggregate files are `data/ds1_1e11_w2e9_g2400/blocks/parent_wide_B01.csv.gz` through `B10`. No regeneration is needed. With export enabled the second test module writes to ignored `outputs/ast019/neutral/` or `outputs/ast019/frozen/`. Exact probability fields use rational strings or integers. Parse ratios as fractions before numerical aggregation. Empty fields denote undefined or inapplicable quantities.

| Local file | Contents and grouping |
|---|---|
| `factors.csv` | One row per Y,g,h, including counts, V, Q, K, path factors and moment terms. For D03 group positive cells at 47. |
| `rows.csv` | One row per Y, support, model, block and g. Block 0 means neutral. Use support `positive` except for the explicit `endpoints` comparison. |
| `pairs.csv` | Same key plus h, S and D. Pair errors use model minus reference. For each projection group separately by the named axis. |
| `telemetry.json` | Per-cutoff wall times, exact counts, platform, run totals and optional coverage. |

**Test record.** The full frozen run passed 45 tests in 19.81 s on Windows 11, Python 3.13.13, 24 logical CPUs. The progressive test measured 0.568 s through export of 540 factor records, 1,096 row summaries and 4,918 pair comparisons including controls. This includes coverage reads. Per-cutoff timings exclude coverage and export. Wall times vary. CHL values, tilts, logs and distances are floating-point evaluations. Counts, voids, exact kernels, outside mass and balance identities for the reference are rational. No stochastic sampling or parameter optimization was used.

**Replication without research inputs.** The ten Phase D tests passed in 1.10 s. The two exports of `factors.csv` were byte-identical (SHA-256 `154d8c9270367962036f75f7c77d8c5a8b1f4a98f8e7d2a3759eb57a376f73f4`). All 616 neutral row summaries and 2,678 neutral pair comparisons matched the block 0 records of the frozen run exactly.

**Files added.** [Exact oracles](../supplemental_audits/ast019/oracles.py), [comparison functions](../supplemental_audits/ast019/comparison.py), [D01 tests](../tests/test_ast019_oracles.py), [sweep and memory tests](../tests/test_ast019_comparison.py) and this report. The tests call the existing kernel and telemetry interfaces. There is no separate runner. The manuscript, production kernels, path term, audited outputs and parameters remain frozen.

### Proposed next review, subject to authorization

1. Predeclare a larger evaluation mask from training-block coverage, lock the held-out blocks and report retained mass by row and block. Preserve impossible and missing events as separate categories. Avoid selecting support by the eventual held-out scores.
2. Budget exact local calculations by the number of viable interior candidates. The current code computes full sums under a small-window guard. Its Bonferroni method checks partial bounds from those sums and saves no enumeration work. Before large jobs, review a genuinely truncated implementation with odd/even certificates or exact dynamic programming over uncovered sites, merging identical masks with integer multiplicities. Bound the ratio by joint lower over previous upper and joint upper over previous lower when the latter is positive. If positivity is unresolved, report inconclusive. Apply the same discipline to row mass and normalization. Keep unresolved tail mass explicit.
3. On authorized common supports compare frozen controls and exact or certified rows using held-out log score, calibration and expected-gap errors, with paired block uncertainty. Report infinite losses separately. Check training provenance before calling any score out of sample. Assess a variable cutoff only after specifying origin sampling and the order of conditioning.
4. Seek separate review for any scientific changes, further DS1 audit or editorial integration. These results establish a finite discrepancy and its components. Full-support magnitude, prime prediction and publication approval remain open.
