# AST-019 · D08 · Density-matched BFT–Granville control

2026-12-20 · Baseline **824ec6d** · [D01–D07](AST_019_FIXED_SIEVE_AUDIT.md) · [Phase C](AST_019_BFT_CHL2_MATH.md) · [BFT v3 record](AST_019_BIBLIOGRAPHY.md)

**Decision for review.** CHL2's path intensity is exactly the conditional first moment of the future interior in the density-matched control. The exponential approximates the void, and the previous gap still changes the correct weight. At $Y=47$ and $\eta=0$ the mean restricted row TV of CHL2 is **0.0070321** against the hybrid, compared with **0.182606** against the fixed sieve. This comparison changes the target law, including its higher moments. It provides no evidence of an implementation defect or a change in predictive accuracy on primes.

**Main limitation.** Between 60.75% and 65.99% of each hybrid row at 47 lies beyond 12. The small distances concern renormalized short successors only. AST-019 remains open. E01, scientific changes and editorial integration await separate review.

## 1 · Construction and proof

We use “BFT–Granville control” as a descriptive name for this audit's construction. It is our fixed-cutoff diagnostic. The variable-cutoff process discussed in Phase C is a different law.

At every prime $p\le Y$ choose one forbidden class uniformly and independently across primes. Use that class everywhere. Given the resulting sieve, retain each surviving **integer** with probability $c$, independently across integers and independently of the classes. Two different sites a primorial apart share their first-stage status but use separate coins.

For a finite set of distinct sites $H$, let $A_H$ denote first-stage survival and $A_H^{(c)}$ denote retained survival (the superscript indicates the parameter, never a complement). Conditional on $A_H$, exactly $|H|$ coins must succeed. Hence

$$
V_c(H)=\Pr(A_H^{(c)})=c^{|H|}V_Y(H),\qquad
V_Y(H)=\prod_{p\le Y}(1-\nu_p(H)/p).
$$

This includes the empty set. With $\Theta_Y=V_Y(\{0\})$ and $x>1$ take $c=1/(\Theta_Y\log x)$. The one-site density $\rho=c\Theta_Y=1/\log x$. A value $c>1$ is infeasible by thinning and is rejected without clipping. At zero there are no retained endpoints. All 15 audited cutoffs have $0<c<1$. At 47, $\Theta_Y=0.138704092636$, $c=0.284644207582$, $\rho=0.039481316537$.

For a finite interior $I$ disjoint from $H$ and $V_Y(H)>0$, let $N_I$ count first-stage survivors in $I$. Conditioning on the endpoint coins does not change the conditional distribution of the first-stage classes. Given those classes, all $N_I$ interior coins must fail. Expanding the generating function gives

$$
\begin{aligned}
Q_c(H,I)&=\Pr(\text{no retained sites in }I\mid A_H^{(c)})
 =E[(1-c)^{N_I}\mid A_H]\\
 &=\sum_{k=0}^{|I|}(-c)^k T_k,\qquad
 T_k=E\left[\binom{N_I}{k}\mid A_H\right]
 =\sum_{\substack{J\subseteq I\\ |J|=k}}\frac{V_Y(H\cup J)}{V_Y(H)} .
\end{aligned}
$$

The last equality counts surviving subsets. Thus the retained binomial factorial moments are $c^kT_k$. An empty interior gives one, including at $c=1$ with $0^0=1$. If $I$ intersects the conditioned endpoints the void is impossible and this disjoint-set formula does not apply.

### Absolute kernel, domain and normalization

For positive gaps $g,h$ use $H_2=\{0,g\}$, $H_3=\{0,g,g+h\}$ and open integer interiors $I_1=(0,g)$, $I_2=(g,g+h)$. Write $B,U$ for their respective retained voids. Set $Q_2=Q_c(H_2,I_1)$ and $Q_3=Q_c(H_3,I_1\cup I_2)$. Define $J_2(g)=\Pr(A_{H_2}^{(c)}\cap B)$ and $J_3(g,h)=\Pr(A_{H_3}^{(c)}\cap B\cap U)$. Each is zero for forbidden endpoints, otherwise $J_j=V_c(H_j)Q_j$. The latter event implies the former. Whenever $J_2>0$ and $V_Y(H_3)>0$,

$$
K_c(h\mid g)=\frac{J_3(g,h)}{J_2(g)}
=c\Theta_Y R_Y P_c,\qquad
R_Y=\frac{V_Y(H_3)}{\Theta_Y V_Y(H_2)},\qquad
P_c=Q_3/Q_2 .
$$

- A zero $J_2$ leaves the row undefined. If $J_2>0$ and the triple is forbidden then $K_c=0$ directly and $Q_3,P_c$ are undefined.
- For $0<c<1$ every admissible endpoint set has $Q_c\ge(1-c)^{|I|}>0$. Feasible rows therefore coincide with admissible pairs and positive cells on those rows with admissible triples. At $c=1$ the original joint void can vanish. Use the fixed-sieve domain in D01.
- Given a feasible first gap, every underlying wheel has infinitely many future opportunities. The chance of no success in the next $n$ such sites is $(1-c)^n\to0$. The events indexed by next gap partition the conditioning event up to probability zero. Thus $\sum_{h\ge1}K_c(h\mid g)=1$. This proves the tail identity used below without enumerating an infinite support.

### First moment and path exclusion

For $i\in I_2$, put $p_i=V_Y(H_3\cup\{i\})/V_Y(H_3)$. Conditional on $A_{H_3}^{(c)}$ the retained single-site probability is $cp_i$. Since $\mathfrak S_Y(H)=V_Y(H)/\Theta_Y^{|H|}$,

$$
\mu_c=cT_1=\sum_{i\in I_2}cp_i
=\frac{1}{\log x}\sum_{i\in I_2}
\frac{\mathfrak S_Y(H_3\cup\{i\})}{\mathfrak S_Y(H_3)}
=\Omega_{\rm path}(g,h;x).
$$

The equality uses the common cutoff, admissible triple, distinct interior sites, even gaps and $Y\ge2$. Odd offsets have probability zero. This is the moment given the endpoints alone. The extra event B would in general change it. We independently compared the factorial term, a sum over all individual sites including odd ones, and the even-site public [kernel](../chl_kernel/models.py). The first two agree rationally and the third to absolute tolerance $10^{-13}$ on every admissible grid triple. The intensity identity does not give $Q_c=\exp(-\mu_c)$.

## 2 · Exclusion, history and the four C05 cases

Write $Q_f=\Pr(U\mid A_{H_3}^{(c)})$, $Q_{fh}=\Pr(U\mid A_{H_3}^{(c)},B)$ and $F=\Pr(B\mid A_{H_3}^{(c)})/Q_2$. The chain rule gives $P_c=FQ_{fh}$ if these quantities exist. If the third endpoint rules out B, the joint void probability is zero and $Q_{fh}$ undefined. That possibility matters at $c=1$. For the density-matched grid all admissible triples have positive history probability.

Let $A=\prod_{5\le p\le47}(p-3)/(p-2)$ and $B_0=\prod_{5\le p\le47}(p-4)/(p-3)$ over primes. Write $a=cA$, $b=cB_0$. In each C05 configuration the relevant interior contains at most one possible first-stage survivor at a time, by the mod 2 and mod 3 constraints in Phase C. Its chance of retention introduces one factor $c$. The first two rows have $Q_2=1-a$, the last two $Q_2=1$. In order, $Q_3$ is $1-b,1-4b/3,1,1-b$ and $\mu_c$ is $0,0,0,b$.

| g | h | Q2 | Q3 | P_c | exp(−μ_c) | Absolute K_c |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 2 | 0.9138431 | 0.9419583 | 1.0307659 | 1.0000000 | 0.0444038 |
| 6 | 4 | 0.9138431 | 0.9226110 | 1.0095946 | 1.0000000 | 0.0652377 |
| 2 | 4 | 1.0000000 | 1.0000000 | 1.0000000 | 1.0000000 | 0.0861569 |
| 2 | 6 | 1.0000000 | 0.9419583 | 0.9419583 | 0.9436106 | 0.0811562 |

At $(6,2)$, $A>B_0$ implies $P_c>1$ for every $0<c\le1$. This is an update of the probability of B. In general $P_c>1$ precisely when $Q_3>Q_2$. It occurs in **62** grid cells. For the sampled cutoffs the complete list is $(6,2),(10,2),(12,2)$ from 5 onwards, $(6,4)$ from 7 and $(12,4)$ from 11. The maximum at 47 is 1.0595270 at $(12,2)$. The fixed-sieve case $(8,4)$ now gives 0.9986470. The pointwise equality at $(2,4)$ persists.

### Terminal tilt obstruction rederived

Within-row normalization cancels in odds. For $g=6$ compare $h=4$ to 2, and for $g=2$ compare $h=6$ to 4. Equating the ratios to the hybrid requires

$$
2\eta_6=\log\frac{1-4b/3}{1-b},\quad
2\eta_2^{(1)}=\log(1-b),\quad
2\eta_2^{(2)}=\log(1-b)+b.
$$

Here $0<b<3/8$ from the factors at 5 and 7 and $c<1$. The first ratio exceeds $1-b$ because $1-4b/3-(1-b)^2=b(2/3-b)>0$. Also

$$
2\eta_6=\log\left(1-\frac{b}{3(1-b)}\right)
<-\frac{b}{3(1-b)}
<-\frac{b^2}{2(1-b)}
\le\log(1-b)+b,
$$

where the final bound follows from the power series starting at order two. Thus $\eta_2^{(1)}<\eta_6<\eta_2^{(2)}$. At 47 these values are −0.029897150175, −0.010376624930 and −0.000876287247. Neither model admits a common matching slope. For CHL2 the inequality between rows reverses relative to the fixed comparison. The tests substitute each necessary slope into its two-point row solely to check the derivation.

## 3 · Numerical decomposition at 47

The 28 positive cells have the same endpoints as in D07 at this cutoff. The first-moment scale residual $\Omega_{\rm path}-\mu_c$ is identically zero. For the future void, mean $c^2T_2$ is 0.00562752 and the mean signed contribution from orders three and higher is −0.00006350. The difference from the linear approximation $1-\mu_c$ therefore averages 0.00556402.

Use $Q_{\rm ind}=\prod_{i\in I_2}(1-cp_i)$ as the diagnostic that treats **the retained site indicators** as independent after conditioning on the endpoints. The actual coins are independent, but the sieve induces dependence among the site indicators. Isolate that difference by the following path through controls.

| Entry | Log contribution |
|---|---|
| exponential | $\log Q_{\rm ind}+\mu_c$ |
| dependence | $\log(Q_f/Q_{\rm ind})$ |
| history_future | $\log(Q_{fh}/Q_f)$ |
| history_update | $\log F$ |
| log_correction | Sum of the four signed terms, $\log P_c+\mu_c$ |

| Entry | Mean | Mean absolute | Min | Max |
|---|---:|---:|---:|---:|
| exponential | -0.0053597 | 0.0053597 | -0.0163709 | 0.0000000 |
| dependence | -0.0025681 | 0.0025681 | -0.0124870 | 0.0000000 |
| history_future | -0.0027863 | 0.0027863 | -0.0100936 | 0.0000000 |
| history_update | 0.0144302 | 0.0152506 | -0.0091395 | 0.0578226 |
| log_correction | 0.0037162 | 0.0155812 | -0.0407752 | 0.0578226 |

The mean absolute raw log discrepancy falls from 0.500096 in D07 to 0.0155812 here. The history update is the largest individual term in this decomposition. Mean $Q_f-Q_{\rm ind}$ is −0.00200744 and mean $Q_{fh}-Q_f$ is −0.00225209. The history terms can offset each other. Absolute terms need not sum to the absolute discrepancy. The D07 scale term describes a difference of densities. Changing c also changes higher moments and the previous void, so subtracting that single term from D07 would not produce D08.

## 4 · Comparison design and cutoff sweep

Reuse $G=\{2,4,6,8,10,12\}$ for both coordinates and $x=10^{11}$ throughout. The reference raw weight is $R P_c=K_c/\rho$. Fixed raw weights are $R P_{\rm BFT}=K_Y/\Theta_Y$. CHL weights use the original public functions with terminal multiplier $\exp(\eta h)$. The raw comparison strips the constant one-site density from each generative law. Absolute probabilities and weights are recorded separately. No absolute tail is imputed to a CHL weight.

For each row use **all positive hybrid successors in G**. This includes every possible fixed successor in G whenever the fixed row exists. Normalize each law separately on that list and record both exact outside masses $1-\sum_{h\in G}K(h\mid g)$. Fixed zeros remain zero. A missing fixed row has no distance, mean or tail. We never normalize an empty list. CHL controls use all six hybrid rows at each Y.

The 540 cells comprise 428 positive hybrid transitions and 112 forbidden triples. Among the 428, 327 were positive before thinning, 31 had a defined fixed zero and 70 had no fixed conditional row. For example at $Y=5$ the joint gap $(6,6)$ becomes possible and $g=10$ acquires a row. At 2 the hybrid law is geometric on even gaps, $K_c(h\mid g)=c(1-c)^{h/2-1}$, whereas only $(2,2)$ occurs on the original wheel.

H+ and F+ count positive pairs. Rows F counts defined fixed comparison rows. Inf counts infinite forward KL values against fixed. Out gives the hybrid outside range. TV1, TV2 and TVF are mean row total variations from the hybrid at zero tilt for CHL1, CHL2 and the fixed sieve. TVF averages only the indicated fixed rows. Times are per cutoff, including checks and any available frozen controls.

| Y | c | H+ | F+ | Rows F | Inf | Out min | Out max | TV1 | TV2 | TVF | ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.0789626 | 36 | 1 | 1 | 1 | 0.6104688 | 0.6104688 | 0.0613799 | 0.0024333 | 0.7972880 | 20.6 |
| 3 | 0.1184439 | 28 | 2 | 2 | 2 | 0.6039482 | 0.6039482 | 0.0627015 | 0.0037550 | 0.7009382 | 12.7 |
| 5 | 0.1480549 | 28 | 6 | 3 | 3 | 0.5862497 | 0.6236539 | 0.0579140 | 0.0077907 | 0.5264932 | 12.2 |
| 7 | 0.1727308 | 28 | 13 | 5 | 5 | 0.5902502 | 0.6417416 | 0.0553620 | 0.0078829 | 0.4799117 | 15.2 |
| 11 | 0.1900038 | 28 | 25 | 6 | 2 | 0.5958548 | 0.6478159 | 0.0539629 | 0.0075978 | 0.4046158 | 16.1 |
| 13 | 0.2058375 | 28 | 28 | 6 | 0 | 0.5997578 | 0.6519476 | 0.0526481 | 0.0074025 | 0.3382421 | 14.3 |
| 17 | 0.2187023 | 28 | 28 | 6 | 0 | 0.6019464 | 0.6542200 | 0.0519508 | 0.0072966 | 0.2967105 | 14.5 |
| 19 | 0.2308525 | 28 | 28 | 6 | 0 | 0.6036743 | 0.6559996 | 0.0514129 | 0.0072136 | 0.2659127 | 15.6 |
| 23 | 0.2413458 | 28 | 28 | 6 | 0 | 0.6048280 | 0.6571782 | 0.0510626 | 0.0071585 | 0.2431271 | 18.7 |
| 29 | 0.2499652 | 28 | 28 | 6 | 0 | 0.6055379 | 0.6578988 | 0.0508513 | 0.0071248 | 0.2267375 | 20.0 |
| 31 | 0.2582974 | 28 | 28 | 6 | 0 | 0.6061560 | 0.6585247 | 0.0506688 | 0.0070956 | 0.2125197 | 41.6 |
| 37 | 0.2654723 | 28 | 28 | 6 | 0 | 0.6065843 | 0.6589570 | 0.0505437 | 0.0070754 | 0.2014779 | 17.6 |
| 41 | 0.2721092 | 28 | 28 | 6 | 0 | 0.6069310 | 0.6593061 | 0.0504430 | 0.0070591 | 0.1921675 | 20.8 |
| 43 | 0.2785879 | 28 | 28 | 6 | 0 | 0.6072453 | 0.6596223 | 0.0503521 | 0.0070444 | 0.1837229 | 19.3 |
| 47 | 0.2846442 | 28 | 28 | 6 | 0 | 0.6075071 | 0.6598853 | 0.0502767 | 0.0070321 | 0.1763669 | 39.6 |

### Neutral comparisons at 47

Errors use comparator minus hybrid. For raw weights w and restricted probabilities p, the pair records contain signed, absolute, absolute relative and log-ratio errors. Relative errors require a positive reference and log ratios require both positive. Anchored odds are $p(h)/p(a)$ with the smallest shared positive $a$ in the row, falling back to the smallest hybrid successor when the fixed row is undefined. Columns w abs, w log, p abs and Odds give mean absolute differences over cells including the anchor. TV, KL and expected successor error average over rows. Forward KL is hybrid to comparator in nats. Reverse exchanges the measures. A positive numerator over zero gives infinity, zero numerators contribute zero. No smoothing or DS1 weighting.

| Model | w abs | w log | p abs | Odds | TV | KL forward | KL reverse | Gap error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CHL1 | 0.2779573 | 0.1292800 | 0.0215472 | 0.1737686 | 0.0502767 | 0.0066531 | 0.0067100 | 0.3723739 |
| CHL2 | 0.0296856 | 0.0155812 | 0.0030138 | 0.0276411 | 0.0070321 | 0.0001913 | 0.0001909 | 0.0407877 |
| fixed | 0.6540850 | 0.4925378 | 0.0755858 | 0.3854577 | 0.1763669 | 0.0949807 | 0.0857370 | -1.2998255 |
| poisson | 0.0296856 | 0.0155812 | 0.0030138 | 0.0276411 | 0.0070321 | 0.0001913 | 0.0001909 | 0.0407877 |
| independent | 0.0259886 | 0.0136259 | 0.0024642 | 0.0228899 | 0.0057497 | 0.0001408 | 0.0001404 | 0.0252271 |
| future | 0.0262452 | 0.0138981 | 0.0022603 | 0.0201949 | 0.0052740 | 0.0001254 | 0.0001251 | 0.0166162 |
| conditional_future | 0.0285161 | 0.0152506 | 0.0021597 | 0.0176968 | 0.0050393 | 0.0001045 | 0.0001043 | 0.0103173 |

The hybrid itself has zero discrepancy. Diagnostic weights multiply R by $\exp(-\mu_c)$, $Q_{\rm ind}$, $Q_f$ and $Q_{fh}$ respectively. The poisson control matches neutral CHL2 as required by the first-moment identity. Including F with $Q_{fh}$ would recover the reference exactly. None of these diagnostics changes a production model.

For each preceding gap, n counts retained entries, E is the restricted hybrid mean and Gap error is the CHL2 mean minus E.

| g | n | Hybrid out | Fixed out | E | TV1 | TV2 | TVF | Gap error |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 0.6404691 | 0.1150712 | 8.1181703 | 0.0443125 | 0.0030757 | 0.1489732 | 0.0211582 |
| 4 | 4 | 0.6598853 | 0.1540642 | 6.5208131 | 0.0483317 | 0.0032992 | 0.1447123 | 0.0246357 |
| 6 | 6 | 0.6453306 | 0.1076756 | 7.1063630 | 0.0449804 | 0.0059490 | 0.1520922 | 0.0286275 |
| 8 | 4 | 0.6075071 | 0.0770189 | 8.0723676 | 0.0612120 | 0.0118862 | 0.2274317 | 0.0628667 |
| 10 | 4 | 0.6429928 | 0.1015371 | 6.7407383 | 0.0479844 | 0.0083093 | 0.1799965 | 0.0400910 |
| 12 | 6 | 0.6371435 | 0.0863963 | 7.1673248 | 0.0548393 | 0.0096734 | 0.2049955 | 0.0673474 |

### Terminal controls and provenance

First evaluate $\eta=0$. Next apply each model's unchanged ALL slopes from A04 at Y=31 and A02 at Y=47, using all ten blocks. Finally use **one common diagnostic** $\eta=-1/\log x$ for both CHL controls at all 15 cutoffs. This choice uses only the target density as an exponential rate. It serves as a sensitivity check, carries no fitted interpretation and leaves the hybrid and fixed laws unchanged.

Frozen TV and KL average over 60 block-rows per line. Min and max are extrema of the ten block mean TVs. Gap errors are for frozen and common controls respectively.

| Y | Model | Neutral TV | Frozen TV | Min TV | Max TV | Common TV | Frozen KL fwd | Frozen KL rev | Gap frozen | Gap common |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | CHL1 | 0.0506688 | 0.0187681 | 0.0187434 | 0.0187912 | 0.0145819 | 0.0009294 | 0.0009301 | -0.1075001 | -0.0629329 |
| 31 | CHL2 | 0.0070956 | 0.0068237 | 0.0068107 | 0.0068356 | 0.0513249 | 0.0001328 | 0.0001327 | -0.0184058 | -0.3908758 |
| 47 | CHL1 | 0.0502767 | 0.0190525 | 0.0190278 | 0.0190755 | 0.0147558 | 0.0009571 | 0.0009579 | -0.1109146 | -0.0658324 |
| 47 | CHL2 | 0.0070321 | 0.0069368 | 0.0069237 | 0.0069487 | 0.0513815 | 0.0001365 | 0.0001364 | -0.0213993 | -0.3913033 |

At 47 the own-slope result favors CHL2 in distance to the hybrid. The common negative rate changes the ordering. It penalizes longer gaps in both models even though CHL2 already contains path attenuation. No single terminal setting establishes a universal ranking.

**Provenance finding.** The [original evaluator](../paper_audits/chl2_consecutive_exclusion_audit.py#L599-L617) computes the target mean from positive H counts, solves for $\eta$ and evaluates log probabilities on that same frame. The [per-filter calls](../paper_audits/chl2_consecutive_exclusion_audit.py#L714-L734) pass the current block to both models. The tests verify cutoff, height, path flag, block IDs and both metric file hashes documented in [D07](AST_019_FIXED_SIEVE_AUDIT.md). The frozen values carry information from their own DS1 blocks. Reusing these ten blocks with these slopes cannot establish held-out performance. The height is the recorded DS1 scale, the cutoffs and grid come from D07, and c and the common slope are deterministic functions of the specified inputs. No parameter was fitted here.

## 5 · Symmetry and memory

Reflection permutes the vector of forbidden classes measure-preservingly and reflects independent site coins. It interchanges the two gaps, hence $J_3(g,h)=J_3(h,g)$. At a retained origin $\pi_g=J_2(g)/\rho$. The flow $\pi_gK_c(h\mid g)=J_3(g,h)/\rho$ is symmetric. After restriction, use the marginal proportional to $\sum_{h\in G}J_3(g,h)$. Dividing each retained row by its own mass then gives the same symmetric flows up to a common constant. Both balance residuals are exactly zero in rational arithmetic for the evaluated c on every grid cell. This leaves conditional row probabilities free to be asymmetric, as the C05 entries illustrate.

At $Y=3$ the first-stage gaps alternate between 2 and 4. For $0<c<1$ the pair $(2,6)$ has positive probability and $K_c(2\mid6)=c/2$. Indeed either phase can give gap 6 by skipping one survivor. Only one of those phases permits a next gap 2. But the word $(2,6,2)$ requires endpoints $\{0,2,8,10\}$, covering all classes modulo 3. Its probability is zero. A first-order Markov law would give positive probability. The reversible pair kernel therefore does not imply first-order memory for the hybrid sequence.

## 6 · Independent checks, artifacts and reproduction

**Exact rational tests.** For $c=1/3$, [direct enumeration](../tests/test_ast019_hybrid.py) loops over all wheel shifts admitting the first two sites and every independent retention configuration on surviving integer positions in $[0,g+h]$. Shifts lacking those two sites contribute zero. For $c=a/b$, width $w$, $n$ available sites and $k$ retained sites the weight per configuration is $a^k(b-a)^{n-k}b^{w-n}$ with denominator $M b^w$ across all shifts. The check sums weights, counts events directly and counts retained future sites. It never uses the factorial formula to compute its probabilities.

| Y | 2 | 3 | 5 | 7 | 11 | 13 |
|---|---:|---:|---:|---:|---:|---:|
| Configurations | 31,752 | 4,500 | 6,188 | 19,972 | 148,956 | 1,419,768 |

All **1,631,136** configurations across 216 windows agreed in aggregate with the local-product method for endpoint and joint events, conditional kernel, first moment, future void, conditioned future and history ratio. At $c=1$ all 216 kernels and joint counts recover the D01 wheel law. Other tests cover $c=10^{-12}$ and $1-10^{-12}$, including a joint void of $10^{-120}$ at $(12,12)$ on the parity wheel, infeasible retention, empty interiors, forbidden endpoints, impossible fixed paths and null denominators.

**Density evaluation.** At the specified height we round $\log x$ to 50 significant decimal digits, form a rational approximation to c and use fractions for the ensuing polynomial sums, ratios, identities and balance checks. This avoids near-zero cancellation. These are numerical evaluations of the logarithmic parameter. Exact rational checks at prescribed c remain separate. CHL function calls, logs, metrics and exported D08 numbers use floating point. At higher cutoffs the second check is algebraic, including symmetry, chain rule and the production intensity. No full wheel was enumerated beyond 13.

**Changes.** Added [hybrid functions](../supplemental_audits/ast019/hybrid.py), [independent tests](../tests/test_ast019_hybrid.py) and this report. Extended the [existing row comparison](../supplemental_audits/ast019/comparison.py) with a selectable reference correction and odds anchor and the [existing pytest sweep](../tests/test_ast019_comparison.py) with D08 controls, checks and planning counts. No standalone runner, production edit or scientific output is included.

With the [repository environment](REPRODUCE_V2_0_0.md) in a fresh PowerShell session at the project root, run the tests without research inputs first.

~~~powershell
$env:AST019_EXPORT = '1'
python -B -X utf8 -m pytest -p no:cacheprovider -q -s tests/test_ast019_hybrid.py
python -B -X utf8 -m pytest -p no:cacheprovider -q tests/test_ast019_oracles.py tests/test_ast019_comparison.py
~~~

For the frozen suite use the research checkout containing the D07 artifacts. Substitute that path if the artifacts are outside the current checkout.

~~~powershell
$env:AST019_RESEARCH_ROOT = (Get-Location).Path
$env:AST019_EXPORT = '1'
python -B -X utf8 -m pytest -p no:cacheprovider -q --tb=short
~~~

- **55 tests passed in 24.56 s** on Windows 11 with Python 3.13.13. The D08 sweep through export took 0.612 s including coverage reads and excluded the separate independent tests. Results comprise 540 factor records, 1,037 row summaries and 4,902 pair comparisons. The two no-input commands passed 9 and 11 tests. All 540 factor records, 797 row summaries and 3,782 pair comparisons shared across the two runs matched exactly.
- The opt-in exports use ignored `outputs/ast019/hybrid/neutral/` and `outputs/ast019/hybrid/frozen/`. The former includes the common-rate diagnostic. `factors.csv` stores cells and moments, `rows.csv` stores metrics and tails, `pairs.csv` stores weights, probabilities, odds and errors with g,h,S,D. `telemetry.json` records times and optional coverage. Group by Y, mode, model, block and g. Blank fields are undefined or inapplicable. Frozen-run `factors.csv` SHA-256 is `786df6cb1e7395e0d805a2e273efe4ba29470b0131d3ef5c83e2fc1846c6812f`.
- Only existing aggregate counts were read for coverage. No parameter solve, prime generation, DS1 model scoring or extension of the kernel evaluation window was run.

## 7 · Proposed E01 budget and review gates, not executed

### Potential coverage

The denominator is 78,934,825 recorded transitions. D08 retains the D07 square covering 13.4113%. The following **alternative** triangular masks count existing frequencies by total span only. No law was evaluated on the expanded masks. For $S\le 2n$, positive even gaps give $n(n-1)/2$ ordered pairs before admissibility checks. At span $2j$ there are $j-2$ even interior sites, hence at most $2^{j-2}$ joint subsets per pair. The last column sums $(j-1)2^{j-2}$ from 2 through n per cutoff. It bounds unpruned joint-void terms only, excluding auxiliary voids and per-prime work.

| Max S | Observations | Coverage % | Pairs | Peak subsets | Total joint terms |
|---:|---:|---:|---:|---:|---:|
| 24 | 16999097 | 21.5356112 | 66 | 1024 | 20481 |
| 32 | 26957483 | 34.1515712 | 120 | 16384 | 458753 |
| 40 | 35744325 | 45.2833398 | 190 | 262144 | 9437185 |
| 48 | 45110629 | 57.1492101 | 276 | 4194304 | 184549377 |
| 64 | 57774550 | 73.1927258 | 496 | 1073741824 | 64424509441 |

### Proposed computational sequence

1. **Predeclare support and inputs.** Lock a deterministic span mask, cutoff, height, provenance manifest, comparison controls and zero/tail rules before inspecting any scores. Start at $Y=47$, $S\le32$ after authorization. Include admissible unobserved cells. Use the same signed-gap convention as D07. Exclude no difficult cell silently. The coverage table is retrospective planning information on previously analyzed blocks.
2. **Pilot budget.** Proposed first cap of 120 ordered pairs, two million local subset evaluations across all required voids, one CPU core, 10 minutes and 1 GiB working memory. Cache by endpoint/interior sets and reflection. Compute shared preceding denominators once. Meter work and memory, stop at the first cap and report incomplete cells. These caps are proposals, not measured throughput. Consider $S\le40$ only after reviewing the pilot and a new cost projection.
3. **Genuine early stopping.** Generate viable subsets one order at a time, pruning any zero local product along with its supersets. Accumulate $(-c)^kT_k$ using the same coefficients for the hybrid and for the fixed comparator at $c=1$. Bonferroni applies to the events of retained survival. Intersect odd lower and even upper bounds with $[0,1]$ as they arrive. Stop before higher subsets are constructed once the propagated uncertainty meets the target. D01's post-hoc bounds alone do not save work.
4. **Exact alternative.** Condition on permitted endpoint classes. Start with the mask of available interior sites. At each prime group allowed forbidden classes by the identical bitmask of sites they remove, including the empty mask with its multiplicity. For each current mask, clear those bits and merge equal successor masks with integer multiplicities. At completion weight a mask of size k by $(1-c)^k$ for the void and divide by the product of allowed class counts. Reuse states for the two values of c. Check that total multiplicity at each layer equals the corresponding product. Worst-case state count remains exponential. Cap live states at 100,000 within the memory budget. At a stop, unfinished masks contribute between $(1-c)^k$ and 1 per unit of current conditional mass. Keep wide bounds unresolved.
5. **Certification.** For intervals $[L_j,U_j]$ of $Q_j$ with $L_2>0$, bound K by $\rho R[L_3/U_2,U_3/L_2]$ intersected with $[0,1]$. A known zero denominator is undefined. If a positive lower bound remains unproved, flag the cell as unresolved. For a row of absolute bounds $[l_i,u_i]$, tail bounds are $[1-\sum u_i,1-\sum l_i]$ clipped to $[0,1]$. Bound normalized cells below by $l_i/(l_i+\sum_{j\ne i}u_j)$ and above by $u_i/(u_i+\sum_{j\ne i}l_j)$ where denominators permit. Use interval-safe arithmetic including an enclosure of $\log x$ if claiming certification of the real parameter.
6. **Proposed acceptance.** Require direct agreement on the rational D08 windows, agreement between both pilot methods on an overlapping prespecified subset, symmetry and balance within certificates, explicit status for every pair, and exact values or interval widths at most $10^{-8}$ per absolute and normalized cell and $10^{-6}$ per row TV and tail. Do not rank models on unresolved rows. Verify positive lower bounds before finite log scores. Report structural infinities separately. Return for review if any budget or precision target fails.
7. **Separate empirical gate.** Use a genuinely untouched evaluation sample or a prospectively specified training-only fitting design with disjoint test observations and a documented support policy. Audit every fitted quantity, cutoff choice, data-dependent mask and cache lineage first. Prevent transitions crossing a split from leaking between sets. Historical ALL block parameters remain descriptive. Any fitting, new data, empirical scoring or decision on a variable cutoff requires separate authorization.

## 8 · Preliminary editorial assessment

| Class | Finding for review |
|---|---|
| E1–E2 | Identify the shared-class antecedent and clearly attribute the two-stage control and the conditional derivations to this audit. Narrow novelty claims to the particular conditional representation, computation and separately documented empirical evidence. |
| E3 | The path intensity has an exact endpoint-conditioned first-moment interpretation at the matched density. The path exponential is an approximation to a void. |
| E4 | Declare the previous-gap update, correlations, incompatible terminal slopes, large omitted mass, fixed-cutoff scope and within-block slope provenance. Keep the existing Holt length-confounding qualification. |
| E0 / E5 / E6 | Existing scores and audited formulas are unchanged. D08 alone provides no reason to replace the kernel or repeat full DS1 audits. Predictive claims about the hybrid would require new evidence. |

**Stop at D08.** Neither a publication decision nor a change to CHL1, CHL2, CHL4, the path term, audited parameters, results or RC3 follows from this report.
