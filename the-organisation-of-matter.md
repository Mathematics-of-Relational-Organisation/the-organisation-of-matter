# The Organisation of Matter

*Exclusion, stable sectors and the records of conversion*

**Serdar Yaman** · [ORCID 0009-0005-8060-5126](https://orcid.org/0009-0005-8060-5126)

The Mathematics of Relational Organisation · Volume VII · Review edition · December 2026

© 2026 Serdar Yaman. All rights reserved.

Manuscript DOI [10.5281/zenodo.25242311](https://doi.org/10.5281/zenodo.25242311)

## Abstract

A particle type is specified here by what an admitted family of encounters preserves. We separate occupation counting from antisymmetric support, calculate the protection of a complete fold and construct an export of one constituent. For a finite conversion menu the stable sectors can be enumerated. In a five-dimensional sector, changing the emission phase can alter which outputs are independent while leaving all position probabilities fixed. For any known phase, the inverse acts return the intact output to the source with certainty. Copying the positions to inaccessible records lowers the best return probability within the sector to one quarter. A final example has 97 additive records and either 104 or 97 stable sectors, according to which intermediate changes are permitted.

## Question and prerequisites

When the constituents of an organisation can move, which readings still identify it? We need a cut, an allowed set of acts and an accessible test. Each of these choices matters. A zero signed reading alone will fail even to distinguish two different roles in a conversion.

Volume II [1] gives the exclusion and capacity bounds for matched constituents. Volume III [2] fixes the exchange convention in [2, Definition 4.8] and the correlation budget in [2, Proposition 3.9]. The recording acts of Volume IV [3] let us compare an undisturbed preparation with one that has left a record. Volume V [4] supplies the partition into independent components in [4, Theorem 4.1] and the stable-sector test in [4, Theorem 5.8].

Chapters 1 and 2 ask what certifies a complete fold and what can open it. Chapters 3 and 4 specify which changes an encounter permits. We then compare binding at equal counts, first exit at equal initial hazard and two conversion rules with the same additive readings. All cost comparisons retain the specified constituent algebras and their own traces.

## 1. Exclusion, cost and the complete fold

### 1.1 What exclusion implies for a matched cut

A pair can avoid equal labels in one basis and still lie entirely in the symmetric sector. Which tests certify exclusion in every matched basis? We first recall three results from Volume II in the notation used here. All three concern finite full matrix stages. The finite test in Theorem 1.6 will turn the first criterion into a measurable error bound.

**Theorem 1.1 (Coincidence and the exclusion floor).** Let $g$ be the normalised exchange of two matched $k$-level factors, $k\ge2$. Put $P_\pm=(I\pm g)/2$, $s=\omega(g)$ and $\chi(P,Q)=\omega(PQ')$, where $Q'=gQg$. Averaging over minimal projection pairs of likeness $\operatorname{tr}(PQ)=\tau$ gives
$$
\mathbb E_\tau\chi
=\frac{(1+\tau)(1+s)}{2k(k+1)}
+\frac{(1-\tau)(1-s)}{2k(k-1)}.
$$
Zero coincidence $\chi(P,P)=0$ for every minimal $P$ is equivalent to holding apart, meaning $s=-1$ or, equivalently, $\rho=P_-\rho P_-$. In that case $\rho_2=g\rho_1g$ and
$$
\chi(P,Q)\le(1-\tau)\omega(P),\qquad
I(S_1:S_2)\ge\log\frac{2}{1-\operatorname{tr}(\rho_1^2)}
\ge\log\frac{2k}{k-1}.
$$
*Source.* The coincidence identity, bounds and equality cases are [1, Theorem 7.13]. For the last inequality, Cauchy–Schwarz on the $k$ eigenvalues gives $\operatorname{tr}(\rho_1^2)\ge(\operatorname{tr}\rho_1)^2/k=1/k$. The normalised antisymmetric projection attains the bound.

A higher-rank event can contain several distinct alternatives. Exclusion of equal minimal projections therefore allows coincident coarse records.

**Theorem 1.2 (Inward holding and external capacity).** Take a pure state on the full matrix algebra of $\mathcal H_S\otimes\mathcal H_T$, where $\mathcal H_S=\bigotimes_i\mathcal H_i$. Use the full matrix factors $S_i$ on $\mathcal H_i$ and the full commutant $T$ of their composite $S$. Put $p_S=\operatorname{supp}\rho_S$, $k_i=n_{S_i}=\dim\mathcal H_i$ and let $R_i$ comprise the other constituents of $S$. Then
$$
I(S_i:R_i)+I(S_i:T)=2H_i.
$$
The following are equivalent: $I(S_i:T)=0$; the joint restriction to $S_i,T$ factorises; and
$$
p_SAp_S=\omega(A)p_S\qquad(A\in\mathcal A_{S_i}).
$$
These define inward holding. If two distinct constituents $S_i,S_j$ are inward held,
$$
H_S\le\log\frac{n_S}{k_i k_j}.
$$
In any state, three pairwise commuting one-block families satisfy $I(A:B)+I(A:C)\le2H_A$.

*Source.* Purity gives $H_{S_iR_i}=H_T$ and $H_{S_iT}=H_{R_i}$. In the sum of the two mutual information terms these entropies cancel, leaving $2H_i$. The compression criterion and capacity bound follow from [1, Theorem 7.10]. The last inequality is [1, Theorem 7.11]. It limits how many mutually commuting partners can share more than $H_A$ with $A$, while any number of cells can register the same classical bit.

**Theorem 1.3 (Coherent exclusion and complete folds).** Suppose $N\ge2$ equal $k$-level constituents, $k\ge2$, with coherent normalised exchanges satisfy $\omega(g_{ij})=-1$ for every pair. Then their joint density is supported on $\Lambda^N\mathbb C^k$ and
$$
N\le k,\quad \lambda(\rho_i)\le1/N,\quad
H_i\ge\log N,\quad c_i\le\log(k/N),\quad
H_S\le\log\binom{k}{N}.
$$
At $N=k$, the complete fold is the unique antisymmetric line $\mathbb C\epsilon_k$. Its composite density is $p_k=|\epsilon_k\rangle\langle\epsilon_k|$, and every constituent is blank. On a pure full matrix stage each is also inward held (Theorem 1.2). At this saturation point
$$
c_S=C_\pi=k\log k.
$$
For a *pure jointly antisymmetric pair*, every positive marginal eigenvalue has even multiplicity. Conversely, for a jointly pure pair, such even multiplicity is exactly the condition for a counterpart identification making the pair antisymmetric. Joint purity alone does not give this condition.

*Source.* The occupation bounds and the saturation case are [1, Theorem 7.14]. For the pure pair, apply [1, Theorem 7.17] to its own two-factor stage. To see the sign behind the pairing, write the amplitude matrix $A$ in matched coordinates, so $A^T=-A$. Then $Jv=A\overline v$ gives $J^2=A\overline A=-AA^*=-\rho_1$. On the eigenspace for $\lambda>0$, $J/\sqrt\lambda$ is antiunitary and $(J/\sqrt\lambda)^2=-I$. Skew symmetry gives $\langle v,Jv\rangle=0$.

At saturation the fold is correlated internally and independent of its exterior.

If a receiving pair has antisymmetric support, every positive-weight conditional state obtained by an event on a commuting exterior remains supported in the same sector. Indeed, for the complementary sector projection $Q$ and an exterior event $0\le B\le I$, one has $0\le QB\le Q$ and $\omega(Q)=0$, so $\omega(QB)=0$; [2, Lemma 1.4] removes that sector from the conditional density. An act that changes the sector requires a separate analysis.

### 1.2 Complete folds, basis words and amplitudes

**Proposition 1.4 (Complete-fold readings and stationarity).** On a complete $k$-fold, every local observable satisfies
$$
p_k A^{(i)}p_k=\frac{\operatorname{Tr}A}{k}p_k.
$$
Consequently every sum of traceless one-body observables has zero expectation. For a *common* traceless Hermitian $Q$ on all factors, the stronger statement holds:
$$
\left(\sum_{i=1}^kQ^{(i)}\right)\epsilon_k=0.
$$
The intrinsic self-action of the composite and each constituent is stationary, with
$$
K_S=0,\qquad K_i=-(\log k)I,\qquad R_\pi=k\log k\,I.
$$
Every unitary on the composite commuting with all constituent exchanges preserves its fold state. With an ancillary exterior, a unitary commuting with all $g_{ij}\otimes I$ preserves $\mathbb C\epsilon_k\otimes\mathcal H_{\rm ext}$ and acts there as a unitary on the exterior alone.

*Proof.* The rank-one compression equals the expectation, and the blank marginal from Theorem 1.3 gives its value. Collective action on the determinant line is $u^{\otimes k}\epsilon_k=(\det u)\epsilon_k$. Differentiating at $u=e^{itQ}$ gives $(\sum_iQ^{(i)})\epsilon_k=(\operatorname{Tr}Q)\epsilon_k$. The slope formulas follow directly from the exact zero extension at a rank-one density and the constituent blanks. A unitary commuting with all exchanges preserves their joint negative eigenspace; that eigenspace is one-dimensional on the composite. Tensoring an exterior leaves only its exterior degrees of freedom. $\square$

Different traceless local observables need not annihilate the fold vector; their summed expectation is what vanishes without the common-generator condition. These equations provide a precise zero reading for an additive traceless signal. Calling that signal physical charge would require identifying the measured generator. Likewise strong operator commutation in the protection statement is more restrictive than covariance of a channel. The nonzero correlation cost does not itself make the complete fold's intrinsic slope an interacting generator.

**Counting in a chosen basis.** Fix an alphabet basis of $\mathcal H\cong\mathbb C^d$. In the ordered $N$-label space $\mathcal H^{\otimes N}$, let $\mathrm{ZD}_N$ be the span of tuples with distinct labels, and $P$ its projection. For $2\le N\le d$, its dimension is $(d)_N=N!\binom dN$, whereas the exterior power has dimension $\binom dN$. These are different sectors. The normalised-exchange criterion in Theorem 1.3 concerns the exterior sector under its held-apart hypotheses.

**Proposition 1.5 (Support counts and finite accounts).** Assume $d\ge2$. The support criterion

$$
C_{\rm al}(\psi)=\log2\;|\{i:\psi(i,i)\ne0\}|
$$

vanishes exactly on $\mathrm{ZD}_2$ and does not distinguish antisymmetric from symmetric off-diagonal amplitudes. No fixed finite collection of source copies, fixed apparatus preparation, fixed CPTP map and finite-dimensional entropy accounts equals this criterion on every normalised amplitude. Nevertheless a continuous finite detector account can have the same zero set.

*Proof.* The zero set is immediate. The states $\sqrt{1-\varepsilon^2}|01\rangle+\varepsilon|00\rangle$ approach $|01\rangle$ while their support count remains $\log2$ for $\varepsilon\ne0$. Finite tensor powers, fixed linear channels and entropy are continuous, so their finite accounts cannot equal this function.

For a constructive account, for each $i$ use a separate source copy, a blank binary detector, and a pure binary supply. The controlled SWAP gated by $|ii\rangle\langle ii|$ gives detector density $(I+q_iZ)/2$ with $q_i=|\psi(i,i)|^2$. The detector cost is

$$
\sum_i g(q_i),\qquad
g(q)=\tfrac12[(1+q)\log(1+q)+(1-q)\log(1-q)],
$$

which vanishes precisely when every $q_i=0$. Every prepared group has initial parent cost $2\log d+\log2$ and obeys [4, Proposition 3.2]. Repeating contacts with $n$ independently supplied copies gives detector bias $1-(1-q_i)^n$ and a pointwise, nonuniform support-count limit. The copy and purity inventory grows with $n$. $\square$

### 1.3 Finite coincidence tests and their records

Exclusion can be tested through finitely many fully resolved coincidences. The counterpart identification remains the one specified by the normalised exchange; agreement of uncalibrated record labels does not supply that identification. In matched coordinates write $P_\pm=(I\pm g)/2$, let $\rho$ be the pair density, and put $\eta=\operatorname{tr}(\rho P_+)$. Then $\operatorname{tr}(\rho g)=2\eta-1$. For a unit vector $v$, its same-vector coincidence effect is $E_v=|v\otimes v\rangle\langle v\otimes v|$, with probability $p_v=\operatorname{tr}(\rho E_v)$.

**Theorem 1.6 (Finite complete pair certificate).** Fix matched $k$-level factors with $k\ge2$ and an orthonormal basis $e_1,\ldots,e_k$. The $n=k(k+1)/2$ vectors
$$
\mathcal V=\{e_i:1\le i\le k\}\cup
\{(e_i+e_j)/\sqrt2:1\le i<j\le k\}
$$
give a positive witness $H=\sum_{v\in\mathcal V}E_v$ satisfying
$$
\ker H=\Lambda^2\mathbb C^k,\qquad
\gamma_kP_+\le H,\qquad
\gamma_k=\frac{k+2-\sqrt{(k+2)^2-8}}4>0.
$$
The constant is the exact least positive eigenvalue. Consequently

$$
\eta\le\min\left\{1,\frac{\sum_{v\in\mathcal V}p_v}{\gamma_k}\right\},
$$
and all these coincidences vanish if and only if the pair is held apart. The number $n$ is minimal among collections of rank-one same-vector effects with this kernel. No additional complex-phase tests are needed.

*Proof.* An orthonormal basis of the symmetric sector consists of
$$
d_i=e_i\otimes e_i,\qquad
s_{ij}=(e_i\otimes e_j+e_j\otimes e_i)/\sqrt2.
$$
The test vector associated with $(e_i+e_j)/\sqrt2$ is
$t_{ij}=(d_i+d_j)/2+s_{ij}/\sqrt2$. Thus the $d_i,t_{ij}$ form a complex basis of that sector. Positivity gives
$\langle z,Hz\rangle=\sum_v|\langle v\otimes v,z\rangle|^2$, so its kernel is exactly the antisymmetric sector. Fewer than $n$ rank-one effects cannot span its $n$-dimensional orthogonal complement. By [2, Lemma 1.4], a zero density pairing with $H$ is equivalent to support in its kernel.

For the gap let $B$ be the unsigned vertex-edge incidence matrix of the complete graph on $k$ vertices. In the $(d,s)$ basis,
$$
H\big|_{\mathrm{Sym}^2}=
\begin{pmatrix}
I+BB^*/4&B/(2\sqrt2)\\
B^*/(2\sqrt2)&I/2
\end{pmatrix},\qquad
BB^*=(k-2)I+\mathbf1\mathbf1^*.
$$
A singular value $\sqrt x>0$ of $B$ gives a two-dimensional block with determinant $1/2$, trace $(6+x)/4$, and eigenvalues
$$
\lambda_\pm(x)=\frac{6+x\pm\sqrt{(6+x)^2-32}}8.
$$
Unmatched left and right singular vectors give eigenvalues $1$ and $1/2$. The largest $x$ is $2k-2$, and $\lambda_-(x)$ decreases with $x\ge0$. Its value there is $\gamma_k$, including when $k=2$. Taking the density pairing proves the bound. A pure symmetric eigenvector for $\gamma_k$ attains the constant. $\square$

One basis alone does not suffice. The symmetric state on $(e_1\otimes e_2+e_2\otimes e_1)/\sqrt2$ has no equal-label coincidence in the basis $\{e_i\}$, yet its symmetric weight is one. The additional test $(e_1+e_2)/\sqrt2$ has coincidence probability $1/2$.

The spectral-gap method is a verification-operator argument [5]. Here the accepted target is the entire antisymmetric subspace, which is one-dimensional only for $k=2$. The specific statements of Theorem 1.6 are the displayed same-vector frame, its minimal effect count within that class and its exact gap. They do not establish optimal sample complexity or optimality among arbitrary local measurement settings.

Strictly positive weights give the same kernel: for $H_w=\sum_vw_vE_v$, use its least symmetric eigenvalue $\gamma_w>0$ and the bound $\eta\le\sum_vw_vp_v/\gamma_w$. In particular, the uniformly averaged minimal family has gap $\gamma_k/n$. A bound on its mean probability therefore has coefficient $n/\gamma_k$.

The basis-averaged identity in Theorem 1.1 gives a complementary normalisation. If $C_{\mathcal B}=\sum_iE_{u_i}$ is the total equal-label event in a matched orthonormal basis, then
$$
\mathbb E_{\mathcal B}C_{\mathcal B}=\frac2{k+1}P_+,
\qquad
\mathbb E_{\mathcal B}\operatorname{tr}(\rho C_{\mathcal B})
=\frac{2\eta}{k+1}.
$$
This is the sum over all equal labels; a single uniformly oriented rank-one test has mean $2\eta/[k(k+1)]$. The Haar identity does not prescribe an actual random basis choice.

A finite balanced alternative exists explicitly. Give the $e_i$ total weight $1/(k+1)$, equally divided, and give the vectors
$$
v_z=k^{-1/2}(1,z_2,\ldots,z_k),\qquad
z_j\in\{1,i,-1,-i\},
$$
total weight $k/(k+1)$, equally divided over their $4^{k-1}$ choices. Then
$$
\sum_vw_vE_v=\frac{2P_+}{k(k+1)},\qquad
\eta=\frac{k(k+1)}2\sum_vw_vp_v.
$$
Indeed, fourth-root phase averaging cancels each matrix entry unless its two coordinate multisets agree. If $D=\sum_i|d_i\rangle\langle d_i|$, the flat-vector average is $(2P_+-D)/k^2$. Adding the weighted basis term cancels $D$ and gives the formula. Fixing the first phase is harmless because a common phase cancels in each effect. This larger family has equal sensitivity in every symmetric direction; its identity is precisely the weighted projective 2-design condition [6, Lemma 1 and Definition 3]. The explicit ensemble proves existence here. Minimal spanning frames and isotropic designs solve different problems: the former need not attain the second-moment identity, and Theorem 1.6's count is not a minimal design cardinality.

**Robustness of the test.** If $\eta<1$, the normalised projection $\rho_-=P_-\rho P_-/(1-\eta)$ is held apart and
$$
\tfrac12\|\rho-\rho_-\|_1\le\sqrt\eta.
$$
To see this, purify $\rho$, project the purification with $P_-\otimes I$, and normalise. The overlap is $\sqrt{1-\eta}$, so the pure-state trace distance is $\sqrt\eta$; partial trace contracts that distance. At $\eta=1$ the normalised projection is undefined. Every individual same-vector coincidence also obeys $p_v\le\eta$, since $E_v\le P_+$.

For any justified probability estimates satisfying $|p_v-\widehat q_v|\le e_v$, replace $p_v$ in the certificate by its upper bound $\min\{1,\max\{0,\widehat q_v+e_v\}\}$. A useful error decomposition is
$$
e_v=d_v+b_v+a_v,
$$
where $d_v$ bounds the trace distance between the actual preparation and the common target $\rho$, $b_v$ bounds the operator-norm error of the implemented effect, and $a_v$ bounds probability-estimation error. The triangle inequality and the effect variational bound prove this decomposition. These errors require justification; without common preparation or drift control, tests on different states do not certify one density.

A sequential certificate can retain disturbance explicitly. Order the frame effects as $E_1,\ldots,E_n$, use binary Lüders instruments, and put
$$
K=(I-E_n)\cdots(I-E_1),\qquad H_{\rm seq}=I-K^*K.
$$
The probability of the complete all-no record is $q_0=\operatorname{tr}(\rho K^*K)$. Each factor is an orthogonal projection fixing the antisymmetric sector. A vector keeps its norm through their product exactly when every factor leaves it unchanged; equality of the first and last norms forces equality at each step. The common fixed space is therefore $\Lambda^2\mathbb C^k$. Hence $H_{\rm seq}$ has a strictly positive computable symmetric gap $\gamma_{\rm seq}$, and
$$
\eta\le\min\{1,(1-q_0)/\gamma_{\rm seq}\}.
$$
This uses the complete sequential law. Intermediate click frequencies generally concern changed states and cannot simply replace the original-state probabilities in Theorem 1.6. For example unread local $Z$-basis recording turns the two-level singlet into $(|01\rangle\langle01|+|10\rangle\langle10|)/2$; its subsequent matched $X$ reading has total equal-label probability $1/2$. A full local record and a binary coincidence-only record have different disturbance.

Coarse agreement remains possible. For a rank-$r$ projection $Q$, the restriction of $Q\otimes Q$ to the antisymmetric sector projects onto $\Lambda^2\operatorname{ran}Q$, of dimension $r(r-1)/2$. For $r\ge2$, a wedge in this subspace has coarse coincidence probability one. In the uniform antisymmetric state its probability is $r(r-1)/[k(k-1)]$. The zero-coincidence claim concerns fully resolved counterpart alternatives, not arbitrary coarse bins or effects.

There is likewise no limit on the number of copies of a fixed orthogonal record. If a projection $E$ commutes with $P_-$, the isometry
$$
V_m\psi=(I-E)\psi\otimes|0\rangle^{\otimes m}
+E\psi\otimes|1\rangle^{\otimes m}
$$
preserves the pair's negative support while all memories agree. On three-level factors, the two orthogonal wedges $a=e_1\wedge e_2$, $b=e_1\wedge e_3$, input $(a+b)/\sqrt2$, and $E=|b\rangle\langle b|$ give a nontrivial common bit in any finite number of memories. This copies an orthogonal record into ready memories; it does not duplicate arbitrary nonorthogonal states or identify the memory factors with the original exchanged constituents.

The native recorders of [3, Proposition 4.2] and [3, Proposition 4.3] in Volume IV realise each specified binary projection with its receiving resource and disturbance included. The extents in [3, Proposition 4.2] depend on the event probability. [3, Proposition 4.3] gives a fixed procedure for unknown source inputs by representing an additional pure ready flag. Neither construction supplies an occurrence rule or free ready memories. A zero-probability coincidence has no normalised conditional state; its effect need not vanish. Finite observed absence is also weaker than zero probability. Under an explicitly justified law of independent identical binary trials, no clicks in $N$ trials gives upper confidence endpoint $1-\alpha^{1/N}$ at failure level $\alpha$, because the all-zero event has probability $(1-q)^N$. A finite transcript never proves $q=0$, and an arbitrary history does not establish the repetition assumptions.

Finally, the trace-distance certificate controls all output laws of a common fixed instrument procedure, by contraction. It does not make different procedures agree, and applying it to state-recomputed native continuations requires the later support and law-comparison hypotheses. This distinction keeps operational certification separate from process selection and physical identification.

### 1.4 Defect bounds and the correlation floor

Pair tests refer to one specified system of counterpart identifications. Applying different matches to different pairs need not produce a common many-constituent structure. The coherence condition in [2, Definition 4.8] is therefore part of the following result; it is not inferred from small pair defects.

**Proposition 1.7 (Many-constituent exclusion certificate).** Let $N\ge2$ commuting $k$-level constituents, $k\ge2$, have coherent normalised pair exchanges. Work in their common matched coordinates and put
$$
P_{\rm a}=\operatorname{proj}\Lambda^N\mathbb C^k,
\qquad
H_{\rm ex}=\sum_{i<j}\frac{I+g_{ij}}2.
$$
Then $H_{\rm ex}\ge0$ and $\ker H_{\rm ex}=\operatorname{ran}P_{\rm a}$. Let $\gamma>0$ be its smallest strictly positive eigenvalue. For every joint density $\rho$,
$$
\delta:=1-\operatorname{Tr}(\rho P_{\rm a})
\le\frac{\operatorname{Tr}(\rho H_{\rm ex})}{\gamma}.
$$
Here $\gamma$ is determined by these finite exchange operators. It is not an independently supplied dynamical parameter. If $N>k$, then $P_{\rm a}=0$ and $\operatorname{Tr}(\rho H_{\rm ex})\ge\gamma$: exact exclusion is infeasible.

If $\delta<1$, the density
$$
\sigma=\frac{P_{\rm a}\rho P_{\rm a}}{1-\delta}
$$
is exactly antisymmetric and satisfies
$$
d_{\rm tr}(\rho,\sigma):=\frac12\|\rho-\sigma\|_1\le\sqrt\delta.
$$
Consequently any fixed effect has readings differing by at most $\sqrt\delta$. At $N=k$, $\sigma=p_k$ is the complete fold. For an arbitrary exterior extension, the same projection gives a product $p_k\otimes\eta$ within trace distance $\sqrt\delta$ of the full density.

For a rank-$r$ projection $E$ in the common one-constituent frame, define the collective occupation $\mathcal N_E=\sum_i E^{(i)}$. Then
$$
\operatorname{Tr}(\rho\mathcal N_E)
\le\min(r,N)+\bigl(N-\min(r,N)\bigr)\delta.
$$
Thus exact exclusion limits occupation of a single matched alternative to one, while a coarse alternative of rank $r$ can hold up to $\min(r,N)$ constituents.

*Proof.* Each summand of $H_{\rm ex}$ is a positive projection. Its zero expectation means support in the corresponding negative exchange sector, by [2, Lemma 1.4]. Their common kernel consists exactly of tensors changing sign under every transposition, hence is $\Lambda^N\mathbb C^k$. Spectral decomposition gives
$$
H_{\rm ex}\ge\gamma(I-P_{\rm a}),
$$
which proves the defect bound and the $N>k$ obstruction. The matrix is nonzero because any repeated pure tensor has positive exchange, so its strictly positive spectrum is nonempty.

To prove the distance bound, purify $\rho$ to a unit vector $\Psi$ and normalise $(P_{\rm a}\otimes I)\Psi$. The resulting vector has overlap $\sqrt{1-\delta}$ with $\Psi$, so their pure densities have trace distance $\sqrt\delta$. Partial-trace contraction gives the claimed bound for $\rho,\sigma$. This also proves the assertion with an exterior retained. At saturation the projected composite support is one-dimensional, which forces the projected extension to be $p_k\otimes\eta$.

Finally, $\mathcal N_E$ commutes with every exchange and hence with $P_{\rm a}$. Choose a one-constituent basis in which $E$ selects $r$ basis vectors. An exterior-product basis vector contains distinct labels, so its $\mathcal N_E$ eigenvalue is at most $\min(r,N)$. On the complementary sector $0\le\mathcal N_E\le N$. Therefore
$$
\mathcal N_E\le\min(r,N)P_{\rm a}+N(I-P_{\rm a}),
$$
and taking its expectation finishes the proof. $\square$

All pair generators are unnecessary for an exact certificate once the matching is coherent. The exchanges along any connected graph generate all permutations, so summing their positive-sector projections has the same kernel. In particular, $N-1$ successive exchanges suffice. That reduced sum has its own finite positive spectral gap for a quantitative estimate; it should not be assigned the gap of the full sum. A disconnected graph only certifies exclusion within its connected components. Neither exact nor approximate certification establishes which subsequent native acts will preserve the certified sector.

<!-- keep 12 lines -->

**Proposition 1.8 (Sharp many-constituent correlation floor).** Under the coherent normalised matching of Proposition 1.7, suppose $2\le N\le k$ and $\rho$ is supported on $\Lambda^N\mathbb C^k$. Its one-constituent marginals are equal in the matched frame; write their common density as $\gamma_1$ with eigenvalues $\lambda_1,\ldots,\lambda_k$. Let
$$
e_N(\lambda)=\sum_{1\le i_1<\cdots<i_N\le k}
\lambda_{i_1}\cdots\lambda_{i_N}.
$$
Then the total correlation of the constituent cut satisfies
$$
C_\pi
=D(\rho\Vert\gamma_1^{\otimes N})
\ge-\log e_N(\lambda)
\ge N\log k-\log\binom{k}{N}.
$$
The last bound is sharp: it is attained by $\rho=P_{\rm a}/\binom{k}{N}$. At $N=2$ the first bound is Theorem 1.1; at $N=k$ the result gives the complete-fold account $C_\pi=k\log k$.

*Proof.* Exact antisymmetry makes the density invariant under conjugation by every exchange, so its matched marginals coincide. Support containment in their product follows from [2, Lemma 1.4]. Binary relative-entropy data processing for the test $\{P_{\rm a},I-P_{\rm a}\}$ therefore gives
$$
C_\pi\ge-\log q,
\qquad q=\operatorname{Tr}(P_{\rm a}\gamma_1^{\otimes N})>0.
$$
In an eigenbasis of $\gamma_1$, each normalised exterior-product vector associated with an $N$-element subset has product weight equal to the product of those $N$ eigenvalues. Summing these weights gives $q=e_N(\lambda)$.

For nonnegative entries summing to one, replacing two entries $a,b$ by their mean changes $e_N$ by
$$
\frac{(a-b)^2}{4}\,e_{N-2}(\text{remaining entries})\ge0,
$$
where $e_0=1$. Repeatedly average a largest and a smallest entry. If $V=\sum_i(\lambda_i-1/k)^2$, one step decreases $V$ by $(a-b)^2/2\ge V/(2k)$; hence the entries converge to $1/k$. Continuity and monotonicity of $e_N$ give
$$
e_N(\lambda)\le\binom{k}{N}k^{-N}.
$$
For the normalised antisymmetric projection, each marginal is $I_k/k$ and the joint entropy is $\log\binom{k}{N}$, so equality holds in the dimension bound. $\square$

The state-dependent first bound is not asserted to be attainable for every prescribed marginal. For a jointly pure antisymmetric pair, the one-body eigenvalue bound $\lambda\le1/2$ gives the stronger pure-pair minimum $I=2H_1\ge2\log2$, attained by a single two-label exterior product. The mixed-pair bound in Proposition 1.8 remains the appropriate one when the pair is a mixed restriction of a larger pure stage.

There is also an exact robust comparison without assuming equal marginals. For any pair density $\rho$, let $\delta=\operatorname{Tr}(\rho P_+)$ and let $\rho_1,\rho_2$ be its actual marginals in the specified matched frame. The same binary test gives
$$
I(S_1:S_2)\ge
d_{\rm bin}\!\left(1-\delta\,\middle\Vert\,
\frac{1-\operatorname{tr}(\rho_1\rho_2)}2\right),
$$
where $d_{\rm bin}(p\Vert q)=p\log(p/q)+(1-p)\log[(1-p)/(1-q)]$, with its usual endpoint conventions. Exact negative-sector support guarantees equality of the matched marginals. Approximate support alone does not; replacing $\operatorname{tr}(\rho_1\rho_2)$ by a marginal purity requires that equality to have been established.

These bounds run from exchange support to correlation; the reverse implication fails even for the full correlation operator. With one fixed normalised two-cell swap, the states
$$
\psi_\pm=\frac{|01\rangle\pm|10\rangle}{\sqrt2}
$$
have the same blank marginals, maximal correlation $2\log2$, and the same operator $R_\pi=2\log2\,I$. Indeed their joint slopes both vanish under the exact zero-extension convention, while each marginal slope is $-(\log2)I$. Nevertheless their exchange readings are $+1$ and $-1$. Both avoid equal labels in the displayed basis; only $\psi_-$ excludes every matched rank-one coincidence. Correlation cost, including its operator form without the state's support record, therefore does not select the negative exchange sector or determine which matching should be used.

### 1.5 Occupation signatures on part of a fold

**Proposition 1.9 (Resolved signatures of a complete fold).** Let $p_k$ be the complete fold of $k$ specified, coherently matched $k$-level constituents, with $k\ge2$. Its restriction to any $1\le\ell\le k$ constituents is
$$
\rho_\ell=\frac{P_{\wedge^\ell}}{\binom{k}{\ell}},\qquad
H(\rho_\ell)=\log\binom{k}{\ell},\qquad
\operatorname{tr}(\rho_\ell^2)=\binom{k}{\ell}^{-1}.
$$
The pair mutual information is $I_2=\log[2k/(k-1)]$.
In any common matched orthonormal basis, an ordered $\ell$-tuple of distinct labels has probability $(k-\ell)!/k!$, and a tuple with repeated labels has probability zero. If $Q$ is a rank-$r$ projection in the common one-constituent frame, its occupation count $J$ among these $\ell$ slots obeys
$$
\Pr(J=j)=\frac{\binom rj\binom{k-r}{\ell-j}}{\binom k\ell},
$$
where out-of-range binomial coefficients are zero. Across the whole fold the count is exactly $r$; on a pair, occupation of the same coarse bin has probability $r(r-1)/[k(k-1)]$.

*Proof.* Group the determinant expansion by the $\ell$-element subset $A$ occupying the first block. The normalised wedge vectors give
$$
\epsilon_k=\binom{k}{\ell}^{-1/2}
\sum_{|A|=\ell}\operatorname{sgn}(A,A^c)
\epsilon_A\otimes\epsilon_{A^c}.
$$
Both wedge lists are orthonormal, so this is a flat Schmidt decomposition. Partial trace gives the restriction, entropy and purity formulas. The pair marginals are blank, so its mutual information is $2\log k-\log\binom{k}{2}$. For each distinct ordered prefix, exactly $(k-\ell)!$ determinant terms remain; tracing the remaining slots gives its stated probability. In a basis diagonalising $Q$, the $J=j$ subspace inside $\wedge^\ell\mathbb C^k$ has dimension $\binom rj\binom{k-r}{\ell-j}$. Division by $\binom{k}{\ell}$ proves the occupation law. $\square$

The fixed-basis label law alone does not identify the fold. The classical permutation mixture
$$
\tau_k=\frac1{k!}\sum_{\pi\in S_k}
|\pi(1)\cdots\pi(k)\rangle\langle\pi(1)\cdots\pi(k)|
$$
has the same complete record law in that basis and the same blank one-body marginals. Its pair swap means are nevertheless zero, its fold probability is $1/k!$, and its pair mutual information is $\log[k/(k-1)]$. The extra matched directions in Theorem 1.6 or the exchange certificate in Proposition 1.7 distinguish it. Construction 2.6 realises this mixture as the unread source after full constituent-label recording and quantifies the resulting opening of the core.

The signatures distinguish probability laws within the stated complete-fold family. They do not recover an unspecified constituent cut or counterpart matching. If the local capacity $k$ is already known, a rank-one constituent probability $1/k$ is a consistency prediction. Comparing unknown candidate sizes requires a common calibrated test interface, not merely a list of observables on different matrix stages.

## 2. Protection, opening and constituent export

Which actions preserve that space? A symmetry that acts by a scalar on the complete fold leaves its internal state fixed. Replacing a constituent can change the answer on the old cut even if the pattern survives elsewhere.

### 2.1 When native acts leave a pure state fixed

The protection comparison can be expressed using native acts themselves. It remains a universal mathematical test on a specified algebra, rather than a claim that every such act occurs. Pure ambient state is essential: stationarity of a reduced blank density is a different condition.

**Theorem 2.1 (Native stationarity within a finite algebra).** Let $\Omega=|\psi\rangle\langle\psi|$ be a pure ambient state and let
$$
\mathcal B\cong\bigoplus_a M_{n_a}(\mathbb C)\otimes I_{m_a}
$$
be a unital subalgebra. Write its own density as $h_{\mathcal B}=\bigoplus_a h_a$, with the own trace. The following conditions are equivalent:

1. Every native act of every family contained in $\mathcal B$ leaves $\Omega$ fixed for every real extent.
2. Every binary family $\operatorname{alg}(I,P)$, $P\in\mathcal B$ a projection, has that property.
3. Every projection $P\in\mathcal B$ has $\omega(P)\in\{0,1/2,1\}$.
4. Up to permutation of blocks, the only nonzero part of $h_{\mathcal B}$ is one of:
   - weight one on a scalar block;
   - weights $1/2,1/2$ on two scalar blocks;
   - $I_2/2$ on one block $M_2$.

In particular, the condition concerns the block structure and restriction of the complete pure state; it is not merely a test of whether the composite's own full-family act is stationary.

*Proof.* The first condition includes the second. For a nontrivial binary projection family, put $p=\omega(P)$. [2, Lemma 1.26] gives
$$
K=\log(1-p)I+\log\frac{p}{1-p}\,P
$$
when $0<p<1$. If $p\ne1/2$, the pure vector has nonzero components in both projection sectors, and their nonzero relative phase rate makes the ambient ray move. At $p=1/2$ the slope is scalar; at $p=0,1$ its supported action is stationary under the exact zero extension. Thus conditions 2 and 3 are equivalent.

To classify condition 3, take a block of positive mass. If its size is at least two, the expectation of a rank-one projection is $\langle v,h_av\rangle$. As $v$ varies, these values fill the interval between the smallest and largest eigenvalues of $h_a$, by continuity and elementary superposition of extremal eigenvectors. An interval contained in $\{0,1/2,1\}$ is a singleton, so $h_a=\lambda I_{n_a}$. Its positive scalar $\lambda$ belongs to that same three-point set. Normalisation and $n_a\ge2$ force $n_a=2,\lambda=1/2$, using all the total weight. If only scalar blocks are occupied, their positive weights are $1/2$ or one and sum to one, giving the other two alternatives. Each listed form plainly gives only the stated projection probabilities.

It remains to check all subfamilies, not only binary ones. In each listed case the restriction functional is the normalised trace of a representation of dimension $r=1$ or $2$. Restrict this representation to any subfamily algebra. A one-dimensional representation gives a single own weight one. A two-dimensional representation either is one irreducible two-dimensional block, splits into two distinct characters, or is two copies of the same character. Its nonzero own weights are correspondingly $(1/2,1/2)$, $(1/2,1/2)$, or $(1)$. Thus its own logarithm is constant on its occupied support. [2, Lemma 1.4] places $\psi$ in that support, so the native unitary multiplies it by a common phase. Condition 1 follows. $\square$

**Corollary 2.2 (Complete-fold consequence).** Apply this test to a composite with $N$ equal $k$-level constituents and coherent normalised exchanges. Define its **composite exchange commutant**
$$
\mathcal B=\{A\in\mathcal A_S:[A,g_{ij}]=0\text{ for all }i,j\}.
$$
Its elements act on the composite alone, as the identity on any exterior. Suppose independently that $2\le N\le k$ and the ambient state is pure. Then the following are equivalent:

- every native family contained in $\mathcal B$ leaves the ambient state fixed at every extent;
- $N=k$ and every normalised exchange expectation is $-1$.

*Proof.* For $k\ge3$, collective $u^{\otimes N}$, $u\in SU(k)$, lies in $\mathcal B$. Theorem 2.1 restricts the occupied algebra blocks to dimensions one or two. On each of them the collective action therefore gives a continuous homomorphism $SU(k)\to U(1)$ or $U(2)$. Its derivative is zero: $\mathfrak{su}(k)$ is simple, so a nonzero derivative would be injective, while $k^2-1>4$ rules out an injection into $\mathfrak u(2)$. Since $SU(k)$ is connected, the action on each occupied block is the identity. Hence every occupied composite vector is invariant under collective $SU(k)$.

For clarity, the Lie-algebra fact used here follows from the elementary simplicity of $\mathfrak{sl}_k(\mathbb C)$. Choose a traceless diagonal $H$ whose ordered gaps $h_i-h_j$ for $i\ne j$ are nonzero and pairwise distinct. One may subtract the mean from the entries $2^i$. The map $\operatorname{ad}_H$ preserves every ideal, kills diagonal matrices and acts on $E_{ij}$ by $h_i-h_j$. Interpolate a polynomial equal to one at a selected gap and zero at all other gaps and at zero. Applying it to the linear map $\operatorname{ad}_H$ isolates any chosen nonzero off-diagonal entry of an element of the ideal. A nonzero traceless diagonal element first gives a matrix unit up to scale by a commutator. Further matrix-unit commutators generate all off-diagonal units and traceless diagonal matrices. Complexifying a nonzero real ideal in $\mathfrak{su}(k)$ therefore gives the whole algebra. Connectedness then turns a zero derivative into a trivial group action.

The centre element $e^{2\pi i/k}I_k\in SU(k)$ acts on the tensor power by $e^{2\pi iN/k}$. Invariance forces $k\mid N$, and the independently stated range gives $N=k$. At this tensor degree, the $SU(k)$-invariant space is exactly the determinant line. Invariance under diagonal determinant-one matrices forces equal counts of every alphabet value in each nonzero basis word. Since the word length is $k$, each value occurs once. Now fix two positions occupied by distinct values $i,j$, and apply the infinitesimal collective generator $E_{ij}-E_{ji}$. The coefficient of the resulting word with $i$ in both positions is the sum of the coefficients of the two original permutation words, with $i,j$ in the two possible orders. Invariance makes this sum zero. Thus every transposition reverses the coefficient, giving precisely the alternating determinant vector. Every occupied composite vector is consequently proportional to $\epsilon_k$, proving all the negative-exchange conditions and exterior factorisation.

For the remaining case $k=2,N=2$, the swap commutant is $M_3\oplus\mathbb C$, on its symmetric and antisymmetric sectors. Theorem 2.1 permits only the scalar antisymmetric block to carry weight, so the state is the complete two-fold. Conversely, a complete fold occupies the common negative line, which every element of $\mathcal B$ preserves. Each native unitary therefore acts on that composite line by a phase and leaves the complete pure ambient state fixed. $\square$

This criterion quantifies over native families in the exchange commutant. It strengthens the protection statement of Proposition 1.4 by proving the converse under the stated hypotheses. It does not assume the negative-exchange condition in its forward direction. Its independent range, full family quantifier, pure ambient state and composite-only action are essential. It neither identifies the actual family class nor infers its universal invariance from finitely many observed acts.

At $N=1,k=2$, a constituent maximally entangled with an exterior has the tracial $M_2$ restriction in Theorem 2.1 and is stationary under every constituent native act, although arbitrary constituent unitaries move it. For $N>k$, a product of two binary singlets on four cells is fixed by every unitary in the composite exchange commutant, but a cross-pair exchange has expectation $1/2$. To verify the invariance, the commutant is spanned by the 35 symmetrised four-site Pauli-word classes. They are polynomials in the collective $L_a=\sum_i\sigma_a^{(i)}$: expanding products gives the distinct-site symmetrised words, with repeated-site terms reducing to lower degree. Each $L_a$ annihilates the two-singlet product, so every commutant element acts there as a scalar. The general classification accommodates these cases; the complete-fold corollary does not extend to them.

### 2.2 Releasing a fold across one cut or all cuts

Assume the complete-fold hypotheses of Theorem 1.3, with $k\ge2$: $k$ equal $k$-level constituents, coherent normalised exchanges, and expectation $-1$ for every pair. In matched coordinates the composite is the normalised determinant vector
$$
\epsilon_k=\frac1{\sqrt{k!}}\sum_{\pi\in S_k}
\operatorname{sgn}(\pi)\,
e_{\pi(1)}\otimes\cdots\otimes e_{\pi(k)}.
$$
The full stage has dimension $D=k^k$. We allow all finite native words on this stage. Write $V_D=\max_p\operatorname{Var}_{i\sim p}(\log p_i)$ over probability vectors of length $D$, omitting zero weights in the variance. The maximal native speed is $\sqrt{V_D}$ [2, Theorem 5.6].

**Theorem 2.3 (Block release and full factorisation of a complete fold).** Across any split of $r$ constituents from the other $k-r$, $1\le r\le k-1$, the Schmidt list is uniform with $\binom{k}{r}$ entries. The exact extent infimum for product separation across this split is
$$
\frac{\arccos\!\left(\binom{k}{r}^{-1/2}\right)}
{\sqrt{V_{k^k}}}.
$$
For one constituent versus the remainder it is
$\arccos(1/\sqrt k)/\sqrt{V_{k^k}}$.
Full factorisation into all $k$ constituents instead has infimum
$$
\frac{\arccos(1/\sqrt{k!})}{\sqrt{V_{k^k}}}.
$$
All these positive infima are unattained by finite words.

*Proof.* Proposition 1.9 gives the flat Schmidt list across this split. The target-class bound [4, Theorem 6.1] and the support-probability formula [4, Theorem 6.2] express the required extent in terms of overlap. Applying [4, Theorem 6.3] to its largest coefficient $\binom{k}{r}^{-1/2}$ proves the block-separation formula.

For a fully factorised unit vector, determinant expansion gives
$$
\langle x_1\otimes\cdots\otimes x_k,\epsilon_k\rangle
=\frac1{\sqrt{k!}}
\det\bigl(\langle x_i,e_j\rangle\bigr)_{i,j}.
$$
Hadamard's inequality bounds the determinant magnitude by the product of its unit row norms. Equality holds precisely for mutually orthogonal $x_i$, and an orthonormal basis attains it. Thus the maximal squared full-product overlap is $1/k!$, the known antisymmetric geometric-entanglement value [7, Lemma 3, Eq. (48)]. [4, Theorem 6.1] proves the full-factorisation infimum and all nonattainment assertions. $\square$

Every fully factorised endpoint must lose at least $1-1/k!$ of its fold-line probability. That amount of leakage is necessary for factorisation, but not sufficient. Complete orthogonal escape has the larger infimum $\pi/(2\sqrt{V_{k^k}})$, while any nonzero departure from the fold line has infimum zero. If the continuation class preserves the fold line, none of these factorisation targets is reachable within that class. The unrestricted extent formulas do not remove the preservation hypotheses proved earlier.

The cost account also distinguishes the resolutions. Initially the constituent costs vanish and
$c_{\rm composite}=C_{1:\cdots:k}=k\log k$.
At the explicit closest block-product endpoint
$\epsilon_I\otimes\epsilon_{I^c}$, the first $r$ marginal entropies are $\log r$, and the others are $\log(k-r)$. Each constituent still has own capacity $k$, including its zero weights. Hence
$$
\sum_i c_i=k\log k-r\log r-(k-r)\log(k-r),
$$
$$
C_{1:\cdots:k}=r\log r+(k-r)\log(k-r).
$$
The blocks share nothing, while correlations remain within them. This account describes the displayed wedge-product endpoint; other closest block products need not have its internal allocation. At full factorisation, every local cost is $\log k$ and fine-cut correlation is zero.

The marginal calculation keeps the original families fixed. A normalised $r$-fold wedge on an $r$-dimensional subspace has one-body density equal to that subspace's projection divided by $r$: basis permutations make its $r$ occupations equal, and their sum is one. The other $k-r$ own weights are zero. Its local cost is consequently $\log k-\log r$, not zero. The complementary block has the corresponding formula with $k-r$. Replacing either constituent algebra by its occupied subspace would answer a different cost question and would lose the displayed full-stage account.

A concise dimensional consequence prevents identifying correlation amount with a universal extent barrier. [2, Theorem 5.6] gives
$\sqrt{V_{k^k}}\sim\frac12k\log k$, so the full-factorisation infimum is asymptotic to $\pi/(k\log k)$, while the initial correlation is $k\log k$. This compares different finite stages and unrestricted family classes. It is not a physical fragility, energy or lifetime statement.

### 2.3 Opening a fold by exchanging one constituent

The block factorisations above describe targets. There is also a direct comparison between two encounters that use the same rule on different matched factors. Write $P=|\epsilon_k\rangle\langle\epsilon_k|$ for a complete $k$-fold on $k$ constituents of capacity $k\ge2$. Prepare two independent copies $A,B$.

**Proposition 2.4 (A constituent exchange across two folds).** Exchanging the complete copies retains both folds. For the intrinsic exchange of their first constituents alone, the probability that the original $A$ cut still passes its fold test is
$$
 p_A(t)=1-(1-k^{-2})\sin^2\!\left(\frac t2\log\frac{k+1}{k-1}\right).
$$
At complete one-site exchange the probability is $1/k^2$. This tests the original support. It does not assert factorisation or destruction of both folds on every cut.

*Proof.* The whole exchange fixes the product vector. On the smaller cut the participating marginals are independent blanks by Proposition 1.4. The exchange mean is $1/k$, so [2, Lemma 1.26] fixes the displayed gap. At full one-site exchange the first core has state $I_k/k\otimes\operatorname{Tr}_1 P$. By Proposition 1.9 the second factor has $k$ equal nonzero eigenvalues $1/k$. The overlap with $P$ is $\operatorname{Tr}[(\operatorname{Tr}_1P)^2]/k=1/k^2$. In the partial exchange the cross term in the survival probability vanishes because the initial vector has $P_A$ eigenvalue one and the exchange is self-adjoint. The squared cosine and sine weights give the result. $\square$

For a three-fold the loss is $(8/9)\sin^2(t\log 2/2)$. Its initial quadratic coefficient is exactly the squared crossing amplitude of [4, Theorem 5.1]. After a full swap the old partners can be found by tracking the exchanged sites. The inverse act recovers the initial cuts. The protected-core example below uses the same test to distinguish a conserved number of folds from the persistence of a fold at a particular boundary.

A different release can leave both interior tests intact. The exterior position groups in Construction 5.3 change their finest correlation partition while their total loads are fixed. Proposition 5.4 calculates the cost in recoverability of leaving a position record outside the reversing acts. There the target is reassembly on the original cut, a stricter request than leaving a sector.

**The cut after the exchange.** At the capacity endpoint the correlation account becomes particularly sharp. The complete $k$-fold is the line
$$
|\epsilon_k\rangle=\frac1{\sqrt{k!}}
\sum_{\sigma\in\mathfrak S_k}\operatorname{sgn}(\sigma)
|\sigma(1)\cdots\sigma(k)\rangle,
\qquad p_k=|\epsilon_k\rangle\langle\epsilon_k|.
$$
For $k=2$ this is $(|01\rangle-|10\rangle)/\sqrt2$; for $k=3$ it is the signed sum of the six permutations of $|012\rangle$. Every constituent is blank, whereas the composite is pure. The complete 2-fold has cost $2\log2$; the complete 3-fold has cost $3\log3$. In both cases the entire cost is $C_\pi$, with no marginal cost left. On a three-level alphabet $\Lambda^4\mathbb C^3=0$. A four-level alphabet nevertheless admits its own complete 4-fold. The algebraic endpoint does not single out the alphabet sizes two and three.

The formation and release analysis already applies to these same folds. Theorem 2.3 gives the flat Schmidt rank $\binom{k}{r}$ across an $r$-constituent split and maximal squared overlap $1/k!$ with a fully factorised state. Thus the two-fold has block/full-product squared overlap $1/2$; the three-fold has one-versus-two squared overlap $1/3$, but full-product squared overlap $1/6$. These different targets have different native extent infima on stages of dimension $4$ and $27$, respectively. They are properties of the already defined exchange structure, not additional bond prescriptions.

### 2.4 What a protected core can reveal

**Proposition 2.5 (Core readings).** A complete $k$-fold has $K_F=\log_+p_k=0$, hence no nonzero intrinsic self-frequency, and its pure marginal factorises from every exterior. In a pure ambient state, each constituent's $2\log k$ of correlation with the rest is directed inward. A common one-factor matrix $Q$ acts collectively by
$\bigl(\sum_iQ_i\bigr)\epsilon_k=\operatorname{Tr}(Q)\epsilon_k$; a common traceless additive reading therefore annihilates the core.

For a probe $P$, set $V\psi=\epsilon_k\otimes\psi$. A unitary transaction $W$ strongly commuting with every core exchange satisfies
$$
WV=VU_P,\qquad U_P=V^*WV\text{ unitary}.
$$
It preserves the core line and acts on the probe alone within that line.

*Proof.* Apply Proposition 1.4 to the complete fold, extending the common additive identity complex-linearly to arbitrary $Q$. [2, Lemma 1.4] gives exterior factorisation and Theorem 1.2 gives inward correlation. Expressing the exterior restriction in Proposition 1.4 through $V$ gives the displayed probe action. $\square$

The probe can change, but no variable interior remains within this fixed line to be read. A scalar response may depend on the specified embedding or exterior encounter; comparing two different fold embeddings is a different experiment from reading two states inside the same one-dimensional core. A one-site encounter need not satisfy the strong-commutation hypothesis. The outgoing block controls initial leakage by [4, Theorem 5.1] and [4, Theorem 5.2]. For a specified supported preparation the finite Krylov test in [4, Theorem 5.3] decides retention at all times. [4, Theorem 5.4] and [4, Proposition 5.5] extend the analysis to words and recomputed slopes. Failure of strong exchange commutation alone does not prove leakage. [4, Construction 5.6] supplies an explicit native opening and reversal; [4, Corollary 5.7] establishes that no proper occupied sector is protected against the unrestricted native class.

Corollary 2.2 gives the converse. Assume a pure ambient state, coherent normalised exchanges and the independent bound $2\le N\le k$. Then stationarity under every native family in the composite exchange commutant is equivalent to a complete $k$-fold. Negative exchange is a conclusion of this criterion. The full family quantifier and composite-only action matter: observing several inactive encounters does not establish the criterion. Proposition 2.5 instead allows a probe to participate and describes its action once the core is known. Both use the same core support, with different stated encounter classes.

**Compression and leakage.** Inward compression also has a broader form. If a supported family $S$ has $p_S A_i p_S=\omega(A_i)p_S$ for all one-constituent observables, it hides those local readings on its support. This controls the compressed block, not the leakage block $(I-p_S)A_i p_S$. Protection needs an interaction condition. For example, averaging the three channels that replace one qutrit by its blank is permutation-covariant. Applied to the complete 3-fold, it has fold fidelity $1/9$, and hence leakage $8/9$. Indeed each replacement gives $(I/3)\otimes\rho_{\mathrm{rest}}$, whose overlap with the pure fold is
$$
\frac13\operatorname{Tr}(\rho_{\mathrm{rest}}^2)
=\frac13\operatorname{Tr}(\rho_i^2)=\frac19.
$$
The two reductions of a pure state have the same nonzero eigenvalues, and $\rho_i=I/3$. Covariance alone has not protected the line.

There is also a native realisation of this distinction. Supply an independent blank environment of the same dimension $D$ as the entire composite, and exchange the two whole systems. [4, Construction 3.6] gives exchange expectation $1/D$ for every input and the fixed native extent $\pi/\log[(D+1)/(D-1)]$ implementing their swap. The reduced channel replaces the composite by its blank. It is covariant under every composite unitary, yet takes a complete fold to fold probability $1/D$. The environment receives the original state and cost; the endpoint has no residual cross-correlation. Thus reduced channel covariance cannot substitute for the support-retention criterion even when the complete transaction is native and accounted for.

One complete 3-fold spans the collective $SU(3)$-singlet sector on three qutrits. For $m\ge2$ a product of $m$ such folds spans only one line in that sector on $3m$ qutrits. The sector dimensions for $m=1,2,3,\ldots$ are
$$
\operatorname{Cat}_3(m)=\frac{2(3m)!}{m!(m+1)!(m+2)!}=1,5,42,\ldots .
$$
This count follows from the rectangular Young diagram $(m,m,m)$ and the hook-length formula. Every singlet state has blank one-site marginals, but operators commuting with the collective group can act nontrivially on its singlet multiplicity. The projector onto any chosen singlet vector is already such an operator. A many-dimensional singlet code therefore retains information unavailable on one complete-fold line; it does not inherit that line's immunity to every strongly symmetric operation.

Across any bipartition of a pure fold, [4, Theorem 7.4] and [4, Theorem 7.6] give the environmental requirements and extent infimum for decorrelation preserving both block marginals. For a three-fold split $A\mid BC$, the target is $(I_3/3)\otimes(P_{\wedge^2}/3)$ by Proposition 1.9. Making all three cells independent while preserving each cell marginal gives $I_{27}/27$, whose $BC$ marginal is $I_9/9$. Their ranks, nine and 27 respectively, give the minimum dimensions of the purifying environments. Theorem 2.3 treats pure-state factorisation. Sector escape alone can preserve all entanglement, as a transfer between orthogonal Bell states does.

The spectral formation question uses the same fixed support. For $N$ equal $k$-level constituents with coherent normalised exchanges, let $P_{\rm a}$ be their joint negative-sector projection, of rank $q=\binom{k}{N}$ when $N\le k$. On the full stage $M_D$, $D=k^N$, with decreasing initial eigenvalues $\lambda_i$, [2, Theorem 5.2] and [2, Theorem 5.4] give
$$
\max_{\mathrm{finite\ native}}\operatorname{tr}(\rho'P_{\rm a})
=\sum_{i=1}^{q}\lambda_i.
$$
[4, Corollary 5.7] therefore permits exact formation in that sector precisely when $\operatorname{rank}\rho\le q$. For a complete fold, $q=1$, so an internal unitary can form it exactly only from a pure composite; its best attainable probability from a mixed input is $\lambda_{\max}$. For $N>k$ the joint negative sector is zero. These conclusions concern the full quantified family class, and do not select the forming transaction. The explicit native product-to-singlet cycle and its return are given in the cycles following [4, Theorem 6.4].

For a pure initial vector, the closest vector in a nonzero target sector has squared overlap $\langle\psi,P_{\rm a}\psi\rangle$. Thus [4, Theorem 6.1] gives formation extent infimum
$$
\frac{\arccos\sqrt{\langle\psi,P_{\rm a}\psi\rangle}}{\sqrt{V_D}},
$$
positive and unattained when the initial vector is outside the sector. [4, Theorem 6.3] treats factorisation across a cut. Theorem 2.3 applies that test to the fold. In particular, a word that leaves the fold line can retain all bipartite correlation.

Including an environment changes the rank question and the account together. If the complete initial density on $SE$ has rank $R$, and $E$ has dimension $e$, [4, Corollary 5.7] applied to $P_{\rm a}\otimes I_E$ gives exact sector formation precisely when $R\le qe$. For an independent initial product of ranks $r,s$, this is $rs\le qe$. A pure fold output forces the whole initial nonzero spectrum into the environment, by [2, Lemma 1.4]. An independent blank environment cannot improve the maximum sector probability: its eigenweights are $\lambda_i/e$, each repeated $e$ times, so the largest $qe$ weights in [2, Theorem 5.4] still sum to $\sum_{i=1}^q\lambda_i$. Include any nonblank resources in the budget [2, Proposition 3.9] and account for their restoration using the erasure and formation accounts in [4, Theorem 7.3] and [4, Proposition 7.7].

Recording the sector is another distinct operation. [3, Proposition 4.3] with $E=P_{\rm a}$ writes a binary support record using counted ready resources. Conditional on its positive-weight yes record, the source density is $P_{\rm a}\rho P_{\rm a}/\operatorname{tr}(\rho P_{\rm a})$. This can be pure for a rank-one fold even when the original source was mixed. The complete recorded state still retains the complementary branch and the initial spectrum, so there is no conflict with the unconditional rank obstruction. No normalised branch exists at zero weight, and selecting the successful record as the actual successor is not supplied by the construction.

### 2.5 Recording and exporting a constituent

On an already certified complete fold, the sector recorder gives a deterministic yes and leaves the core unchanged. Its yes memory is pure, of cost $\log2$, not blank. A single observed yes instead identifies a filtered branch; it does not establish certainty of the initial support. Theorem 1.6 and Proposition 1.7 give the support conditions and their error bounds. The following tests then touch the core itself and measure how their acquisition opens it.

**Construction 2.6 (Core-sensitive records and native constituent export).** Let the source core be $p_k$. For a finite projective record $\{E_a\}_{a\in\mathcal X}$, with $\sum_aE_a=I$, supply a $d_R$-level memory in the ready vector $|0_R\rangle$, $d_R\ge|\mathcal X|$, with orthogonal labels $|a\rangle$ and a ready binary flag. Put $q_a=\langle\epsilon_k,E_a\epsilon_k\rangle$. A fixed two-act [3, Proposition 4.3] word realises the record and gives
$$
\rho'_C=\sum_aE_ap_kE_a,\qquad
H(\rho'_C)=H(q),\qquad
\operatorname{tr}(p_k\rho'_C)=\sum_aq_a^2,
\qquad I(C:R)=2H(q).
$$
Retain this record and apply the native binary fold test to a new ready memory. Its exact joint law is
$$
\Pr(R=a,\text{fold yes})=q_a^2,\qquad
\Pr(R=a,\text{fold no})=q_a(1-q_a).
$$
Both words have two extents $\tau=\pi/\log(3+2\sqrt2)$. The second can reuse the independent flag in its reversed known orientation. Its additional binary memory contributes $\log2$. Before this second test, the complete account is
$$
c_C=k\log k-H(q),\qquad c_R=\log d_R-H(q),
\qquad c_F=\log2,
$$
$$
c_C+c_R+c_F+I(C:R)=k\log k+\log d_R+\log2.
$$

There is also an exact native export. Let $A$ be one core constituent, $B$ the remaining $k-1$, and let $R\cong\mathbb C^k$ be independently ready in $e_1$. With a ready binary flag, a fixed two-act word produces
$$
|\epsilon_k\rangle_{AB}\otimes|e_1\rangle_R\otimes|0_F\rangle
\longmapsto
|e_1\rangle_A\otimes|\epsilon_k\rangle_{RB}\otimes|1_F\rangle.
$$
In the corresponding constituent order, the old core and the receiving correlations obey
$$
\rho'_{AB}=|e_1\rangle\langle e_1|\otimes
\frac{P_{\wedge^{k-1}}}{k},\qquad
\operatorname{tr}(p_k\rho'_{AB})=\frac1{k^2},
$$
$$
I(A:B)_{\mathrm{out}}=0,\qquad I(B:R)_{\mathrm{out}}=2\log k,
\qquad \rho_R=I_k/k.
$$
The complete endpoint account is
$$
c_{AB}=(k-1)\log k,\quad c_R=0,\quad
I(AB:R)=2\log k,\quad c_F=\log2,
$$
whose sum equals the initial $(k+1)\log k+\log2$.

*Proof.* For the projective record, take the orthogonal isometries of [3, Proposition 4.3]
$$
U\psi=\psi\otimes|0_R0_F\rangle,\qquad
V\psi=\sum_aE_a\psi\otimes|a_R1_F\rangle.
$$
Orthogonality of the projections makes $V$ an isometry; the flag separates its range from that of $U$. The nonzero vectors $E_a\epsilon_k/\sqrt{q_a}$ are orthonormal, so the unread source has spectrum $q$. The core–memory state is pure, giving $I(C:R)=2H(q)$. Also $p_kE_a\epsilon_k=q_a\epsilon_k$, which gives the joint yes weight $q_a^2$; subtracting from $q_a$ gives the no weight. These statements include zero-weight branches without normalising them. The cost formulas follow from [2, Theorem 1.23].

For export use instead
$$
V\psi=\operatorname{SWAP}_{A,R}(\psi\otimes e_{1,R})\otimes|1_F\rangle,
\qquad U\psi=\psi\otimes e_{1,R}\otimes|0_F\rangle.
$$
[3, Proposition 4.3] applies again. The swap transfers the old constituent into the receiver and puts the ready vector in its place. Proposition 1.9 gives $\rho_B=P_{\wedge^{k-1}}/k$. The flat Schmidt list gives old-fold overlap $(1/k)(1/k)=1/k^2$; the endpoint entropies give the remaining statements. $\square$

![The probability of retaining the old fold oscillates at different rates for two, three and four constituents. Export puts the receiver in the original constituent’s place.](figures/fold.png)

*Figure VII.1. On the left, Proposition 2.4 exchanges one site of two folds. The old cut first reaches $1/k^2$ at $t=\pi/\log[(k+1)/(k-1)]$. On the right, Construction 2.6 exports $A$ to a ready receiver $R$. The fold on $RB$ is certain. The independent flag is omitted.*

For a single rank-one constituent event, Proposition 1.9 gives $q=1/k$. The binary record therefore leaves fold probability $1-2/k+2/k^2$. Every one-site marginal remains blank, but a swap between the tested slot and any other slot has mean $-1+2/k$. Indeed, writing the matched event as $E_i$, the pinched swap mean is
$$
-\langle E_1E_j+(I-E_1)(I-E_j)\rangle=-1+2/k,
$$
using zero same-label coincidence. Swaps between two untested slots retain mean $-1$. Unchanged local blanks thus do not certify retention of the original core.

Resolving all labels of $\ell$ specified slots uses a memory of dimension $k^\ell$, including its zero-weight repeated-label alternatives. Its $(k)_\ell=k!/(k-\ell)!$ possible outcomes are equiprobable, so the unread core has entropy $\log\bigl((k)_\ell\bigr)$ and fold probability $1/(k)_\ell$. Every one-site marginal remains blank. For one resolved slot, each joint label-and-verification outcome has weight $1/k^2$ for yes and $(k-1)/k^2$ for no. The old one-versus-rest mutual information is $\log k$, compared with its original $2\log k$. Full label recording yields the classical permutation mixture in Proposition 1.9.

A block record has a different release resolution. For $1\le\ell<k$, record the wedge-subset projections $|\epsilon_A\rangle\langle\epsilon_A|$, $|A|=\ell$, and their complementary failure projection on that block. A memory of dimension $r+1$, $r=\binom{k}{\ell}$, suffices. On the fold, failure has zero weight and the $r$ branches $\epsilon_A\otimes\epsilon_{A^c}$ are equiprobable. Both block marginals remain fixed, their mutual information decreases from $2\log r$ to $\log r$, and the old-fold probability is $1/r$. Within-block swaps remain negative and cross-block swap means become zero. This is recorded release with residual block correlation. [4, Theorem 7.4] and [4, Theorem 7.6] require the stronger unconditional product target.

<!-- keep 15 lines -->

The records therefore distinguish the following laws on the stated fold family:

| Signature | Complete 2-fold | Complete 3-fold | Complete $k$-fold |
|---|---:|---:|---:|
| Specified rank-one constituent event | $1/2$ | $1/3$ | $1/k$ |
| Pair mutual information | $\log4$ | $\log3$ | $\log[2k/(k-1)]$ |
| Fold test after binary event record | $1/2$ | $5/9$ | $1-2/k+2/k^2$ |
| Fold test after resolved one-slot record | $1/2$ | $1/3$ | $1/k$ |
| Old-fold test after export | $1/4$ | $1/9$ | $1/k^2$ |

Pair mutual information describes the certified preparation and requires more than a single copy. The other rows have direct record tests. Retain all constituent and verification records when recomputing the slopes. A later test reads the disturbed source. Export moves the fold to $(R,B)$ without copying a constituent. The receiver has a blank marginal and is correlated with $B$.

At known capacity and matching, these records probe the core. The distinct laws can identify a fold size among calibrated candidates tested at the same interface. A single outcome can remain ambiguous and an unknown cut cannot be inferred from these laws alone. Higher complete folds remain possible.

**Physical interpretation.** To apply Proposition 1.9 and Construction 2.6, the preparation and probe must implement the stated tests or an equivalent receiving law. Identifying spatial emission, species, charge, spin, colour, energy or propagation requires further evidence.

The representation identity $U^{\otimes k}\epsilon_k=(\det U)\epsilon_k$ gives an exact conditional correspondence: $\epsilon_3$ is the invariant tensor of three fundamental $SU(3)$ factors. This does not assign their physical role. If they represent colour, spin and other degrees of freedom can reside elsewhere; if an embedded group represents physical rotations, the complete fold is its singlet. Consequently permutation sign alone does not determine the spin/statistics of the whole physical object. Also, $\epsilon_2$, of Schmidt rank two, is not the rank-three colour singlet in $\mathbf3\otimes\overline{\mathbf3}$ under local isometries. This excludes that literal sector assignment, without excluding an additional two-fold spin or relational sector [8].

For example, the same protected line tensored with an exterior two-dimensional factor admits either trivial rotations on that factor or the defining action of $SU(2)$. A full turn acts as $+I$ or $-I$ respectively, with identical core permutation data. A relative phase test would need a reference path on which that turn is absent. Likewise Theorem 4.3 constrains the additive labels of the specified transitions. A charge assignment also needs a coupling to a calibrated probe that fixes which conserved combination it reads and in what units.

**Protection of the core.** In [4, Construction 5.6] a native act takes the antisymmetric line to a product or to the orthogonal symmetric vector. Protection requires a condition such as the commutation in Proposition 1.4. The comparison with strong binding rests on the contrast between interior acts and export in Construction 2.6. Its physical interpretation depends on which interactions act and which boundary the probe tests.

## 3. Occupation, exterior readings and signed labels

To detect an organisation whose core is stationary, give it a register or an exterior degree of freedom. We specify which occupations the register can represent and which external tests can read a line or sign.

### 3.1 Occupation registers and collective ladders

A register with one bit per mode limits the occupation of each mode. Which extra condition selects the antisymmetric subspace? Theorem 1.1 links the held-apart condition $\omega(g_{ij})=-1$ to zero same-vector coincidences in every basis and to a strictly positive correlation floor. Theorem 1.3 then identifies the joint support as exterior support. This route uses observable exchange constraints; it does not infer statistics by minimising an unexplained penalty for repeated labels.

There are three finite spaces worth keeping distinct. For an alphabet of size $d$, the ordered fixed-basis zero-diagonal space for $N$ slots has dimension $N!\binom dN$. The exterior sector $\Lambda^N\mathbb C^d$ has dimension $\binom dN$. A binary occupation register with $N$ occupied cells also has dimension $\binom dN$. Agreement of the last two dimensions permits a bridge, while the first has an extra ordering multiplicity.

**Proposition 3.1 (Finite occupation register).** On $(\mathbb C^2)^{\otimes d}$, set
$$
b_i^+=|1\rangle_i\langle0|,\quad b_i^-=(b_i^+)^*,\quad
n_i=b_i^+b_i^-,\quad Z_i=I-2n_i.
$$
Operators at different cells commute, $(b_i^+)^2=0$, and the $N$-occupation subspace $E_N$ has dimension $\binom dN$. After choosing an ordering,
$$
c_i^+=\left(\prod_{j<i}Z_j\right)b_i^+,
\qquad c_i^-=(c_i^+)^*
$$
satisfy the canonical anticommutation relations on this finite register.

*Proof.* The first assertions follow from the binary matrix units and the subset basis. For $i<j$, the string in $c_j^+$ contains the sole factor $Z_i$ that anticommutes with $b_i^+$; all other factors commute. This gives the off-site minus sign. On one site, $b_i^-b_i^++b_i^+b_i^-=I$. $\square$

Nilpotency follows from the chosen binary matrix units. Neither the entropy ceiling nor this encoding establishes antisymmetric support of a state. The ordered strings realise the displayed algebraic relations without selecting a physical ordering of space. The bridges below show how the same register can represent different specified exchange sectors.

**Proposition 3.2 (Occupation bridges).** Let $|0\rangle$ be the empty register. The maps from ordered slot tensors defined by
$$
A_b|i_1\cdots i_N\rangle
=\frac1{\sqrt{N!}}b_{i_1}^+\cdots b_{i_N}^+|0\rangle,
\quad
A_c|i_1\cdots i_N\rangle
=\frac1{\sqrt{N!}}c_{i_1}^+\cdots c_{i_N}^+|0\rangle
$$
are unitary bridges from, respectively, the symmetric zero-diagonal subspace and the exterior subspace onto $E_N$. On the full ordered tensor space they are partial isometries, and repeated-index vectors belong to their kernels.

*Proof.* A normalised sum of the $N!$ distinct orderings maps to its occupation subset with coefficient one for $A_b$. For $A_c$, the permutation sign in the normalised exterior vector cancels the sign from reordering the creation operators. Distinct subsets are orthogonal. Repeated creation at a cell vanishes. These facts identify the initial and final projections of each map. $\square$

The two bridges encode different slot symmetries in a common register. They do not make symmetric and antisymmetric wavefunctions identical on the original slot algebra. Ordinary one-dimensional exchange characters are the trivial and sign characters. Additional permutation representations are possible if a representation and hidden multiplicity are supplied. A maximally mixed multiplicity factor adds no cost against its own blank, while a prepared pure multiplicity of dimension $q$ adds $\log q$. Thus “hidden multiplicity costs nothing” is true for its blank preparation, not for every encoded state.

**Proposition 3.3 (Finite collective ladder).** Let $|n\rangle_k$ be the normalised symmetric state of $k$ binary cells with $n$ occupied cells, and set $J_+=\sum_i b_i^+$. For $0\le n<k$,
$$
J_+|n\rangle_k=\sqrt{(n+1)(k-n)}\,|n+1\rangle_k.
$$
At full occupation $J_+|k\rangle_k=0$. For fixed $n$, the coefficient of $J_+/\sqrt k$ tends to $\sqrt{n+1}$ as $k\to\infty$. For $k\ge2$, a non-scalar Hermitian operator acting on just one cell does not preserve the whole symmetric subspace.

*Proof.* Each subset has $k-n$ empty positions, so at $n=k$ no term acts. Otherwise each resulting subset has $n+1$ preimages. Normalisation gives the square root. The limit is immediate at fixed $n$. For the last assertion choose an orthonormal pair $u,v$ with a nonzero off-diagonal matrix element of the local operator, after a basis change if necessary. Its action on $u^{\otimes k}$ has a component with $v$ in only the acted-on position, which is not symmetric. $\square$

The limit is a statement about matrix elements on fixed finite occupations. An unbounded oscillator operator and its canonical commutator require a domain and a completion. Collective preservation also depends on the encounter: a channel covariant under permutations need not preserve symmetric support. A register's collective ladder is therefore a possible carrier organisation, not the inevitable successor of individual binary cells.

The permutation action on binary cells supplies no antisymmetric line for three or more cells, since $\Lambda^k\mathbb C^2=0$ for $k>2$. An ordered creation-string construction cannot be substituted for such a line. More generally, Schur–Weyl decomposition keeps the representation space and its multiplicity separate. For three qutrits under the collective $SU(3)$ action,
$$
(\mathbb C^3)^{\otimes3}\cong V_{10}\oplus(V_8\otimes\mathbb C^2)\oplus V_1,
$$
so its commutant is $\mathbb C\oplus M_2\oplus\mathbb C$, of complex dimension six. This is the count $1+4+1$ for a specified collective action, not a count of physical spin species or interactions.

### 3.2 Exclusion, correlation and a readable shell

Under the all-basis exchange condition, the occupation ceiling is intrinsic to the specified factors: $N\le k$, every one-factor eigenvalue is at most $1/N$, and $H_i\ge\log N$. Hence
$$
c_i\le\log(k/N),\qquad
c_S\ge N\log k-\log\binom kN.
$$
For two factors the stronger correlation inequality is
$$
I(S_1:S_2)\ge
\log\frac{2}{1-\operatorname{tr}(\rho_1^2)}
\ge\log\frac{2k}{k-1}.
$$
These are Theorem 1.1 and Theorem 1.3. Proposition 1.8 strengthens the many-constituent account to the sharp correlation floor
$$
C_\pi\ge N\log k-\log\binom{k}{N},
$$
attained by the normalised antisymmetric projection. Exclusion therefore forces positive correlation cost, but neither its scalar value nor its full correlation operator selects antisymmetric support; Proposition 1.8 gives an exact counterexample. The finite tests in Theorem 1.6 and Proposition 1.7 certify that support and bound departures from it. These results share one exchange structure and one cost account.

The fixed-basis count $N>d$ forces at least one repeated label. To infer a resource cost one must specify how the repeated labels are registered and what must be renewed. The dimension of a single cell alone gives no count of external communication channels.

A pure pair of equal-capacity factors admits an antisymmetric matching exactly when every positive marginal eigenvalue has even multiplicity (Theorem 1.3). For a fixed matching, even the two marginals together may fail to determine the swap sign. The states $\psi_\pm=(|01\rangle\pm|10\rangle)/\sqrt2$ have blank marginals and opposite swap signs. A one-site phase interchanges them. Every sum of one-body observables has the same expectation in both states, but its distribution can change. For the bit flip $X$, the sum $X_1+X_2$ gives zero with certainty in $\psi_-$ and gives $-2$ or $2$ with equal probabilities in $\psi_+$.

**A readable shell.** A composite description can contain a protected complete fold without being exhausted by it. Its exterior factors can carry nonuniform weights, signed readings, and transactions. Exact core purity imposes one useful restriction: those factors must factorise from the core, although they may be correlated with one another. Allowing core–exterior entanglement requires relaxing exact purity of the core marginal.

**Construction 3.4 (Fold with a spectral shell).** Let $F$ be a complete $k$-fold and let $C,T$ be binary factors. For $0<p<1$, $p\ne1/2$, prepare
$$
|\Psi_p\rangle=|\epsilon_k\rangle_F\otimes
\left(\sqrt p\,|00\rangle+\sqrt{1-p}\,|11\rangle\right)_{CT}.
\tag{3.1}
$$
The shell $C$ has $\rho_C=\operatorname{diag}(p,1-p)$. Its own act gives the joint observable $B=X_C\otimes X_T$ the expectation
$$
\omega_t(B)=2\sqrt{p(1-p)}\cos\left(t\log\frac p{1-p}\right).
\tag{3.2}
$$
Meanwhile $\rho_C,\rho_T$, and the complete-fold core remain stationary. With $H_{\mathrm{bin}}(p)=-p\log p-(1-p)\log(1-p)$, the costs are
$$
c_{FC}=k\log k+\log2-H_{\mathrm{bin}}(p),\quad
C_{(F,C)}=0,\quad I(C:T)=2H_{\mathrm{bin}}(p).
$$

*Verification.* The act multiplies the two amplitudes in (3.1) by $p^{it}$ and $(1-p)^{it}$; taking their cross term gives (3.2). Partial traces erase that phase, while tensor factorisation gives the cost formulas. On the occupied support of $FC$, its logarithmic slope agrees with the shell slope; the pure core contributes zero. $\square$

The joint reader $\operatorname{alg}(B)$ detects phase dependence that neither marginal reveals. Put $\nu=\log[p/(1-p)]$. The event $(I+B)/2$ has different probabilities for two preparations at extent $t$ exactly when their values of $\operatorname{sech}(\nu/2)\cos(t\nu)$ differ. At $p=3/4$ the frequency is $\log3$ and the contrast is $\sqrt3/2$.

Different cosines can give the same reading. Choose $\nu>0$ with $\cosh(\nu/2)=3/2$ and $\cos(t\nu)=-1/3$. For gaps $\nu,2\nu$ the contrasts are $2/3,2/7$ and the cosines are $-1/3,-7/9$. Both event probabilities are $7/18$.

Purity guarantees that the core factorises. Any independent core, even a mixed one, gives the same shell reading under the stated act on $C$. The frequency comes from the shell spectrum.

### 3.3 Signed readings and neutral elevation

A signed boundary reading requires a specified observable and a family of encounters under which it is retained or exchanged. For example, the shell in (3.1) has $\omega(Z_C)=2p-1$. Changing its configuration can reverse that reading while preserving the core. Whether this is a conserved charge depends on the encounters; $Z_C$ is not promoted to electric charge by its notation. If conjugation is used to define an anti-configuration, the signed observable must be odd under that specified conjugation, and all other data must be transported with it. Spectral cost is preserved by this transport. Equal cost alone does not prove annihilation, opposite electromagnetic charge, or a physical antiparticle symmetry.

To assign a signed label, test both its behaviour under the chosen reversal and its conservation by the permitted reactions. Theorem 4.3 derives the additive labels by imposing all the conservation equations together.

**Proposition 3.5 (Parity and neutral elevation).** Two independent conditional statements hold.

First, for $N$ additive readings taking values $\pm q$ with $q\ne0$, their sum is $q(N-2n_-)$. A zero sum requires even $N$. This assertion requires that signed alphabet; it does not apply merely because a core has an odd number of constituents.

Second, for a fixed core marginal $\rho_C$, every extension by a factor $A$ obeys
$$
c_{CA}-c_C=c_A+I(C:A)\ge0.
\tag{3.3}
$$
If the added factor is nonblank, the inequality is strict. The equality conditions are a blank added factor and a product extension.

*Proof.* Count the two signs for the first assertion. For the second, universal preservation on a cut (UPR) gives $c_{CA}=c_C+c_A+I(C:A)$ [2, Theorem 1.23]. The two added terms are relative entropies. They vanish precisely at a blank marginal and a product state, respectively. $\square$

Equation (3.3) provides a precise sense in which neutralising an unchanged charged core by a nonblank exterior can elevate total cost. It does not compare arbitrary neutral and charged states whose core marginals differ. In particular, the complete 3-fold already has zero additive traceless reading, and cannot supply a charged proton simply through its odd cardinality. A proton comparison must use a larger composite with a separately realised charged boundary. A neutron comparison must then specify another total configuration, its boundary neutrality, retained core data, cost difference, and the encounter connecting it to charged products. The proposed states determine their readings and their cost difference. The comparison must verify those values and exhibit the proposed encounter.

The shared-unit problem precedes numerical calibration. On the binary signed alphabet, two factors have possible sums $0,\pm2q$, whereas three have $\pm q,\pm3q$; these sets contain no common nonzero magnitude. On an odd-dimensional local alphabet, a traceless reading cannot have only odd integer multiples of one unit, because their sum would be odd. The binary parity construction and the complete qutrit wedge therefore cannot silently serve as the same charged constituents. Adding a distinct charge factor gives a valid larger model, whose alphabet and encounter must then be displayed.

There is useful representation arithmetic at this boundary. For an explicitly assigned $SU(2)$ doublet $V_{1/2}$,
$$
\dim\operatorname{Hom}_{SU(2)}(V_{1/2},V_{1/2}^{\otimes2})=0,
\qquad
\dim\operatorname{Hom}_{SU(2)}(V_{1/2},V_{1/2}^{\otimes3})=2.
$$
Proposition 5.5 proves both counts, realises the allowed three-output maps by native acts and determines the part of an input reading available at each output. Its additional doublet assumption is independent of the parity of an occupation count.

### 3.4 From a conserved reading to a detectable signal

A carrier is specified operationally: a family or encoded subspace bears a distinction, an encounter transfers it, and a receiving boundary discriminates specified alternatives. The transfer examples in [3, Proposition 4.2] and [3, Proposition 4.3] distinguish carriage from registration. Successive SWAPs can transfer a state and finish with independent factors; an enduring source record can instead leave source and receiver correlated.

Correlation cost belongs to a specified joint state and constituent cut. Emission and reception concern transactions and the records they make accessible. Such transactions can create, redistribute or remove correlation while satisfying the same UPR account. Internal correlation alone does not establish an ongoing exchange, an emitted carrier or physical radiative energy. The complete fold already gives an example with internal correlation and no exterior correlation; its own intrinsic act is stationary.

The inside/outside distinction remains relative to the chosen families. A receiver may be inside a larger composite without observing that composite as a whole. Its record establishes only the alternatives its boundary distinguishes. Thus the transfer constructions supply precise candidates for an account of radiation, while a physical radiation identification still needs its propagation, detection and energy relations in the same configuration.

**Conservation and transfer.** A unitary $W$ conserves $Q=Q^*$ when $W^*QW=Q$. For an intrinsic act $[K_U,Q]=0$ suffices. The spectral blocks of $Q$ then give exact selection rules.

For a fixed independent environment $\sigma_E$, let $\Phi(\rho)=\operatorname{Tr}_E[W(\rho\otimes\sigma_E)W^*]$. Strong conservation $[W,Q\otimes I_E]=0$ implies that $W$ commutes with every local spectral projection of $Q$ and with $U_t\otimes I_E$ for $U_t=e^{itQ}$. Thus $\Phi$ preserves the distribution of $Q$ and obeys $\Phi(U_t\rho U_t^*)=U_t\Phi(\rho)U_t^*$.

For a general channel, covariance and preservation of the mean for all inputs ($\Phi^*(Q)=Q$) are logically independent.

Take $Q=\operatorname{diag}(0,1,2)$. Swapping with an identical system ready in $|0\rangle$ conserves $Q\otimes I+I\otimes Q$ and gives a covariant reset that can change the local mean. Conversely, measure $Q$ and prepare $|0\rangle$, $(|0\rangle+|2\rangle)/\sqrt2$ or $|2\rangle$ for outcomes $0,1,2$ respectively. Each preparation has the recorded mean, so the channel preserves the mean for every input. The invariant input $|1\rangle\langle1|$ gives an output whose $(0,2)$ entry changes from $1/2$ to $-1/2$ under $U_{\pi/2}$, ruling out covariance.

For an additive reading $Q_A+Q_B$, a conserving operator can be expanded in weight components $A_\nu\otimes B_{-\nu}$, where $[Q_A,A_\nu]=\nu A_\nu$ and $[Q_B,B_{-\nu}]=-\nu B_{-\nu}$. Resolve matrix units between the spectral projections of each local reading to obtain this expansion. Every nonzero weight transfer is balanced by its counterpart; the zero-weight components can change or record other distinctions without transferring this reading. The expansion permits paired transfer and pure record channels without forcing either to occur.

A mode propagating at speed $v>0$ with amplitude decaying as $e^{-\Delta t}$, $\Delta>0$, has attenuation length $v/\Delta$. A conserved mode has $\Delta=0$, but conservation does not imply propagation. Uncoupled cells can retain a reading forever without moving it one cell. A translation-covariant chain can propagate collective modes even when a single cell has no persistent excitation. A reach law needs an encounter structure and a clock.

For a finite generator, a pole $\lambda$ of order $m$ in the scalar response contributes $e^{\lambda t}$ times a polynomial of degree $m-1$. Indeed the inverse Laplace transform of $c_j/(z-\lambda)^j$ is $c_j t^{j-1}e^{\lambda t}/(j-1)!$. For a decaying response the largest real part among its poles fixes the exponential rate. Two readings can share that rate with different polynomial factors. At a multiple pole, orthogonality to an eigenvector alone need not remove the mode. For a sequence of larger systems one must also control these rates and coefficients.

A conserved offer spread uniformly over a front of measure $A(t)$ has density proportional to $1/A(t)$. An inverse-distance power follows only after the geometry and growth law of that front are supplied.

On a cyclic chain the shift character $e^{i\kappa}$ fixes $\kappa$ modulo $2\pi$. A wavelength requires a spatial calibration. At a stationary interface with common tangential period $d>0$, conservation of $e^{id k_\parallel}$ gives $k_{2\parallel}-k_{1\parallel}=2\pi m/d$ with $m\in\mathbb Z$. The tangential wave numbers agree for $m=0$ or for continuous tangential translation symmetry. With this equality and isotropic dispersion, $k_1\sin\theta_1=k_2\sin\theta_2$ for angles from the normal. The two dispersion relations supply $k_1,k_2$ at the common frequency. Symmetry alone fixes neither a common speed nor a frequency–energy conversion.

A linear dispersion $E(p)=v|p|$ gives constant group speed on each sign branch. Near a smooth nondegenerate minimum $p_0$ the leading change is $\tfrac12 E''(p_0)(p-p_0)^2$. If $p$ is calibrated momentum and $v_g=E'(p)$ is velocity, the inverse curvature gives the local inertial response $dp/dv_g$ at the minimum. Identifying $E$ with reference cost would require a further assumption.

**The receiving test.** [3, Theorem 2.3] tests a specified encounter using its pulled-back receiving effects. A non-scalar source effect gives an available discriminable source direction; scalar effects give none. The comparison fixes the realised transaction word, other input factors and receiving protocol. It does not recompute a different native word for each counterfactual source state.

This distinction matters for a composite carrier. An allowed support path can cancel, and a perfectly transmitted population label can coexist with an unread phase. The SWAP and directional CNOT examples in the common protocol development make both failures explicit. For the present application, the actual effect span establishes which source distinctions reach the receiver; a spatial speed still requires localisation readings and clocks.

For source $B$ and reader $A$, an eigenvalue of $\mathcal L$ is absent from the response
$\chi_{AB}(z)=\operatorname{Tr}[A(z-\mathcal L)^{-1}B]$
exactly when its entire Laurent principal part vanishes. At a simple pole of the resolvent it suffices to test the residue. Higher orders matter in the example in §3.5. Overlapping poles need not produce peaks at their imaginary parts. The linewidth in [4, Eq. (2.5)] of [4, Theorem 2.4], a detector's threshold and a branching probability are distinct quantities.

### 3.5 Spectral lines, assembly and repeatability

An assembled system can preserve its constituent identities while presenting new frequencies. The source of those frequencies must be identified before its spectrum is read as an internal ladder. Construction 3.4 supplies one route: stationary core, nonuniform shell, and a crossing reader. Another is an encounter of several noncommuting families whose intrinsic slopes move the joint state. In either case the comparison uses the actual larger state and its receiving boundary.

In the native character expansion [2, Eq. (2.1)] of [2, Proposition 2.4], the frequencies are differences of occupied logarithmic weights. The state and detecting observable fix the coefficients and hence the visible lines. A pure complete fold has no occupied difference, and its exact zero slope gives no ambient frequency either. A nonuniform shell can supply differences, but its own boundary remains stationary under its own act. A detecting algebra must cross the moving coherences, as in (3.2), or receive them through an actual encounter. A spectral projection commuting with the density is fixed by the corresponding intrinsic action. A sharp spectral label need not move.

The spectrum also need not be independent of cost. For the binary shell with positive gap $\nu=\log[p/(1-p)]$,
$$
c_C(\nu)=\frac\nu2\tanh\frac\nu2-\log\cosh\frac\nu2,
\qquad
\frac{dc_C}{d\nu}=\frac{\nu}{4\cosh^2(\nu/2)}.
$$
Thus native frequency and marginal cost are linked through the same weights. An exterior that fails to read those weights is spectrally blind in an operational sense; that does not make the frequency mathematically independent of them.

A scale-free ratio need not be fixed across configurations. Two independent instances of Construction 3.4, with weights $q=3/4$ and $p=3^r/(1+3^r)$, have positive log-gap ratio $r$ for every $r>0$. Both retain the same factor dimensions, core types and kinds of detecting effects: their gaps are $\log3$ and $r\log3$. A common slope normalisation cancels in the ratio, while the admissible state dependence remains. Deriving a particular observed ratio therefore requires a constraint tying or selecting those weights, not merely elimination of a unit convention.

In a finite unitary character sum, tracing out $E$ replaces each coefficient $A_\nu$ of $e^{i\nu t}$ by $\operatorname{Tr}_E A_\nu$. This can remove a line but cannot broaden it. A finite observation window can broaden a measured peak. In the following example damping enters through the generator.

In [4, Eq. (2.4)] of [4, Theorem 2.4] take $\mathcal L(\rho)=-i[\omega_0 Z/2,\rho]+\gamma(X\rho X-\rho)$. Then $\mathcal L(X)=\omega_0 Y$ and $\mathcal L(Y)=-\omega_0 X-2\gamma Y$. The eigenvalues on this block are $-\gamma\pm\sqrt{\gamma^2-\omega_0^2}$. For $0<\gamma<\omega_0$ the frequency is $\sqrt{\omega_0^2-\gamma^2}$. Inverting the block gives
$$
 \chi_{Y,X/2}(z)=\frac{\omega_0}{z^2+2\gamma z+\omega_0^2}.
$$
At $\omega_0=\gamma>0$ this is $\gamma/(z+\gamma)^2$, a double pole with zero residue. The eigenvector is $X+Y$. The orthogonal reader $X-Y$ still gives $\chi_{X-Y,X/2}(z)=1/(z+\gamma)$. The two time responses $\gamma t e^{-\gamma t}$ and $e^{-\gamma t}$ share the same exponential rate. The Ritz rule for native differences in [2, Eq. (2.1)] need not hold for dissipative peaks.

<!-- keep 6 lines -->

**Repeatability.** Assembly requires a supported joint state, compatible encounters, and distinguishable outputs. Exterior-sector exclusion supplies an occupancy ceiling, while the collective register supplies a possible ladder. Neither orders orbital levels, produces a Coulomb potential, or chooses a stable molecular geometry. These require actual additional families and their state-derived slopes, or a separately declared comparison model whose selection remains an open bridge.

Identical spectra across assemblies follow from an isomorphism transporting all relevant data: the own algebras and traces, state, family embeddings, encounters, and fixed detecting boundary. Such an isomorphism transports every expression in [2, Eq. (2.1)], including its amplitudes. Equality of the single number $c_S$ is far weaker; distinct spectra can share the same entropy. Equality of eigenvalues alone still does not fix a detector's matrix elements or an exterior coupling.

An imaging interaction can leave a fold core unchanged while imprinting its exterior configuration on a probe. Proposition 2.5 gives the strong-symmetry criterion: the encounter reduces to a probe unitary on the fold line. The resulting probe response is informative only if it differs between the compared configurations. If all compared embeddings and couplings induce the same $U_P$, the image contains no distinction between them. If the interaction is not strongly symmetric, leakage must enter the budget rather than being dismissed as harmless measurement.

The same operational test governs a threshold detector. A field amplitude, a transition weight, and a recorded event are different objects. A detector may require an available empty register cell, a compatible conserved-reading sector, and sufficient distinguishability on its fixed boundary. Those constraints can yield an explicit threshold in a constructed model. They do not derive a universal photoelectric relation from a finite cost ceiling. To identify such a relation one must obtain the incident frequency, detector work threshold, energy conversion and encounter probabilities in the same configuration.

Suppose one incident package supplies the entire conserved value $\varepsilon$. A free output requires a receiver reading $r\ge\varepsilon_*$ and a nonnegative remainder $w$. Conservation gives $0\le w=\varepsilon-r\le\varepsilon-\varepsilon_*$. Below threshold the free output is impossible, though bound absorption may occur. The upper bound has slope one. For a nonempty output support it is the supremum of $w$ precisely when accessible $r$ have infimum $\varepsilon_*$ at that input. Attainment requires access to $r=\varepsilon_*$. Conservation alone guarantees neither a transition above threshold nor a relation between $\varepsilon$ and the frequency in [2, Eq. (2.1)].

A common response generator gives passive stationary absorption and emission the same candidate poles. Distinct generators can also share a spectrum. The source and reader determine which poles appear and with what coefficients. A neutral carrier can have real, complex or pseudoreal representation data after a symmetry representation is specified; neutrality alone chooses none of them. Independent production and propagation matrices generically fail to align in an unconstrained finite parameter family, but a native model can tie both to the same state. Neither that generic matrix fact nor the ability to repeat a configuration arbitrarily many times derives flavour mixing, a neutrino detection rate, or three generations. Each comparison needs its actual production, propagation and receiving maps.

## 4. Stable particle types for a specified interaction family

Fix a family of encounters and assign a sector to each particle label. The label is stable if every state in its sector stays there under every admitted act at every extent.

### 4.1 What an encounter can preserve or change

A nonzero stable sector is elementary if it contains no smaller nonzero stable sector [4, Theorem 5.8]. Whether a state there splits into independent components on a given cut is a separate question [4, Theorem 4.1].

**The enlarged test.** For each binary distinction $g=g^*$ with $g^2=I$, test the sector projection $P$ under its native act. Also test $P\otimes I$ with a binary register under the native act of
$$
G=I\otimes|0\rangle\langle0|+g\otimes|1\rangle\langle1|.
$$
For any unit vector $\psi$ in the sector, prepare the register independently with $\Pr(1)=1/4$. The mean $m=(3+\langle\psi,g\psi\rangle)/4$ lies in $[1/2,1]$. If $m=1$, then $g\psi=\psi$. Otherwise the extent $\pi/\log[(1+m)/(1-m)]$ implements $G$ up to phase by [2, Lemma 1.26]. The escape probability is $\|(I-P)g\psi\|^2/4$. Thus stability forces $g$ to preserve the sector and, by self-adjointness, to commute with $P$. Conversely, commutation protects $P\otimes I$ at every extent. This gives the commutant test of [4, Theorem 5.8].

For $k\ge2$ take the adjacent constituent exchanges on $(\mathbb C^k)^{\otimes k}$ with these tests. The common negative space of the exchanges is the complete-fold line. Words with repeated letters have zero coefficient. All remaining coefficients follow from one by the permutation sign. The line is elementary. Each proper nonempty block of $j$ constituents has reduced rank $\binom{k}{j}>1$ by Proposition 1.9, so no bipartition is independent.

For $m$ folds with fixed cuts, the same tests within each block select a tensor product of $m$ lines. The sector is again a line, now with $m$ correlation components. Asking only for invariance under simultaneous determinant-one rotations gives a different answer. The binary singlet pairings $(12)(34)$ and $(13)(24)$ are both invariant and linearly independent. Only the second has nonzero amplitude on $0011$, and it fails the first pairing's protection test.

If the tests act trivially on a shell, every shell line over the fold carries the same sign representation. Shell transitions can change these elementary sectors while preserving the core. In Proposition 2.4 a one-site exchange instead changes the reading on the original core.

The construction works at every capacity $k$. On a fixed $k$-letter alphabet the antisymmetric sector of $k+1$ constituents vanishes. The stage and the permitted encounters determine which sectors occur.

**Admissible transitions.** A proposed transition needs compatible supports and a nonzero amplitude between them. Detecting it also requires a receiving test. Charge and parity constrain the supports.

[3, Theorem 5.3] gives the complementary restriction: a trace-preserving act on one tensor factor leaves a disjoint factor's unread marginal unchanged. A conditioned receiving state may differ, but conditioning is not an unread signal. An emission claim must therefore identify the actual encounter and receiving record; algebraic factor separation alone is not a spacetime localisation theorem.

**Proposition 4.1 (Selection by retained readings).** If $W$ commutes with a self-adjoint $Q=\sum_q qP_q$ in spectral form, then
$$
P_qWP_{q'}=0\quad(q\ne q').
$$
A unitary $W$ restricts to a unitary on each nonzero eigenspace $\operatorname{ran}P_q$. The amplitude between two orthogonal vectors in that eigenspace can still vanish. Independently, creating two occupations in the same binary cell is forbidden by Proposition 3.1. This capacity rule alone does not imply antisymmetric support.

*Proof.* Multiplication of $QW=WQ$ by $P_q,P_{q'}$ gives the selection rule. For unitary $W$, $(P_qWP_q)^*(P_qWP_q)=P_q$. Yet for subprojections $P_{\rm in},P_{\rm out}\le P_q$ with $P_{\rm out}P_{\rm in}=0$, taking $W=I$ gives $P_{\rm out}WP_{\rm in}=0$. The creation restriction follows from $(b_i^+)^2=0$. $\square$

### 4.2 Transferring a source into a pair

The words $100$ and $011$ below share the readings $Q=0$ and $L=2$. The identity gives zero amplitude between them. Each of the next two distinctions preserves both readings and generates a nonzero transition at suitable extents. Which encounter occurs is a separate question.

**Construction 4.2 (Correlated pair transfer).** On three binary factors $a,b,c$, set
$$
|s\rangle=|100\rangle,\quad |t\rangle=|011\rangle,\quad
P=|s\rangle\langle s|+|t\rangle\langle t|,
$$
$$
Z=|s\rangle\langle s|-|t\rangle\langle t|,\qquad
T=|t\rangle\langle s|+|s\rangle\langle t|,
$$
and define the two straddling source-transition distinctions
$$
g_\pm=(I-P)+\tfrac12Z\ \pm\tfrac{\sqrt3}{2}T,
\qquad g=g_+.
\tag{4.1}
$$
Both are self-adjoint unitaries of mean $1/2$ in $|s\rangle$. Their own weights are $3/4,1/4$ and their gap is $\log3$ [2, Lemma 1.26]. Up to a scalar phase the orbits are
$$
|\psi_\pm(t)\rangle=
\left(\cos\theta+\tfrac i2\sin\theta\right)|100\rangle
\ \pm\tfrac{i\sqrt3}{2}\sin\theta\,|011\rangle,
\quad\theta=\tfrac{t\log3}{2}.
\tag{4.2}
$$
Both preserve
$$
Q=n_b-n_c,\qquad L=2n_a+n_b+n_c,
$$
with values zero and two on the active support. The occupation probabilities satisfy
$$
u(t)=\tfrac34\sin^2\theta,\qquad
\langle n_a\rangle=1-u,\quad
\langle n_b\rangle=\langle n_c\rangle=u.
$$
The abelian occupation tests give $100,011$ with probabilities $1-u,u$. The joint law and each marginal have binary entropy $H_{\mathrm{bin}}(u)$, so the total correlation of this law is $2H_{\mathrm{bin}}(u)$. For the pure state (4.2) on the full three-cell algebra we obtain
$$
c_{abc}=3\log2,\quad
\sum_{i=a,b,c}c_i=3\log2-3H_{\mathrm{bin}}(u),\quad
C_{(a,b,c)}=3H_{\mathrm{bin}}(u).
\tag{4.3}
$$

*Verification.* On $P$, $Z^2=T^2=P$ and $ZT+TZ=0$, so $g_\pm^2=I$. The initial mean $1/2$ gives the unitary $\cos\theta\,I+i\sin\theta\,g_\pm$ up to phase by [2, Lemma 1.26]. Acting on $|s\rangle$ gives (4.2). The active vectors agree on $Q,L$ and the distinctions are diagonal elsewhere. Each cell density has eigenvalues $u,1-u$. The full state is pure, so [2, Theorem 1.23] gives (4.3). $\square$

An occupied final cell blocks the corresponding creation expression by Proposition 3.1's binary-register rule. For instance $b_b^+b_c^+b_a^-$ kills $|111\rangle$; that vector is also $g$-sharp, and its own distinction slope is zero. The source-transition distinctions $g_\pm$ are separate from the normalised constituent exchanges defining a fold. Tensoring (4.2) with a spectator $p_k$ preserves that specified core while the exterior transaction proceeds; this shell act does not prepare or certify its negative exchange support. The source, retained readings, allowed pair, register blocking, receiving response and correlation budget are thus represented together.

The conserved number $L$ is not reference cost. Pure occupied and unoccupied binary states both cost $\log2$, so subtracting occupation counts would give an incorrect cost ledger. The transfer probability never exceeds $3/4$; this orbit does not reach the pure $|011\rangle$ endpoint. Its periodic transfer therefore does not establish irreversible emission. Its parameter has the intrinsic normalisation of the chosen slope; a laboratory time requires the clock construction and its calibration.

### 4.3 Deriving signed readings from the allowed transitions

The quantities $Q$ and $L$ in Construction 4.2 can be recovered from its actual transitions. This reverses the order of a conservation argument: first determine what the encounter preserves, then ask which preserved reading has the desired symmetry.

Let a complete-fold core $F$ have shell $S$, and set $V\psi=\epsilon_k\otimes\psi$. If each realised $W_j$ strongly commutes with the core exchanges, Proposition 2.5 gives
$$
W_jV=VU_j,\qquad U_j=V^*W_jV\text{ unitary}.
$$
The core stays pure, with $c_{FS}=k\log k+c_S$ and $I(F:S)=0$. All shell readings retained by these transactions form $\{U_j:j\}'$. This algebra is derived from the actual encounters; it does not name one of its elements electric charge.

For the binary occupation register of Proposition 3.1, consider additive readings $Q_w=\sum_iw_in_i$, $w\in\mathbb R^d$. In its subset basis $|x\rangle$, $x\in\{0,1\}^d$, form a matrix $N$ whose rows are $x-y$ for every nonzero off-diagonal entry $\langle x|U_j|y\rangle$. Repeated rows can be omitted.

**Theorem 4.3 (Conserved additive readings).** The additive readings retained by every displayed transaction are exactly
$$
\{Q_w:w\in\ker N\}.
$$
If preservation is required for every parameter of specified slope acts, the same statement holds with rows taken from the nonzero off-diagonal entries of their slopes. The integer solutions form $\ker N\cap\mathbb Z^d$. A one-dimensional rational solution line has a primitive integer generator unique up to sign.

<!-- keep 8 lines -->

*Proof.* The occupation reading has eigenvalue $w\cdot x$, hence
$$
\langle x|[Q_w,U_j]|y\rangle
=[w\cdot(x-y)]\langle x|U_j|y\rangle.
$$
All commutators vanish exactly when $Nw=0$. For a slope $K_j$, differentiating commutation with $e^{itK_j}$ at zero proves necessity; exponentiation proves sufficiency. The rows are integral, so Gaussian elimination gives a rational basis of their null space. On a rational line, clearing denominators and dividing by the greatest common divisor gives the two primitive generators differing by sign. $\square$

The active transition of Construction 4.2 is $|100\rangle\leftrightarrow|011\rangle$, so the conserved space satisfies
$$
w_a=w_b+w_c.
$$
The actual receiver exchange $V_{bc}$ fixes both its distinction $g$ and the initial state. Its odd and even lines inside this conserved space are $\mathbb R(0,1,-1)$ and $\mathbb R(2,1,1)$. Their primitive readings are precisely
$$
Q=n_b-n_c,\qquad L=2n_a+n_b+n_c.
$$
Thus the signed pattern follows from the encounter and its receiver-exchange symmetry, without first assigning signed values to the complete fold. The integer convention is supplied by the existing occupation projections; it is not a derivation of a physical electric unit. The joint values satisfy $L-Q=2(n_a+n_c)$ and $L+Q=2(n_a+n_b)$, so $L\equiv Q\pmod2$. The two symmetry-line generators span the real conserved space, but not its whole integer lattice: $(L+Q)/2=n_a+n_b$ is also integral.

The shell states $|010\rangle$ and $|001\rangle$ have $(Q,L)=(+1,1)$ and $(-1,1)$. They are $g$-sharp and stationary under their own $\operatorname{alg}(g)$ intrinsic acts. Tensoring either with the same fold gives a protected composite with nonzero signed shell reading, zero common traceless additive core reading, and cost $k\log k+3\log2$. In the native pair orbit, source and paired-output basis alternatives instead both have $(Q,L)=(0,2)$; the two occupied receivers contribute opposite unit readings. In the displayed real frame, the antiunitary involution $J'=V_{bc}\circ\text{complex conjugation}$ fixes $g$, reverses $Q$, preserves $L$, and exchanges the charged alternatives. Its conjugate intrinsic orbit reverses the parameter. These are exact properties of this finite configuration, before a particle or physical charge-conjugation identification.

The encounter dependence remains testable. A distinction of the same form as (4.1), now mixing $|100\rangle$ with $|110\rangle$, is allowed and active at the same initial state; preserving its act adds the constraint $w_b=0$. The analogous mixing with $|101\rangle$ adds $w_c=0$. Including both alongside the original encounter leaves only $w=0$, although every act can preserve the spectator core. These alternative configurations show why core protection alone cannot select the signed reading. The actual encounter family must be determined before the conserved space can be calculated.

<!-- keep 15 lines -->

### 4.4 Stable sectors and the choice of conversions

Construction 4.2 couples $100$ and $011$. Allowing several destinations for each output separates a conserved charge from a full particle label and a stable type from a fixed location.

Take one binary source cell with occupation $a$, and $k\ge2$ groups of binary cells with capacities $d_j\ge1$. Write $n_{ji}$ for their occupations and $N_j=\sum_i n_{ji}$. A configuration is a binary word in these cells. Admit the following operations.

- Test each cell with its diagonal sign $I-2n$.
- Move a single occupation inside its group to any vacant place.
- Empty an occupied source and fill one vacancy in each group in the same step, or make the reverse change.

Each move specifies two words $s,t$ agreeing on unaffected cells. Include a binary distinction with block $\alpha Z+\sqrt{1-\alpha^2}X$ on their span and identity elsewhere, where $Z=|s\rangle\langle s|-|t\rangle\langle t|$, $X=|t\rangle\langle s|+|s\rangle\langle t|$ and $0<\alpha<1$. An edge alone gives no deterministic jump. Use the enlarged tests of §4.1 for the signs and edges.

**Theorem 4.4 (Elementary sectors and additive types).** The complete stable block label of this menu is the vector
$$
 R=(R_1,\ldots,R_k),\qquad R_j=a+N_j .
$$
For every realised $R$ the span of its words is elementary. Its dimension is
$$
 b(R)=\prod_{j=1}^k\binom{d_j}{R_j}
       +\prod_{j=1}^k\binom{d_j}{R_j-1},
$$
with zero for an inadmissible lower index. The number of blocks is $2\prod_j(d_j+1)-\prod_j d_j$. The additive conserved readings are exactly the linear combinations of the $R_j$. The indecomposable nonzero load vectors under addition of realised loads are the $k$ unit vectors.

*Proof.* The diagonal signs generate every individual word projection by multiplying the specified binary alternatives. Hence a commuting projection is diagonal. Its entries must agree across an edge since the off-diagonal element there is nonzero. Conversely a diagonal array constant on each connected component commutes with all the distinctions. This is the commutant test of [4, Theorem 5.8]. Equivalently the two word projections on the sides of a distinction extract a nonzero multiple of the corresponding matrix unit. Products along paths supply every matrix unit inside a component.

Each edge preserves $R$. With $a$ fixed, the counts are fixed, and moving an occupation from each surplus position to a deficit connects any two words with those counts. If both source values occur then $1\le R_j\le d_j$ for every $j$. With $a=1$ each group has a vacancy, so a conversion connects the two layers. The counts of words in those layers give $b(R)$. The two boxes of possible labels are $\prod_j\{0,\ldots,d_j\}$ and $\prod_j\{1,\ldots,d_j+1\}$. Subtract their intersection to count their union.

For an additive reading the moves within a group enforce a common weight $w_j$ there. A conversion makes the source weight $\sum_j w_j$. These equations are sufficient by Theorem 4.3 and give exactly $\sum_j w_jR_j$. Finally every unit vector is realised. In the first box any load of sum at least two can be split off one unit at a time. In the second box subtract a unit from a coordinate greater than one if one exists. The remainder stays in that box. The all-ones vector splits in the first box since $k\ge2$. No unit splits into two nonzero nonnegative integer vectors. $\square$

Splitting a load need not release the actual state. In the unit sector $e_j$ the source is empty and a single occupation can be at any of $d_j$ sites. Admitting both half-turn distinctions of [3, Proposition 4.3] on an edge permits exact transport without changing $R$ or connecting new sectors.

For the sector classification it suffices to enlarge just the sign tests. They force a stable projection to be diagonal. If an edge crosses that projection, the included word has mean $\pm\alpha$ and escapes with positive probability under the edge act alone.

For $k=2$ with one cell per group there are seven sectors on eight words. Only $R=(1,1)$ contains two words, $100,011$. Here $Q=R_1-R_2$ and $L=R_1+R_2$. Without the register tests, the ray of $(|100\rangle+i|011\rangle)/\sqrt2$ is stationary. Each sign and the real edge distinction have mean zero, so their native acts fix the ray. A sign matrix sends it to an orthogonal ray, giving escape probability $1/4$ in the enlarged test of §4.1.

For $k=3$ with one cell per group there are fifteen sectors on sixteen words. With equal first and second capacities, interchange of those groups gives the primitive odd reading $Q=R_1-R_2$. The first two units have opposite signs. The third unit, the vacuum and the convertible source all have $Q=0$. Their full load records distinguish them.

**Changing the menu.** In the three-group case let the first destination remain with a protected core, the second be an outgoing signed cell and the third an outgoing neutral cell. A neutral source on that core can change from $1000$ to $0111$. The retained composite now has reading $+1$, the detached signed cell has $-1$ and the last cell has zero. This gives the relational pattern of a charged remnant, an oppositely signed emission and a neutral emission used in the neutron comparison. The core's own sign sector is unchanged. Omitting the core gives the same shell equations for an unaccompanied carrier. The distinction between a neutral carrier and absence of a carrier is precisely the additional reading $R_3$ on the outgoing side.

A second channel tests how much of that description follows from conservation alone. On the same four cells also allow $100n\leftrightarrow011n$ for $n=0,1$. Subtracting its conservation equation from the three-output equation forces the last weight to vanish. The conserved additive space reduces to the span of $R_1,R_2$. Yet the last unit $0001$ and the vacuum $0000$ are still isolated, since neither has the source or the incoming pair. No additive reading now separates them. The two word projections do. This is a finite example of failed recovery in which even the complete additive record misses a stable distinction.

A different choice, allowing exchanges of positions inside a group, also explains why a count of sites need not count kinds. Removing all moves and conversions touching a chosen site makes its occupation separately stable. Restoring those moves can join formerly separate sectors. The elementary list is derived once the admissible encounters are given. A list of signed values alone cannot determine it.

## 5. Conversion, binding and reassembly

Inside a stable sector the state can still change. To resolve the difference, compare position counts, a phase measurement and the best possible return using the remaining controls.

### 5.1 A protected core with two shell continuations

**Construction 5.1 (Protection and conserved balances do not select a shell continuation).** Tensor the initial shell $|s\rangle$ of Construction 4.2 with a complete-fold core. The two native acts generated by $g_+$ and $g_-$ preserve that core and the additive readings $Q,L$. They have the same own weights, slope spectrum, extent, occupation probabilities, marginal costs and correlation cost. Nevertheless one fixed boundary distinguishes their continuations.

*Verification.* The common orbit and ledger are (4.2)–(4.3). Both acts are identity on the core, so they strongly commute with all core exchanges. Keep the same reader in both alternatives:
$$
B=i(|t\rangle\langle s|-|s\rangle\langle t|),\qquad
h=(I-P)+B,\qquad E=\frac{I+h}{2}.
$$
The operator $h$ is an involution. Its abelian family is its own density boundary at the common reference state. The cross term of (4.2) gives
$$
\langle h\rangle_\pm=\pm\sqrt3\sin\theta\cos\theta.
$$
At the same positive extent $t_0=\pi/(2\log3)$, both occupation probabilities equal $3/8$, while the two $E$-probabilities are
$$
\frac{2+\sqrt3}{4},\qquad\frac{2-\sqrt3}{4}.
$$
Thus the fixed-boundary reading differs despite identical protection and balances. $\square$

Both continuations are native and active. Requiring activity, the same act cost and intrinsic gap, additive conservation and exact core protection therefore does not select the shell's recorded phase. Strong commutation guarantees retention of the sector, while every exterior-family act remains permitted within that class. The existence of coherent core exchanges does not itself restrict the full finite stage to strongly commuting acts.

### 5.2 Phase readings and the need for a support test

The two continuations in Construction 5.1 belong to a continuous class. Keeping its fixed receiving boundary while including that whole class gives a sharp bound and identifies which source records justify it. Use $P,Z,T$ from Construction 4.2 and $B$ from Construction 5.1, and put
$$
g_\phi=(I-P)+\tfrac12 Z+\tfrac{\sqrt3}{2}
(\cos\phi\,T+\sin\phi\,B),\qquad \phi\in\mathbb R.
$$
The old $g_+$ and $g_-$ are $g_0$ and $g_\pi$.

**Proposition 5.2 (Complete phase range and support certificate).** At the initial $|s\rangle=|100\rangle$, every $g_\phi$ has the same own weights and logarithmic gap as Construction 4.2. With $\theta=t\log3/2$, its native orbit is, up to scalar phase,
$$
|\psi_\phi(t)\rangle=
\left(\cos\theta+\tfrac i2\sin\theta\right)|s\rangle
+\tfrac{i\sqrt3}{2}e^{i\phi}\sin\theta\,|t\rangle.
$$
All these acts preserve $P,Q,L$ and have the same occupation probability $u=3\sin^2\theta/4$ and ledger (4.3). For the same phase event $E=(I+h)/2$ used in Construction 5.1, their exact probability range at fixed extent is
$$
\frac12-\sqrt{u(1-u)}\ \le p_E\le
\frac12+\sqrt{u(1-u)}.
$$

More generally, for any density $\sigma=P\sigma P$, set
$u=\operatorname{tr}(\sigma|t\rangle\langle t|)$,
$x=\operatorname{tr}(\sigma T)$, and $y=\operatorname{tr}(\sigma B)$. Then
$$
x^2+y^2\le4u(1-u),\qquad
p_E=\tfrac12(1+y),\qquad
C_{(a,b,c)}=3H_{\mathrm{bin}}(u)-H(\sigma).
$$
The first inequality is equality exactly for pure supported states. The joint occupation law has only outcomes $100,011$, with probabilities $1-u,u$, and the displayed probability interval remains sharp over this class.

The support itself has an exact record certificate. The joint spectral projection for $(Q,L)=(0,2)$ is $P$. With
$$
A=Q^2+(L-2I)^2,
$$
one has
$$
2(I-P)\le A\le4(I-P),\qquad
1-\operatorname{tr}(\sigma P)
\le\tfrac12\operatorname{tr}(\sigma A).
$$
Thus $\operatorname{tr}(\sigma A)=0$ is equivalent to $\sigma=P\sigma P$.

*Proof.* Rotating the transverse component of $g_+$ leaves its initial expectation and own weights unchanged. [2, Lemma 1.26] gives the orbit, while its support and the common $Q,L$ values give preservation as in Construction 4.2. On the occupied plane, this is the $r=1,m=1/2$ case of [2, Theorem 5.8], with $u=(1-\zeta)/2$ and transverse radius $2\sqrt{u(1-u)}$. That result gives the complete event interval and its attainment for this specified phase class.

<!-- keep 5 lines -->

On $P$, the general density is
$$
\begin{pmatrix}
1-u&(x-iy)/2\\
(x+iy)/2&u
\end{pmatrix}.
$$
Its nonnegative determinant gives the inequality; determinant zero is precisely rank one. Partial traces give the occupation law and one-cell entropy $H_{\mathrm{bin}}(u)$, so [2, Theorem 1.23] gives the correlation formula. Pure matrices with $x=0$ and $y=\pm2\sqrt{u(1-u)}$ attain the interval endpoints. Finally, the occupation basis gives eigenvalue zero for $A$ on $100,011$, and eigenvalues two or four on all other vectors. The operator inequalities follow, and [2, Lemma 1.4] gives the zero-expectation support conclusion. $\square$

The full family matters even where the two original signs agree. At $\theta=\pi/2$, both $\phi=0,\pi$ give $p_E=1/2$, whereas $\phi=\pm\pi/2$ give $1/2\pm\sqrt3/4$. Nor do the occupation records certify purity: the mixture $(1-u)|s\rangle\langle s|+u|t\rangle\langle t|$ has the same occupation law, but correlation cost $2H_{\mathrm{bin}}(u)$ rather than the pure state's $3H_{\mathrm{bin}}(u)$.

The sharp support certificate cannot be replaced by the means of $Q,L$, or even by all one-cell marginals. Let
$$
|\chi\rangle=\sqrt{\tfrac16}|s\rangle+i\sqrt{\tfrac56}|t\rangle,
\qquad
\eta=\tfrac13\bigl(|111\rangle\langle111|
+|010\rangle\langle010|+|001\rangle\langle001|\bigr).
$$
The state $(|\chi\rangle\langle\chi|+\eta)/2$ has the same one-cell marginals as a supported state at $u=3/4$, but its event probability is $3/4+\sqrt5/12>1/2+\sqrt3/4$. Here $E$ equals the identity on $P^\perp$. The support bound therefore needs its stated joint or second-moment record information; an exact probability law is also stronger information than a finite transcript.

Use [3, Proposition 4.2] to record $E$, or [3, Proposition 4.3] for a fixed implementation with an extra ready flag. The unread phase record sends $\sigma$ to $(\sigma+h\sigma h)/2$. The involution $h$ acts as $B$ on $P$ and as the identity on $P^\perp$. It exchanges the two populations on $P$, preserves $y$ and reverses $x$. Averaging therefore removes $x$ and leaves $y$ unchanged. The output probability of $011$ is $\operatorname{tr}(P\sigma)/2$, giving $1/4$ for the preceding mixture and $u'=1/2$ for an input supported on $P$. Recording $n_b$ preserves the populations and removes their coherence. Proposition 5.2 compares tests on the same input. Sequential tests must account for the first disturbance. Both recordings leave the core factorised and reveal neither its size nor a physical species.

### 5.3 Binding and reassembly at equal output counts

The load calculation in Theorem 4.4 identifies which words can communicate. It leaves open whether the outgoing parts form independent organisations, and whether a particular reverse encounter can reassemble the source. We can solve both questions on the same stage.

Take $k=3$ and capacities $(2,2,1)$. Use the block $R=(1,1,1)$ of dimension five. Write $s$ for the occupied source with all outputs empty. The other four words $t_{ij}$ have empty source, one occupied site $i$ in the positive group, one $j$ in the negative group and the neutral cell occupied. In the notation $i,j\in\{0,1\}$ the indices are *site labels*. Neither label denotes an empty group. As in the stable-interior calculation we may retain a pure complete fold as a spectator.

**Construction 5.3 (Equal output counts with different binding).** Fix $|z|=1$ and prepare the outgoing direction
$$
 B_z=\tfrac12(t_{00}+t_{01}+t_{10}+z t_{11}).
$$
Admit the [3, Proposition 4.3] distinctions for $s,B_z$, extended by identity on their orthogonal complement. Their two native acts carry $s$ to $B_z$ up to phase. They preserve every $R_j$ and leave the stable blocks of Theorem 4.4 unchanged. The four position probabilities are all $1/4$. The two occupied signed groups have mutual information
$$
 I_z=2H_{\mathrm{bin}}\left(\frac{1+|1+z|/2}{2}\right).
$$
In particular $z=1$ releases two independent signed groups and $z=-1$ binds them with $I_z=2\log2$. The word probabilities, the core test and the load vector agree in both cases.

*Verification.* Each of the two distinctions acts inside the one block. The algebra of Theorem 4.4 already contains every matrix unit there. In the basis $s,B_z$ the first half-turn leaves components $(1,1)/\sqrt2$ up to phase and the second gives $(0,1)$. The mean before each turn is $1/\sqrt2$, so the common extent in [3, Proposition 4.3] is the actual native extent. The final source and neutral factors are fixed. The remaining pure vector has coefficient matrix
$$
 H_z=\tfrac12\begin{pmatrix}1&1\\1&z\end{pmatrix}.
$$
The reduced density $H_zH_z^*$ has diagonal entries $1/2$ and off-diagonal magnitude $|1+z|/4$. Its two eigenvalues give the formula. Equivalently $\det H_z=(z-1)/4$ detects exactly the product case. $\square$

The two groups each use two binary cells. Their full group capacities remain four, including states outside the displayed sector. Relative to $z=1$, the preparation with $z=-1$ reduces each group cost by $\log2$ and raises correlation by $2\log2$. This is [2, Theorem 1.23] without changing the reference during the calculation. The binding criterion here is failure of independence on this cut. Site proximity, permanence and the amount of work required by a constrained release are separate questions, which require a choice of geometry, a retention test and a resource account respectively. For closed evolution, [4, Theorem 7.1] gives the spectral obstruction and [4, Proposition 7.2] quantifies the residual correlation for a qubit pair. With an environment the answer depends on which marginals must be preserved, as in §2.4.

A reader can resolve the phase by testing $|t_{00}\rangle\langle t_{11}|$ together with its adjoint through their Hermitian real and imaginary parts. Replacing $z$ by $\overline z$ reverses the imaginary reading while retaining every count and $I_z$. The permitted conjugate preparations therefore exhibit a choice of orientation. The count and binding tests do not select a handedness.

**Proposition 5.4 (Reassembly and loss of phase information).** A known intact $B_z$ can be returned to $s$ with certainty. It can then be sent to $B_1$, releasing the correlation between the two signed groups. If the four positions have first been perfectly copied to orthogonal records outside all later acts, the largest possible return probability to $s$ on the five-dimensional block is $1/4$. It is attained with two native acts. If the records are retained and their writing can be reversed, unit return is again possible.

*Proof.* On the intact output use the two distinctions of Construction 5.3 in the opposite order. Each mean is preserved by its own act, so each reverse half-turn again has the correct gap. The two half-turns on either side of the intermediate source thus implement the claimed change of binding.

Writing the positions and restricting to the block gives
$$
 \rho_{\mathrm{out}}=\tfrac14\sum_{i,j}|t_{ij}\rangle\langle t_{ij}|.
$$
Every sequence of native acts confined to the block conjugates this particular input by a unitary, even if its slopes are recomputed. Its largest eigenvalue is $1/4$, giving the upper bound for a rank-one test. For attainment use the two distinctions of [3, Proposition 4.3] from $t_{00}$ to $s$, now with their extents recalculated. The three other positions are fixed. With $a=1/\sqrt2$ the actual first mean is $b=(3+a)/4$. For $-1<m<1$ the signed gap at mean $m$ is $\Delta(m)=\log[(1+m)/(1-m)]$. An extent $\pi/\Delta(b)$ gives the required half-turn on the selected component. On that component the next mean is again $a$, hence the full next mean is $b$. The second such act returns precisely the selected quarter. If the recording factors are accessible, reversing the [3, Proposition 4.3] copy on its image restores the intact vector before reassembly. $\square$

This change in the return probability is produced by an actual record with a specified future boundary. Simply failing to consult an existing table of position probabilities does not dephase a vector. Construction 2.6 likewise distinguishes changing the description from transferring correlations to another participant.

![The mutual information rises from zero to twice the logarithm of two and returns to zero. Recording the four positions changes the best return probability from one to a quarter.](figures/binding.png)

*Figure VII.2. All four counts stay at $1/4$ as the phase varies in Construction 5.3. The bars show the best return to the source on the five-dimensional block in Proposition 5.4. A known intact output allows certainty at every phase. The second bar assumes the position records are inaccessible.*

### 5.4 When does symmetry require a third output?

The conversion in Theorem 4.4 specifies its number of output groups. The discussion of Proposition 3.5 gave a dimension count for an extra symmetry of a carried distinction. We now realise every direction allowed by that count and calculate which recipient can recover the original reading.

**Proposition 5.5 (Transport of a binary distinction in a conversion).** Enrich the occupied source and each occupied output with an internal copy of $E=\mathbb C^2$. On the selected input and output words require every acting distinction to commute with $U\oplus U^{\otimes k}$ for all $U\in SU(2)$. Take the stage to be the direct sum of those two spaces, with no other carriers. For two outputs every such act preserves the source sector. For three, write
$$
 \epsilon=(|01\rangle-|10\rangle)/\sqrt2,\qquad
 A\xi=\epsilon\otimes\xi,\qquad B\xi=\xi\otimes\epsilon .
$$
Every nonzero equivariant map from source to output is a linear combination of $A,B$. For $(c,d)\ne(0,0)$ set
$$
 N=|c|^2+|d|^2-\operatorname{Re}(\bar c d),\qquad
 T=(cA+dB)/\sqrt N .
$$
There are two native acts satisfying the symmetry which together carry every source state $\rho$ to $T\rho T^*$. The three individual outputs are
$$
 \rho_j=f_j\rho+(1-f_j)I/2,\qquad
 (f_1,f_2,f_3)=
 \left(1-\frac{|c|^2}{N},\frac{\operatorname{Re}(\bar c d)}{N},
                 1-\frac{|d|^2}{N}\right).
$$
In particular the three coefficients sum to one. They need not all be positive.

*Proof.* The central element $-I$ acts with opposite signs on the two summands for even $k$, forcing the off-diagonal blocks to vanish. For three outputs, diagonal rotations require the image of $|0\rangle$ to lie on the three words with exactly one $1$. The sum of the three coefficients is zero. Indeed the matrix element from $|0\rangle$ to $|000\rangle$ vanishes by the same weight test. Apply a common rotation taking $|0\rangle$ to $(|0\rangle+|1\rangle)/\sqrt2$. The rotated matrix element vanishes, and $|000\rangle$ also has zero overlap with the image of $|1\rangle$ before rotation. Expanding the rotated bra gives the stated sum. Another rotation takes $|0\rangle$ to $|1\rangle$, so the first image determines the map. The two independent maps $A,B$ attain the upper bound because $(U\otimes U)\epsilon=\epsilon$.

We have $A^*B=-I/2$ by contraction and $A^*A=B^*B=I$. Thus $N>0$ and $T$ is an isometry. Use [3, Proposition 4.3] with the input inclusion and the output inclusion composed with $T$. Both ranges are invariant and the map between them intertwines the actions. Hence each of the two distinctions commutes with the whole representation. For the input $|0\rangle$ the output is
$$
 \frac{d|001\rangle+(c-d)|010\rangle-c|100\rangle}{\sqrt{2N}} .
$$
Every single-site density is diagonal. Computing the three differences of probabilities gives the displayed $f_j$. Covariance transports these formulas to every pure input and linearity of the realised isometry gives the mixed case. $\square$

If $d=0$ the last site carries the original state exactly and the first two form a complete binary fold. If $c=0$ the location of both records changes. At $c=1,d=-1$ the middle reading is reversed and reduced to one third. For $c=1,d=\pm i$ all three single-site laws agree between the choices for every input. For the displayed input the imaginary coherence between $001$ and $100$ has opposite signs. A joint test distinguishes the two.

The hypothesis on each encounter matters. Removing it admits the two-output Construction 4.2. Keeping it permits the identity and does not force emission. Among two and three outputs it selects the first available nonzero conversion space, then leaves a measurable freedom in how the record is distributed. The surviving fold can be in the products themselves, unlike the spectator in Construction 5.3.

## 6. Emission, return and survival

A conversion can be followed by a return if the same partners are still available. A first-exit record can survive that return. We calculate the two probabilities on the actual protocols.

### 6.1 A common record law for different phases

Population recording also permits a stronger positive result: different native phase continuations can have the same complete finite record law. Represent $N$ binary memories, all independently ready in $|0\rangle$, beside the source $|s\rangle$ and complete two-fold core. In round $j$, first apply $g_{\phi_j}$ on the shell for a shared specified extent $t_j$; then use [3, Proposition 4.2] with $E=n_b$ to write its population into fresh memory $j$. Earlier memories are retained and untouched. Every slope is recomputed from the unread complete represented state, including those memories. The final reader is their fixed joint abelian bit boundary.

<!-- keep 8 lines -->

**Theorem 6.1 (Phase-independent complete record law).** Set $u_0=0$, and define
$$
\mu_j=\tfrac12(1-2u_{j-1}),\qquad
\kappa_j=\log\frac{1+\mu_j}{1-\mu_j},\qquad
\alpha_j=\tfrac34\sin^2(t_j\kappa_j/2),
$$
$$
u_j=\alpha_j+(1-2\alpha_j)u_{j-1}.
$$
For every phase vector $(\phi_1,\ldots,\phi_N)$, the complete record string $z=(z_1,\ldots,z_N)$ has probability
$$
\Pr(z)=\prod_{j=1}^N
\begin{cases}
1-\alpha_j,&z_j=z_{j-1},\\
\alpha_j,&z_j\ne z_{j-1},
\end{cases}
\qquad z_0=0.
$$
Here $\kappa_j$ is the signed logarithmic gap: it is negative when $u_{j-1}>1/2$, while the transition probability is unchanged by its sign. The law includes strings of probability zero. Immediately after round $j$, the unread shell density is $(1-u_j)|s\rangle\langle s|+u_j|t\rangle\langle t|$. Both this signed gap and the native recording extents are independent of the phase vector; the complete joint state need not be.

*Proof.* After each population write, every old memory string is accompanied by the source basis vector $s$ or $t$ indicated by its last bit. Distinct strings occupy orthogonal memory vectors. This holds initially for the empty string and $s$. Their unread shell marginal is therefore diagonal, giving the next distinction expectation $\mu_j=(1-2u_{j-1})/2$, independent of $\phi_j$. By [2, Lemma 1.26] its signed logarithmic gap is $\kappa_j$; the squared off-diagonal entries of the source unitary are both $\alpha_j$, and the squared diagonal entries are $1-\alpha_j$.

[3, Proposition 4.2] applies with all old memories as the possibly correlated bystander. The write appends the resulting source basis label to the old string. Since the old memories are untouched, different prefixes cannot interfere in the final bit probabilities. Each extended string thus acquires exactly its parent's weight times the stated transition probability. Induction proves the product law, without conditioning on a zero-probability prefix. Summing the weights ending in one gives
$u_j=(1-u_{j-1})\alpha_j+u_{j-1}(1-\alpha_j)$, completing the marginal induction. The next recording probability is $u_j$, so the displayed recursion also supplies the common recording extents of [3, Proposition 4.2] without resolving the phases. $\square$

The distinction between unread and conditional states is essential here. If $u_{j-1}=1/2$, the own gap is zero, so $\alpha_j=0$: each later memory copies the existing label. A first act with $\sin^2\theta=2/3$ reaches this case, giving two equally weighted constant record strings thereafter. Recomputing instead from the source state conditioned on each earlier bit would give means $\pm1/2$ and generally predict flips. That is a different native process. Removing the population writes likewise changes the result: starting at $s$, two unrecorded $g_0$ acts of extent $\pi/\log3$ return to $s$; replacing the second by $g_\pi$ leaves the first output unchanged, since that output is $g_\pi$-sharp. The final receiving probabilities are then zero and $3/4$.

Every represented memory initially contributes $\log2$. With the two-fold core, the complete pure stage has cost $(5+N)\log2$, preserved through every intermediate native act; [2, Theorem 1.23] and [3, Proposition 4.2] account for its changing marginal and correlation terms. Old histories remain part of the state when the next slope is computed. Neither their coherent retention nor the exact record law identifies a unique individual outcome.

Replacing each write by [3, Proposition 4.3] gives exactly the same endpoint isometry and complete record law, with fixed recording extents independent of $u_j$. One represented pure flag can alternate its known orientation across all rounds; it is independent at each round boundary. This implementation has complete stage cost $(6+N)\log2$. The extra flag removes the recorder's dependence on an unknown probability, while the shell encounter extents, projection, ready resources and execution order remain specified.

This is a finite instance of continuation agreement on a stated receiving boundary. It needs no probability measure or selection rule for the unresolved phases. The shared extents, recording order, ready memories and unread-state prescription remain conditions of the construction, rather than consequences of core protection. The record law therefore resolves a particular prediction task without designating the microscopic continuation. Its preserved $Q,L$, source transfers and complete cost account still require independent operational identifications before they can be called electric charge, physical emission, energy or a calibrated lifetime.

For direct connection to Theorem 6.1, the memory-control separation of [3, Construction 6.5] also occurs in its three-cell shell without changing its conserved shell labels. At the balanced recorded state $a|s,0\rangle+b|t,1\rangle$, $|a|^2=|b|^2=1/2$, the shell-only $g_\phi$ has mean zero, whereas $g_\phi\otimes Z_M$ has mean $1/2$. At extent $2\arcsin\sqrt{2/3}/\log3$, the latter gives all four successive record strings weight $1/4$, while the former gives only equal successive bits. The memory-controlled family still commutes with the old memory bit and the displayed shell charge/sector labels. This embeds the class-enlargement boundary directly in the native transfer example.

### 6.2 First exit at fixed shell extent

**Theorem 6.2 (Recorded first exit under fixed native shell extents).** For every finite $N$, use the Theorem 6.1 construction with $N$ ready binary records, retaining every record, and with the same shell extent $0<t\leq1$ in every round. Let $u_n$ be its unconditional shell transfer weight, $x_n=1-2u_n$, and let
$$
\alpha_j=\frac34\sin^2\!\left(t\operatorname{atanh}\frac{x_{j-1}}2\right),
\qquad x_0=1,\qquad
x_j=(1-2\alpha_j)x_{j-1}.
$$
Write $S_n$ for the probability that the first $n$ retained bits all equal zero. Then
$$
S_0=1,\qquad S_n=\prod_{j=1}^n(1-\alpha_j),
$$
$$
f_j:=\Pr(\text{first recorded 1 is at }j)=S_{j-1}\alpha_j,
\qquad \sum_{j=1}^{N}f_j+S_N=1.
$$
These are finite joint-record probabilities. In particular, $\alpha_j$ is the conditional first-exit hazard at round $j$, whereas $u_j=(1-x_j)/2$ is its unconditional current shell weight.

Put
$$
h=\operatorname{atanh}(1/2)=\frac{\log3}{2},\qquad
c_- =\frac{3t^2}{16}\left(\frac{\sin h}{h}\right)^2,
\qquad c_+=\frac{3t^2h^2}{4}<\frac12,
$$
$$
A=4c_-,\qquad
B=4c_+\frac{1-c_+}{(1-2c_+)^2},\qquad
R=\exp\!\left(\frac{c_+^2(1+1/A)}{2(1-2c_+)}\right).
$$
For every $0\leq n\leq N$,
$$
\frac1{\sqrt{1+Bn}}\leq x_n\leq\frac1{\sqrt{1+An}},
\qquad
\frac1{(1+Bn)^{1/4}}\leq S_n
\leq\min\left\{1,\frac{R}{(1+An)^{1/4}}\right\}.
$$
The exact finite correction identity is
$$
\frac{S_n^2}{x_n}
=\prod_{j=1}^n\frac{(1-\alpha_j)^2}{1-2\alpha_j}
=\prod_{j=1}^n\left(1+\frac{\alpha_j^2}{1-2\alpha_j}\right).
$$

*Proof.* Theorem 6.1 gives the recursion and the complete bit law. Its zero-prefix event has probability $S_{j-1}>0$, and its next-bit conditional probability is $\alpha_j$, proving the first-exit assertions by telescoping.

For $0<x\leq1$, convexity and the tangent bound for $\operatorname{atanh}$ give
$x/2\leq\operatorname{atanh}(x/2)\leq hx$. Since $0<t\leq1$, the sine argument lies in $(0,h]$, where
$(\sin h/h)\theta\leq\sin\theta\leq\theta$. Consequently
$$
c_-x^2\leq a(x):=\tfrac34\sin^2(t\operatorname{atanh}(x/2))\leq c_+x^2.
$$
Here $h=\int_0^{1/2}(1-r^2)^{-1}\,dr<(1/2)(4/3)=2/3$, so $c_+<1/3<1/2$. Induction keeps $0<x_j\leq1$ and $0<\alpha_j<1/2$. With $y_j=x_j^{-2}$,
$$
y_j-y_{j-1}
=4\frac{\alpha_j}{x_{j-1}^2}
\frac{1-\alpha_j}{(1-2\alpha_j)^2}.
$$
The last factor increases from one on $[0,1/2)$, so the increment lies in $[A,B]$. Summing proves the bounds for $x_n$.

The correction identity follows by dividing the two finite products. It implies $S_n\geq\sqrt{x_n}$. Also
$$
\alpha_j\leq\frac{c_+}{1+A(j-1)},\qquad
\sum_{j=1}^{n}\alpha_j^2
\leq c_+^2(1+1/A).
$$
Apply $\log(1+z)\leq z$ to the correction product, using $1-2\alpha_j\geq1-2c_+$. This gives $1\leq S_n/\sqrt{x_n}\leq R$, hence the displayed bounds for $S_n$. $\square$

**Finite censored exit index.** With the same censoring rule as for an existing joint record in Volume IV [3, §6.2], let $T_N$ equal the first recorded-one index if that occurs within $N$ rounds, and equal $N+1$ otherwise. Then
$$
\mathbb E T_N=\sum_{n=0}^{N}S_n,
$$
and the preceding finite estimates imply
$$
\frac{4}{3B}\bigl[(1+B(N+1))^{3/4}-1\bigr]
\leq\mathbb E T_N
\leq R\left[1+\frac{4}{3A}\bigl((1+AN)^{3/4}-1\bigr)\right].
$$
Thus arbitrarily long finite protocols already exhibit a growing censored mean; no infinite physical stage is assumed.

**Theorem 6.3 (Survival and censored mean at fixed shell extent).** In Theorem 6.2 the recurrence is compatible under restriction to shorter prefixes. It defines a sequence as the finite horizon $N$ varies. For that sequence, at fixed $0<t\leq1$,
$$
x_n\sim\frac{2}{\sqrt3\,t\sqrt n},\qquad
\alpha_n\sim\frac1{4n},\qquad
S_n\sim C_t n^{-1/4}
$$
for an actual finite positive constant $C_t$, and
$$
\mathbb E T_N\sim\frac{4C_t}{3}N^{3/4}.
$$

*Proof of the constants and of existence of $C_t$.* The finite bounds give $x_n\to0$, while
$$
a(x)=\frac{3t^2}{16}x^2+O(x^4).
$$
The exact increment formula therefore gives $y_j-y_{j-1}\to3t^2/4$. Cesàro averaging yields $y_n/n\to3t^2/4$, proving the first two asymptotics. The nondecreasing correction products converge to
$$
L_t:=\prod_{j\geq1}\left(1+\frac{\alpha_j^2}{1-2\alpha_j}\right)
\in[1,R^2],
$$
because their logarithms are bounded by the summable square estimate. Consequently
$$
C_t=\sqrt{L_t}\left(\frac4{3t^2}\right)^{1/4}>0.
$$
Summation of $S_n\sim C_tn^{-1/4}$ proves the censored-mean asymptotic. $\square$

The unconditional transfer weight tends to $1/2$ while the zero-prefix survival tends to zero, explicitly separating a current-sector reading from a retained first-exit record.

**Dependence on the sequence of extents.** Keep the Theorem 6.1 unread updates and exact record writes, but take a prescribed outcome-independent sequence $0\le t_j\le1$ of shell extents. Write $D_n=\sum_{j=1}^n t_j^2$. The bounds for $\alpha_j$ above hold with the constants at $t=1$ multiplied by $t_j^2$. Hence the increments of $y_j=x_j^{-2}$ are between fixed positive multiples of $t_j^2$. If $D_n$ stays bounded then $x_n$ stays positive and so does $S_n\ge\sqrt{x_n}$. Otherwise $x_n\to0$ and the uniform expansion
$$
 y_j-y_{j-1}=\tfrac34 t_j^2+O(t_j^2x_{j-1}^2)
$$
gives $y_n/D_n\to3/4$ by weighted averaging. Also $\sum_j\alpha_j^2<\infty$, since it is bounded by a constant times $\sum_j t_j^2/(1+D_{j-1})^2$, which converges by telescoping the reciprocal of $1+D_j$ and using $t_j^2\le1$. The correction product has a finite positive limit. Thus $x_n\sim2/\sqrt{3D_n}$ and $S_n\sim C D_n^{-1/4}$ for a finite positive schedule-dependent $C$. For example, $t_j=1/j$ has finite $\sum_j t_j^2$ and divergent $\sum_j t_j$. Its limiting survival is positive.

The uniform recorder of [3, Proposition 4.3] uses one reusable flag and $N$ retained memory cells. The pure stage costs $(6+N)\log2$. Each write uses two acts of extent $\tau_R=\pi/\log(3+2\sqrt2)$. The total extent $Q_n=\sum_{j=1}^n t_j+2n\tau_R$ therefore diverges even for schedules with positive limiting survival.

For the fixed shell extent $t_j=t$ of Theorem 6.3, $Q_n=n(t+2\tau_R)$ and $S_n\sim C_t(t+2\tau_R)^{1/4}Q_n^{-1/4}$. Each protocol has finite resources. Identifying this extent with physical time or the first recorded exit with irreversible decay requires further assumptions.

### 6.3 Constant hazard and accumulated extent

**Proposition 6.4 (Constant hazard and accumulated shell extent).** In the family of Theorem 6.1 a constant positive hazard below one half can be sustained for every finite horizon. The shortest positive extents grow geometrically. Measured against their cumulative sum, survival has a power law.

For any fixed $0<a<1/2$, put $b=1-2a$ and $\theta_a=\arcsin\sqrt{4a/3}$. In the same Theorem 6.1 shell family, choose the principal positive extents
$$
t_j=\frac{\theta_a}{\operatorname{atanh}(b^{j-1}/2)}.
$$
Then, exactly at every finite horizon,
$$
\alpha_j=a,\qquad x_j=b^j,\qquad S_j=(1-a)^j.
$$
*Proof.* At a constant hazard $a$, the remaining contrast after $j-1$ updates is $b^{j-1}$. The hazard equation fixes the squared sine of the next angle to $4a/3$. Its least positive solution is $\theta_a$.

The resulting principal extents satisfy
$$
\frac{\theta_a}{h}\,b^{-(j-1)}\leq t_j\leq
2\theta_a b^{-(j-1)}.
$$
Any positive-extent realisation of the same hazard in this family is at least as long as the principal one, so a uniformly bounded pulse extent cannot sustain this constant hazard indefinitely. The ratio of successive principal extents tends to $1/b$.

Let $E_n=\sum_{j=1}^n t_j$ denote cumulative shell extent and define
$$
D_- =\frac{\theta_a}{h}\frac{b}{1-b},\qquad
D_+ =2\theta_a\frac{b}{1-b},\qquad
\beta=-\frac{\log(1-a)}{\log(1/b)}>0.
$$
Then the exact finite bounds are
$$
D_-(b^{-n}-1)\leq E_n\leq D_+(b^{-n}-1),
$$
$$
(1+E_n/D_-)^{-\beta}\leq S_n\leq
(1+E_n/D_+)^{-\beta}.
$$
For the sequence of finite protocols, expansion of $1/\operatorname{atanh}(x/2)=2/x-x/6+O(x^3)$ gives
$$
E_n=D_+b^{-n}+O(1),\qquad
S_n\sim D_+^{\beta}E_n^{-\beta}.
$$
Adding the [3, Proposition 4.3] recorder extent $2\tau_R n$ does not change this last exponent, since the shell extent grows geometrically. Geometric survival in round count is therefore polynomial in cumulative native extent in this particular constant-hazard construction. A selected relation to a laboratory clock remains a further identification problem. $\square$

### 6.4 Fresh receivers and the comparison of survival laws

The preceding shell repeatedly meets the same alternative, and a written exit can be followed by a return. Can a fixed native extent give a constant probability of emission at each surviving step if each outgoing group leaves the acting cut? To answer, one must also fix what the distinction does when the source is already empty. Those branches still contribute to its slope.

**Theorem 6.5 (Survival with fresh receivers).** Fix any finite number of rounds. Use a binary source initially occupied, a fresh empty set of output groups at each round and a fresh independent binary register with $Z$ mean $\alpha$, where $0<\alpha<1$. Denote by $s$ the occupied source with these outputs empty, by $B$ any fixed unit vector with empty source and one occupation in each group, and by $v$ the empty source with these outputs empty. On the source, current groups and register choose a single distinction with blocks
$$
 \begin{array}{cl}
 \operatorname{span}\{s,B\} &: (\alpha Z_{sB}+\sqrt{1-\alpha^2}X_{sB})\otimes I,\\
 \mathbb C v &: I\otimes Z,\\
 \text{remaining space} &: I .
 \end{array}
$$
Use $Z_{sB},X_{sB}$ as in Theorem 4.4. Leave all old outputs and registers untouched. For a common extent $t>0$ put
$$
 \Delta(\alpha)=\log\frac{1+\alpha}{1-\alpha},\qquad
 p=(1-\alpha^2)\sin^2(t\Delta(\alpha)/2).
$$
The source remains occupied with probability $(1-p)^n$, equal to the probability that all outputs are empty. For $p>0$ survival is exponential in contact extent $nt$ with rate $-\log(1-p)/t$. The probability of a unique emission at round $j\le n$ is $(1-p)^{j-1}p$. When $p>0$, conditioning on this event gives the groups at round $j$ the state $B$ with the empty source factor removed. For $p=0$ survival is certain and no conditional emission state is defined.

*Proof.* All three blocks are self-adjoint involutions. They commute with the global loads $a+\sum_{l=1}^n N_{jl}$ when the sum includes all the allocated rounds, acted upon or still empty. Initially each such load is one. At a new contact the current stage is supported on $s,v$ before the register is included. The fresh groups are empty. The distinction has mean $\alpha$ on $s$ and register-averaged mean $\alpha$ on $v$, with no matrix element between them. If the source occupation is $q$, the mean on the whole unread input is therefore
$$
 q\alpha+(1-q)\alpha=\alpha .
$$
[2, Lemma 1.26] now gives the same native gap at every contact. The transition amplitude from $s$ to $B$ has modulus $\sqrt{1-\alpha^2}|\sin(t\Delta(\alpha)/2)|$. The $v$ block leaves the source and outputs empty. Consequently the surviving weight is multiplied by $1-p$ and the new output receives $qp$. There is no amplitude for a second emission. Old occupied positions are orthogonal records of the round and later acts preserve them. Induction proves the joint law without conditioning the slope on a particular history. $\square$

The resource in this statement is explicit. Each contact requires fresh empty groups and a register prepared at the given bias. The schedule fixes the duration of each contact. The model assigns weights to the possible rounds of emission. The outgoing cells themselves record a distribution over rounds. For $\alpha=1/2$ and $t=\pi/\log3$ the survival is $4^{-n}$. A common $\alpha,t$ gives the same survival for $B_1$ and $B_{-1}$ of Construction 5.3, even though the emitted groups have different binding.

There is a control with exactly the same first emission. Replace the block on $v$ by identity and remove the register. The mean is now $1-(1-\alpha)q$. With the preceding numbers the second mean is $7/8$ and the second gap is $\log15$. The survival after two contacts is
$$
 \frac14\left[1-\frac34\sin^2\left(\frac{\pi\log15}{2\log3}\right)\right]>\frac1{16}.
$$
Equality would require $15$ to be an odd integer power of $3$. This comparison exposes a role for the supposedly idle part of a distinction. It also explains why Proposition 6.4, with the same two alternatives used repeatedly, and Theorem 6.5, with departing outputs, have different laws in accumulated extent. All statements hold for each finite horizon. Reopening the old groups and records would change the set of permitted continuations.

![Three protocols start at equal hazard. Constant hazard and fresh receivers agree by round, then separate when measured by accumulated extent.](figures/survival.png)

*Figure VII.3. Survival by round and by cumulative interaction extent. The fixed shell and fresh receivers use $t=1$, with register bias $1/2$ for the fresh receivers. Set $a=\tfrac34\sin^2(\tfrac12\log3)$ in Proposition 6.4 so all three first steps agree. Its geometric law coincides with Theorem 6.5 by round. Its growing extents separate the curves on the right. Points mark completed contacts. The extent sum excludes separate record writes.*

**Comparison with measured survival.** The informational question is what can change while the same interior survives. Theorem 4.4 classifies the preserved totals for one menu. A move inside a group carries a unit without changing its type. A source conversion redistributes several units at once. The odd reading is conserved in either case. Transport of a sign and conversion with compensating signs thus belong to a common algebra. Theorem 7.1 will also give a reader that distinguishes two kinds of neutral carrier by the reactions they enter. This is the electroweak comparison used here. The charge equations alone leave the conversion entries, their phases and the handling of the outgoing record undetermined.

Proposition 5.5 shows how an added symmetry can rule out two outputs while allowing three, even when the distribution of the carried record remains undetermined. Construction 5.3 supplies a three-output configuration, Proposition 5.4 a test of recombination and Theorem 6.5 a repeated emission law. Taking the outgoing cells away makes each exit distinguishable by its destination. Keeping the same cells available for another encounter permits a return. Thus a decay curve can contain information about which relations remain available after departure.

The finite account now separates three measurable changes. Construction 2.6 exports a constituent and its correlations to a represented receiver, opening the old core while retaining a complete fold on the new cut. Theorem 6.2 instead describes a monitored shell transition: its first-exit survival $S_n$ tends to zero, whereas its terminal source occupation $1-u_n$ tends to one half because returns remain possible. Neither a retained first exit nor a redistribution of correlations is already an irreversible physical decay. Their receiving effects, products and protocol must be identified. [4, Proposition 8.4] supplies the general monitored first-exit effects and [4, Theorem 8.1] their certainty criterion for the same post-step prefixes. A cost ordering such as (3.3) alone neither forces decay nor fixes a lifetime: vanishing coupling or a protected subspace can prevent the transition.

**Which partners return?** [4, Proposition 3.7] keeps supplying fresh preparations and gives an exponential contrast in its contact ledger. In Theorem 6.2 the monitored shell returns to the next contact and the gap decreases with its imbalance. The resulting polynomial law concerns first exit. Theorem 6.5 derives a fresh-output law on the full unread state. In each case the register and partner assignments are part of the hypotheses.

For a positive integer $q$, take positive corrected yields $Y(n)$ at rounds $q,2q,3q$. Define
$$
L_1=\log\frac{Y(q)}{Y(2q)},\qquad L_2=\log\frac{Y(2q)}{Y(3q)},\qquad
K_q=L_1-L_2,\qquad \mathcal R(q)=\frac{L_1}{L_2}
$$
with the ratio defined only for $L_2\ne0$. Both tests cancel a common normalisation.

For an exponential $Y(n)=A e^{-\lambda\tau_n}$ with $A,\lambda>0$, let $d_1=\tau_{2q}-\tau_q$ and $d_2=\tau_{3q}-\tau_{2q}$ be the two positive clock intervals. Then $\mathcal R(q)=d_1/d_2$ and $K_q=\lambda(d_1-d_2)$. The benchmarks $\mathcal R(q)=1$ and $K_q=0$ hold precisely for equal intervals on that clock. For unequal intervals compare the rates $L_1/d_1$ and $L_2/d_2$. For example, with $t_j=1/j$ and $\tau_n=\sum_{j=1}^n t_j$, an exponential in shell extent gives $\mathcal R(1)=3/2$ and $K_1=\lambda/6$. The monitored shell itself has positive limiting survival on this schedule (§6.2).

For first exit at fixed shell extent in Theorem 6.2, take $Y(n)=A S_n$ and $3q\le N$. The imbalance $x_j$ strictly decreases and the angle $t\operatorname{atanh}(x_{j-1}/2)$ stays in $(0,\pi/2)$. Hence the hazards $\alpha_j$ strictly decrease. For $q<j\le 2q$ each loss $\log(S_{j-1}/S_j)=-\log(1-\alpha_j)$ exceeds the loss $q$ rounds later. Summing gives $L_1>L_2>0$, so $K_q>0$ and $\mathcal R(q)>1$ at every such finite horizon. Theorem 6.3 further gives
$$
\mathcal R(q)\longrightarrow\frac{\log2}{\log(3/2)}
=1.709511\ldots,
\qquad S_{2n}/S_n\longrightarrow2^{-1/4}.
$$
With fresh outputs in Theorem 6.5, $K_q=0$ at equally spaced rounds and $\mathcal R(q)=1$ for $0<p<1$. At $p=0$ the ratio is undefined ($0/0$). In Proposition 6.4 constant hazard per round gives polynomial survival in accumulated extent.

The contrast $K_q$ remains usable when $L_2$ is poorly resolved. Absolute errors $\epsilon_1,\epsilon_2,\epsilon_3$ in the three log yields change $K_q$ by at most $\epsilon_1+2\epsilon_2+\epsilon_3$.

The survivor effect must agree with the all-zero history effect. Substituting terminal occupation requires a separate proof of this equality, since returns can follow an exit. Any physical comparison requires the specified monitoring or an observationally equivalent protocol and a clock proportional to the accounted extent over the tested regime. Until those correspondences are established, the different shapes alone give no experimental exclusion. The exponential benchmark applies only in its observed regime.

The common law in Theorem 6.1 requires the stated shell operations and memory access. A classical record alone leaves other controls possible [3, Construction 6.5].

Take the source of Construction 5.3 on a protected three-fold. On the source and three output groups the load is $(1,1,1)$ and the odd charge is zero. After conversion, the core can remain with the positive group while the negative and neutral groups leave. Both total readings persist. A position counter cannot distinguish the two binding outcomes. A joint phase test can. If the positions have been written into inaccessible records, the best possible reassembly probability falls from one to a quarter under the same block restriction. With fresh groups Theorem 6.5 gives a survival law independent of that binding choice. This is the content of the weak comparison for the example. It concerns which changes of organisation are possible and what an outgoing record retains.

## 7. Which neutral carrier can act?

If an outgoing carrier has zero signed charge, must it be interchangeable with every other neutral excitation? We answer by changing the available conversions while holding the additive conservation equations fixed.

### 7.1 When a blocked intermediate splits a sector

The outgoing neutral group of Theorem 4.4 and the neutral signal of the carrier discussion can both leave a zero signed reading. To decide whether they are interchangeable one can ask which other organisations can emit them, absorb them or be reconstructed from them. We give a finite example in which this question has a complete answer, including all occupied backgrounds. It also tests whether a sequence of two allowed moves can always replace a direct one.

Use eight binary cells $a,b,c,n,B,C,x,y$. A letter in a word means its cell is occupied. The empty word means all cells are empty. The lower-case $b,c$ can change to $B,C$ by absorbing a transferable mark at $x$ or $y$. The cell $n$ records a different neutral output. Use the signs, register tests and binary edge distinctions of Theorem 4.4, with the following moves for $h=x,y$,
$$
 \begin{aligned}
 a&\longleftrightarrow bcn,&
 bc&\longleftrightarrow xy,&
 x&\longleftrightarrow y,\\
 B&\longleftrightarrow bh,&
 C&\longleftrightarrow ch .
 \end{aligned}
$$
Each rule requires its input letters present and output letters absent. All other cells keep their values and can have arbitrary occupations. A second menu adds $a\longleftrightarrow nxy$ under the same convention. We count words and the sectors they span. A move can be realised with certainty for the selected pair by the two acts of [3, Proposition 4.3], without changing the sector count.

**Theorem 7.1 (Two neutral carriers and a blocked intermediate).** Both menus have exactly the same additive conserved readings. Their primitive integer basis, writing letters also for their binary occupations, is
$$
 Q=b-c+B-C,\qquad U=a+n,\qquad
 V=2a+b+c+2B+2C+x+y.
$$
The $256$ words realise $97$ different triples. For the first menu there are $104$ elementary stable sectors. Exactly seven triples split into two sectors,
$$
 (0,1,5),\quad (\pm1,1,3),\quad(\pm1,1,7),\quad(\pm2,1,5).
$$
The second menu has exactly one elementary stable sector per triple.

*Proof.* Write $h_0$ for the common weight of $x,y$. The pair rule gives $w_b+w_c=2h_0$. Thus $w_b=h_0+q$ and $w_c=h_0-q$. The excited weights each add $h_0$ to the corresponding lower weight and $w_a=2h_0+w_n$. These are all the equations, even after the direct move is added. The reading is $qQ+w_nU+h_0V$. All three coefficients are integral for integral cell weights. By [4, Theorem 5.8] and the matrix-unit argument of Theorem 4.4 it remains to count connected components.

First keep $a,n$ fixed. Write $p=b+B$, $m=c+C$ and $v=V-2a$. For $j=0,1,2$ put
$$
 L_j=(0,1,3)_j,\qquad H_j=(0,2,3)_j.
$$
These are the minimum and maximum contributions of a sign present $j$ times. At fixed $p,m$ the attainable integer interval is
$$
 L_p+L_m\le v\le H_p+H_m+2 .
$$
Every value in the interval gives one connected set. To see this, a sign present once contributes one freely changeable bit, recording whether the upper cell is used. A sign present zero or twice contributes no such bit. Together with $x,y$ these variable bits hold $v-L_p-L_m$ units. They can move between $x,y$ and between either of those sites and each variable sign bit. The graph of sites is connected. Its edge transpositions generate all permutations by moving along paths. When two bits agree the transposition can simply be skipped. Thus every arrangement with the same total is connected.

At fixed $Q=p-m$ consecutive choices $(p-1,m-1)$ and $(p,m)$ meet at one value, since $H_{j-1}+1=L_j$ for $j=1,2$. The word with both lower signs present and $x,y$ vacant at the new minimum is joined by $bc\leftrightarrow xy$ to the old maximum. We obtain single connected intervals in $v$, namely $[0,8]$, $[1,7]$ and $[3,5]$ for $|Q|=0,1,2$ respectively.

For $U=0,2$ the layer is fixed, with $9+2\cdot7+2\cdot3=29$ labels in each case. For $U=1$ the two possible layers give the same intervals shifted by zero and two. Their unions have $11+2\cdot9+2\cdot5=39$ labels. This gives $97$. A split can occur only in the overlap of the two layers at $U=1$.

To cross from $a$ to $n$ in the first menu, both $b,c$ must be vacant. Then $Q=B-C$ and $V-2=2(B+C)+x+y$. For $Q=0$ this permits $V-2$ in $[0,2]\cup[4,6]$. For $|Q|=1$ it permits $[2,4]$. For $|Q|=2$ the crossing is impossible. Removing these possibilities from the overlaps leaves exactly the seven triples displayed. Each gives one extra sector.

For the additional direct move, $x,y$ must instead be vacant. At the four exceptional pairs $(Q,V)=(0,5),(1,3),(1,7),(2,5)$ choose the spectators $Bc,b,bBC,bB$ respectively. Interchange the signs for negative $Q$. These seven edges join all remaining pairs. $\square$

The direct rule allows $2^4=16$ backgrounds for the spectator cells $b,c,B,C$. Eight resulting edges cross a split. The two choices $Bc$ and $bC$ both bridge $(Q,V)=(0,5)$, so seven of these edges suffice, one for each split. The remaining eight lie inside already connected sectors.

On an empty background $a$ can already reach $nxy$ through $bcn$. With $b$ occupied, $ab$ is isolated in the first menu. The second takes it directly to $bnxy$. Both words have $(Q,U,V)=(1,1,3)$. The projection $|ab\rangle\langle ab|$ commutes with every distinction in the first menu and fails to commute with the new edge distinction in the second.

Thus the additive conserved readings are unchanged while the full algebra of conserved readings on the eight cells shrinks. The signs force each conserved matrix to be diagonal and the edges force its entries to be constant on each component. The dimension of this algebra falls from $104$ to $97$.

![The layer U equals one contains 39 realised pairs of Q and V. Seven pairs have two components each. The indicated spectators connect these components.](figures/sectors.png)

*Figure VII.4. Each occupied cell is one triple in the $U=1$ layer of Theorem 7.1. A pair of marks denotes a split. For each split the table gives a spectator word $w$ for which $aw\leftrightarrow nxyw$ joins the two components. The other two layers each contribute 29 sectors under either menu.*

### 7.2 Particle names as comparisons of roles

A nonzero realised label is indecomposable if it cannot split into two nonzero realised labels. There are four, carried by $b,c,n,x$ with $y$ equivalent to $x$. Each has $U+V=1$, the minimum for an occupied cell. A word with several occupied cells splits by removing one cell. Each upper sign splits into a lower sign and a mark, and $a$ into $n$ and the pair. The four sectors are two opposite signed singletons, a neutral singleton and a neutral unit that moves between two sites. The $104$ stable sectors of the first menu include composites and blocked configurations.

| Question suggested by a particle description | Reading in this example |
|---|---|
| Electron and positron | Interchanging the signs takes $b$ to $c$ and reverses $Q$. The pair can convert to two neutral marks and back. |
| Photon | The unit at $x$ or $y$ changes address, is absorbed by either lower sign and is released in the reverse change. It has $U=0,V=1$. |
| Neutrino or antineutrino | The companion $n$ has $U=1,V=0$. It accompanies conversion and cannot replace the absorbed mark. The model has no second label distinguishing the two conjugate names. |
| Proton and neutron | In the three-output conversion following Theorem 4.4 a neutral source $a$ leaves a positive remnant $b$ at the core. The comparison with a free positive unit uses the local core test below. |
| Other excitations and intermediate configurations | The upper signs can release a mark. The intermediate pair in the two-step conversion can be blocked even when the final configuration is available. |

Give the receiving site a core slot $\mathbb C|\varnothing\rangle\oplus\mathcal H_F$ beside cell $b$. Assume the slot holds $\epsilon_k$ for the remnant and is vacant for the free unit. Both give $n_b=1$. The same projection $0\oplus p_k$ on the slot reads one and zero respectively. This association is an extra assumption outside the eight-cell count. A spectator fold present in both cases gives identical core readings.

The two neutral units obey different absorption rules. Even all three additive readings can miss a sector split when other positions are occupied.

### 7.3 The cost account for bulk matter

To pass from a single conversion to a population, choose the cut on which the cost of the whole is to be read. An occupied intermediate position can change reachability even before any distance or potential is assigned.

For $m$ composite families on a tensor cut, the cost of the population satisfies
$$
c_{S_1\cdots S_m}=\sum_i c_{S_i}+C_{(S_1,\ldots,S_m)}.
$$
This identity assumes no pair potential. For overlapping clusters [2, Theorem 3.11] gives the remainder in terms of conditional mutual information.

On three factors write $I_\Sigma=I(A:B)+I(A:C)+I(B:C)$. Expanding the entropies gives
$$
I_\Sigma-C_{(A,B,C)}=I(A:B)-I(A:B\mid C).
$$
Here $I(A:B\mid C)=H_{AC}+H_{BC}-H_C-H_{ABC}$. The pairwise sum can exceed, equal or fall below the total correlation. All three cases occur in this volume.

- In the mixture of $100$ and $011$ in Proposition 5.2, with $0<u<1$, every nonempty subset of cells determines the word. Each such subset has entropy $H_{\mathrm{bin}}(u)$. Thus $I_\Sigma=3H_{\mathrm{bin}}(u)$ and $C_{(A,B,C)}=2H_{\mathrm{bin}}(u)$.
- For a pure triple each pair has the entropy of the remaining factor. Hence $I_\Sigma=C_{(A,B,C)}$. On the complete three-fold both equal $3\log 3$.
- In the uniform permutation mixture $\tau_3$ of Proposition 1.9, each cell is uniform on three labels and each pair is uniform on six ordered pairs. The whole state also has six equiprobable words. Thus $I_\Sigma=3\log(3/2)$ falls short of $C_{(A,B,C)}=3\log3-\log6$ by $\log(4/3)$.

[2, Proposition 3.8] gives the exact account under refinement. In the parity example of [4, Theorem 4.1], pair marginals miss an entire correlation component. A bond account therefore needs the joint state on the specified cut and the protection and record criteria for its encounters. [4, Proposition 7.7] relates fixed-marginal formation to exterior reserve. The bound on repeated restoration in [4, Theorem 3.10] requires the stated disturbances and represented resources.

An available intermediate configuration matters even when only the endpoints are recorded. On an empty background the direct conversion of Theorem 7.1 adds no new destination for the neutral source. With a positive unit already present it joins two previously separate sectors. Both sets of encounters conserve the same three totals. The count of distinct particle organisations can therefore depend on which intermediate forms are available in an occupied environment.

<!-- new leaf -->

## Conclusion

The two menus of Theorem 7.1 have the same 97 additive reports. When an intermediate step is blocked, seven reports each cover two components, giving $97+7=104$ stable sectors. The direct conversion joins each pair and leaves 97 sectors. An encounter can reveal the change even when all additive totals agree.

A component lists words connected by sequences of moves. The component of $a$ is $\{a,bcn,nxy\}$ in both menus, yet only the second admits $a\leftrightarrow nxy$ directly. Output correlations, core survival on the original cut and access to records for reversal require separate tests.

Table VII.1 lists the reading required for each conclusion. In particular, measuring a final occupation cannot reconstruct a first exit when the same alternative can return.

| Question | Required evidence | What follows |
|---|---|---|
| Is exclusion coherent? | Matched coincidences and compatible exchanges | Theorem 1.6 and Proposition 1.7 bound weight outside the antisymmetric sector. |
| Which fold persists? | A projection on the named cut | Construction 2.6 transfers the fold to a new cut while the old test succeeds with probability $1/k^2$. |
| Which conversions are possible? | The permitted edges on every occupied background | Theorem 4.4 and Theorem 7.1 identify the components. Equal loads can hide a split. |
| Can the source be reassembled? | The phase and access to the position records | Proposition 5.4 separates certain return from the $1/4$ ceiling. |
| Has an exit occurred? | Retained histories or fresh output groups | Theorem 6.2 and Theorem 6.5 specify different survival laws and their resource requirements. |

*Table VII.1. Five questions about the same organisation.*

## Notation and proof guide

| Symbol | Meaning |
|---|---|
| $\mathcal A_S,\operatorname{tr}_S,n_S$ | Family algebra, own trace, own capacity |
| $H_S,\,c_S$ | Entropy and reference cost $c_S=\log n_S-H_S$ |
| $K_S=\log_+\rho_S$ | Zero-extended logarithmic intrinsic slope |
| $\pi,\,C_\pi,\,R_\pi$ | Tensor cut, correlation cost, correlation operator |
| $\pi_\rho,\pi_\Phi$ | Finest independent partitions of a state and a fixed channel on the chosen cut |
| $\ell_P(t),Q=I-P$ | Escape probability from sector $P$ and its complementary projection |
| $V_D$ | Maximum variance of $\log p_i$ for $i\sim p$ on $D$ outcomes, omitting zero weights |
| $\Delta(m)$ | Signed logarithmic gap $\log[(1+m)/(1-m)]$ for $-1<m<1$ |
| UPR | Universal preservation on a tensor cut $\pi$, given by $c_S=\sum_{A\in\pi}c_A+C_\pi$ |
| $g_{ij},\,P_{\rm a},\,\epsilon_k$ | Coherent exchanges, projection onto $\Lambda^N\mathbb C^k$ and complete-fold vector. For two factors $P_{\rm a}=P_-$. |
| $H_{\mathrm{ex}},\gamma,\delta$ | Exchange diagnostic, positive gap and weight outside $\Lambda^N\mathbb C^k$ (Proposition 1.7) |
| $J$ | Antilinear pairing map for a pure antisymmetric pair in Theorem 1.3 |

The companion maps the earlier identifiers to [printed results](proofs/addresses.tsv), [equations](proofs/equations.tsv) and [sections](proofs/sections.tsv). A result and an equation can share a number. For example, Construction 4.2 gives the state in (4.2). Bracketed references identify the source volume.

### Results used from earlier volumes

| Volume | Results in that volume |
|---|---|
| II · Distinctions in Relation | 7.10, 7.11, 7.13, 7.14, 7.17 |
| III · Native Dynamics and Reachability | 1.4, 1.23, 1.26, 2.4, 3.8, 3.9, 3.11, 4.8, 5.2, 5.4, 5.6, 5.8 |
| IV · Records and Prediction | 2.3, 4.2, 4.3, 5.3, 6.5 |
| V · Persistence, Formation and Release | 2.4, 3.2, 3.6, 3.7, 3.10, 4.1, 5.1, 5.2, 5.3, 5.4, 5.5, 5.6, 5.7, 5.8, 6.1, 6.2, 6.3, 6.4, 7.1, 7.2, 7.3, 7.4, 7.6, 7.7, 8.1, 8.4 |

The [prerequisite table](proofs/prerequisites.tsv) gives the kind and title of each result. The native spectral expansion is [2, Eq. (2.1)]. The response generator and widths are [4, Eq. (2.4)] and [4, Eq. (2.5)]. The censoring convention is [3, §6.2].

## Formal verification

| Record in the companion | Scope |
|---|---|
| `lean/` and `proofs/modules.tsv` | Four local modules plus 31 from Volume I, 216 from II, 34 from III, seven from IV and nine from V. The replay covers 301 modules. |
| Audit in `proofs/` (`verification.json`) | 12,538 logical declarations including definitions, prerequisites and generated terms. The audit checks 12 paths through types or proof terms. |
| `proofs/Statements.md` | Exact types and axiom dependencies of 22 selected Lean theorems. |
| `proofs/selection.tsv` | Nineteen selections support steps in twelve numbered results. Three more support calculations in Chapter 3. |
| `examples/checks.py` | Finite checks of coincidence tests, exchanges, conversion graphs, binding, record laws and the figures. |

*Table VII.2. Formal and computational evidence. Each module is counted once.*

The [proof guide](proofs/README.md) distinguishes the formal steps from the written arguments. The first three theorems recall Volume II. In the exclusion argument the companion checks the support and rank implications, while the text computes the gap and proves the sharp correlation floor. In Chapter 6 the formal statements concern finite recurrences. The asymptotic bounds use the written estimates.

Twenty-three results have no separate Lean selection. In particular, the transport proof in Proposition 5.5 and the component count in Theorem 7.1 are written arguments with independent finite checks.

## Index of results

See the [local result index](results.csv) for source lines and printed pages.

<!-- result index -->

## References

1. S. Yaman, *Distinctions in Relation: Reference Cost, Correlations, and Intrinsic Flows in Finite-Dimensional Operator Algebras*, The Mathematics of Relational Organisation, Volume II, review edition, December 2026. [doi:10.5281/zenodo.25186545](https://doi.org/10.5281/zenodo.25186545).

2. S. Yaman, *Native Dynamics and Reachability*, The Mathematics of Relational Organisation, Volume III, review edition, December 2026. [doi:10.5281/zenodo.25219003](https://doi.org/10.5281/zenodo.25219003).

3. S. Yaman, *Records and Prediction*, The Mathematics of Relational Organisation, Volume IV, review edition, December 2026. [doi:10.5281/zenodo.25220276](https://doi.org/10.5281/zenodo.25220276).

4. S. Yaman, *Persistence, Formation and Release*, The Mathematics of Relational Organisation, Volume V, review edition, December 2026. [doi:10.5281/zenodo.25221016](https://doi.org/10.5281/zenodo.25221016).

5. S. Pallister, N. Linden and A. Montanaro, “Optimal Verification of Entangled States with Local Measurements,” *Physical Review Letters* **120**, 170502 (2018), equations (1)–(6). [doi:10.1103/PhysRevLett.120.170502](https://doi.org/10.1103/PhysRevLett.120.170502); [author manuscript, version 3](https://arxiv.org/abs/1709.03353v3).

6. A. J. Scott, “Tight informationally complete quantum measurements,” *Journal of Physics A: Mathematical and General* **39**(43), 13507–13530 (2006), Lemma 1, Definition 3 and Theorem 4. [doi:10.1088/0305-4470/39/43/009](https://doi.org/10.1088/0305-4470/39/43/009); [author manuscript, version 6](https://arxiv.org/abs/quant-ph/0604049v6).

7. M. Hayashi, D. Markham, M. Murao, M. Owari and S. Virmani, “Entanglement of multiparty stabilizer, symmetric, and antisymmetric states,” *Physical Review A* **77**, 012104 (2008), Lemma 3 and Eq. (48). [doi:10.1103/PhysRevA.77.012104](https://doi.org/10.1103/PhysRevA.77.012104); [author manuscript, arXiv:0710.1056v2](https://arxiv.org/abs/0710.1056v2).

8. C. Amsler, V. Crede and T. DeGrand, “Quark Model,” in S. Navas et al. (Particle Data Group), *Physical Review D* **110**, 030001 (2024) and 2025 update, §§15.1–15.2. [Official review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-quark-model.pdf).

## Data availability

Run `make examples` to check the exclusion tests, fold exchange, phase and survival laws, all 256 conversion words and the plotted values in the four figures. No new experimental data are reported. See the [source repository](https://github.com/Mathematics-of-Relational-Organisation/the-organisation-of-matter) for the files and instructions.

**Formal companion DOI**  [10.5281/zenodo.25242375](https://doi.org/10.5281/zenodo.25242375)

## Publication details

**Serdar Yaman** · [ORCID 0009-0005-8060-5126](https://orcid.org/0009-0005-8060-5126)

Volume VII · Review edition · December 2026 · v1.0.0

**Manuscript DOI**  [10.5281/zenodo.25242311](https://doi.org/10.5281/zenodo.25242311)

**Authorship and use of AI**

Serdar Yaman developed the framework, chose the research questions and directed the work. He used large language models and AI agents extensively to develop and refine mathematical definitions, theorem statements and proofs, to produce the Lean formalisations and to draft and revise the text. The author takes responsibility for the mathematics, software and interpretations.

**Rights and permissions**

© 2026 Serdar Yaman. All rights reserved.

Readers may download and read this review edition for personal use. This permission excludes redistribution, republication and sale, including print-on-demand copies. Applicable legal exceptions and independent platform permissions remain unaffected.

Only the original Lean 4 and Python source code is licensed under Apache 2.0. Third-party material retains its own terms.
