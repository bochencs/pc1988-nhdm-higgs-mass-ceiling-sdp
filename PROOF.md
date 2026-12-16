# PC-1988 · Exact feasibility and certified mass ceilings

## 1. Statement

Consider any finite $N\ge2$ canonical scalar doublets of hypercharge $1/2$ with
a real-valued renormalizable gauge-invariant potential. Its coefficients may be
complex. Require a neutral **global** minimum of scale $v>0$ and a specified
neutral unit mass eigenvector $h$ with $m_h>0$. Write

$$
r=m_h^2/v^2,\qquad c=\kappa_V\in[-1,1],\qquad s=\sqrt{1-c^2},\qquad
k=\kappa_\lambda=\frac{\partial_h^3 V|_{\rm vac}}{3m_h^2/v}.
$$

Here $c$ is the projection onto the vacuum radial direction, hence the tree
vector coupling relative to the Standard Model. Reversing $h$ reverses both
$c$ and $k$. The unitarity condition is $|\operatorname{Re}a_0|\le1/2$ on every
eigenchannel of the gaugeless high-energy tree scalar contact matrix, including
Goldstones. No exchange, gauge or Yukawa amplitudes enter this definition.

**Theorem.** For fixed $r,c$ and optionally fixed $k$, a sector as above with
every other physical scalar mass at least $v\sqrt T$ exists for a given $T\ge0$
if and only if the affine constraints in §§3–5 are feasible. The same test works
for every such $N$. For $s>0$ a nonempty feasible set has a maximum $T_*$,
so $M_*=v\sqrt{T_*}$ is sharp. Convexity is at fixed $c$, not in a variable $c$.
Flat quartic directions and degenerate minima are allowed throughout.

## 2. Why the projection loses nothing

Choose a Higgs basis with only the first doublet acquiring a vev, in its lower
component, $v/\sqrt2$. Differentiating gauge invariance at a stationary point
$p$ gives $\nabla^2 V(p)Gp=0$ for each broken generator $G$. Thus $h$ is
orthogonal to the three Goldstones; in particular it has no first neutral
imaginary component. Electric charge excludes charged components. Combine its
remaining neutral components into a complex vector $z=\rho+i\eta$ of norm $s$.
For $s>0$ complete $z^\dagger/s$ to a unitary matrix on the remaining doublets;
for $s=0$ any such basis works. This field redefinition, not a symmetry
assumption, puts $h$ along $(c,s)$ in the first two real neutral directions.

Restrict the potential to those two doublets. The real isometry $J$ of this
subspace retains $p,h$ and all Goldstones. The compressed Hessian
$J^T\nabla^2V J$ retains the eigenpair; every retained physical unit vector
orthogonal to $h$ has the same Rayleigh quotient as its image, at least $v^2T$.
Normalized two-boson states embed isometrically by $\operatorname{Sym}^2 J$,
so the compressed contact matrix obeys both original spectral inequalities.
Restriction preserves global minimality and every derivative along $h$.

Let $R$ conjugate both doublets in this basis. This real orthogonal reflection
fixes $p,h$ and preserves the Goldstone space. Average $V$ with $V\circ R$.
Both functions agree on $p+t h$, are stationary at $p$ and have no lower value
elsewhere. The averaged Hessian is $(A+R^TAR)/2$ for the original Hessian $A$;
the eigenpair and lower bound on the invariant physical complement survive.
For contacts the same formula holds with $P=\operatorname{Sym}^2 R$ instead of
$R$. Convexity preserves both signs of the bound. In §3 notation the omitted
imaginary terms before averaging are

$$
-2w\big[(\operatorname{Im}Z_5)u+(\operatorname{Im}Z_6)X+(\operatorname{Im}Z_7)y\big].
$$

They reverse sign. The original odd mixing along $h$ in units of $v^2$ is
$-c\operatorname{Im}Z_6-s\operatorname{Im}Z_5/2=0$; this does not require the
two coefficients to vanish separately. The verifier keeps all three imaginary
parts independent when checking the reflection, Hessian, cubic and pair tensor.

Conversely, append $N-2$ decoupled doublets with only positive quadratic masses
above the gap. They preserve the global minimum and add **no new nonzero contact eigenvalues**.
This uses non-strict boundedness from below (BFB). The equivalence concerns
existence, not preservation of every heavy mass or coupling. Neither CP nor a
discrete flavor symmetry is imposed on the original sector.

## 3. Stationarity, masses and cubic

Use dimensionless Gram entries $x=\Phi_1^\dagger\Phi_1/v^2$,
$y=\Phi_2^\dagger\Phi_2/v^2$, $u+iw=\Phi_1^\dagger\Phi_2/v^2$ and $X=x-1/2$.
The potential is at most quadratic in the entries. After shifting and subtracting
the vacuum energy, stationarity kills the linear $X,u,w$ coefficients (these
vary independently to first order). Reflection removes terms odd in $w$. Thus

$$
\begin{aligned}
V/v^4&=Cy+Q, & D&=Xy-u^2-w^2,\\
Q&=\tfrac12 Z_1X^2+\tfrac12 Z_2y^2+Z_3Xy
+(Z_4+Z_5)u^2+(Z_4-Z_5)w^2+2(Z_6X+Z_7y)u .
\end{aligned}
$$

All $Z_i$ now denote real coefficients. Expanding about the vacuum gives
charged squared mass $C$, odd squared mass $C+(Z_4-Z_5)/2$, and real neutral
matrix $\left(\begin{smallmatrix}Z_1&Z_6\\Z_6&C+(Z_4+Z_5)/2\end{smallmatrix}\right)$,
all in units of $v^2$. Resolving the latter along $(c,s),(-s,c)$ with
eigenvalues $r,H$ gives the affine substitutions and gap conditions

$$
\begin{aligned}
Z_1&=rc^2+Hs^2, & Z_6&=(r-H)cs, & Z_4+Z_5&=2(rs^2+Hc^2-C),\\
H&\ge T, & C&\ge T, & C+(Z_4-Z_5)/2&\ge T,\qquad T\ge0.
\end{aligned}
$$

Along a displacement $vt h$, substitute $X=ct+c^2t^2/2$, $y=s^2t^2/2$,
$u=st(1+ct)/2$, $w=0$. Twice the coefficient of $t^3$ in $V/v^4$ gives

$$
rk=Z_1c^3+3Z_6c^2s+(Z_3+Z_4+Z_5)cs^2+Z_7s^3.
$$

Omit this equality if the cubic is free. Otherwise for $s>0$ eliminate $Z_7$.

## 4. Global vacuum on the closed cone

The physical Gram matrix has diagonals $X+1/2,y$ and determinant $G=D+y/2$.
Every positive semidefinite (PSD) Hermitian matrix of size two is realized by
two weak doublets by square-root factorization. In particular $G>0$ includes
charge-breaking configurations. The exact global-minimum test is

$$
\exists d:\quad 0\le d\le 2C,\qquad Q-dD\succeq0
\quad\text{as a quadratic form on all real }(X,y,u,w).
$$

**Sufficiency** is the S-lemma identity

$$
V/v^4=(Q-dD)+dG+(C-d/2)y.
$$

**Necessity.** First $C\ge0$: set $X=u=w=0$ and take $y>0$ arbitrarily small.
These physical configurations have energy $Cy+Z_2y^2/2$ in the chosen units.
A negative linear coefficient would contradict globality.

For $D\ge0$, the direction matrix with diagonals $X,y$ and off-diagonal $u+iw$
is PSD up to an overall sign. Take large positive multiples of its PSD orientation
as physical Gram matrices. The leading coefficient of the energy is $Q$,
unchanged by the sign or constant shift. Hence $Q\ge0$ on $D\ge0$.

For $D<0$ orient the direction so $y>0$ if possible. At $t=-y/(2D)>0$ the
shifted Gram matrix with diagonals $1/2+tX,ty$ and off-diagonal $t(u+iw)$
has determinant $t^2D+ty/2=0$. Its second diagonal is positive, so it is PSD.
Globality gives $t^2Q+Cty\ge0$, or $Q\ge2CD$. Continuity covers $y=0$.
For $C=0$ these half-cone inequalities already give $Q\succeq0$.

For $C>0$ maximize the continuous concave function

$$
f(d)=\min_{\|q\|=1}\{Q(q)-dD(q)\},\qquad d\in[0,2C].
$$

At a maximizer the active unit vectors are the unit sphere of the bottom
eigenspace. The right derivative is the minimum active slope $-D(q)$, the
left derivative the maximum. Indeed comparison with each active affine line
gives one bound; for the reverse, take a convergent subsequence of minimizing
unit vectors at neighboring arguments. Its limit is active by continuity.
At zero the right derivative is nonpositive, so some active $D\ge0$; at $2C$
the left derivative is nonnegative, so some active $D\le0$. In the interior
the slopes straddle zero. The Rayleigh values of $D$ on the bottom eigenspace
fill the interval between their extrema, including the singleton case, so an
active $D=0$ exists. In each case the corresponding half-cone inequality gives
$f(d)\ge0$. This proves existence of **one common multiplier** even at ties.

In the program the first block is the $(X,y,u)$ Hessian of $Q-dD$ (twice its
form matrix); the independent $w^2$ coefficient is $Z_4-Z_5+d$.

## 5. All contact channels

Write each doublet as $(f_0+i f_1,f_2+i f_3)/\sqrt2$ with separate real
coordinates. Eight fields give 36 normalized unordered pairs and
$\binom{11}{4}=330$ unordered fourth derivatives. The positive-derivative matrix is

$$
M_{ab,cd}=\frac{\partial_a\partial_b\partial_c\partial_d V}
{\sqrt{(1+\delta_{ab})(1+\delta_{cd})}}.
$$

Because $\mathcal L_{\mathrm{int}}=-V$, the invariant contact amplitude is
**$-M$**, reversing every eigenvalue together. The constant-amplitude projection
gives $a_0=-M/(16\pi)$, hence $-LI\preceq M\preceq LI$ with $L=8\pi$.
In a charge basis there are two positive, four neutral and two negative
one-body states. Thus $Q_{\rm electric}=+2,+1,0,-1,-2$ have dimensions
$3,8,10+4,8,3$ respectively, retaining both signs of charge.

For each row take a three-dimensional block $B$ and scalar $o$:

$$
B=\begin{pmatrix}
aZ_1&b&\sqrt2 aZ_6\\ b&aZ_2&\sqrt2 aZ_7\\
\sqrt2 aZ_6&\sqrt2 aZ_7&e
\end{pmatrix}.
$$

| $a$ | $b$ | $e$ | $o$ | copies of $B$ + copies of $o$ | states |
|---:|---|---|---|---:|---:|
| 1 | $Z_5$ | $Z_3+Z_4$ | $Z_3-Z_4$ | 6+2 | 20 |
| 1 | $Z_4$ | $Z_3+Z_5$ | $Z_3-Z_5$ | 3+3 | 12 |
| 3 | $2Z_3+Z_4$ | $Z_3+2Z_4+3Z_5$ | $Z_3+2Z_4-3Z_5$ | 1+1 | 4 |

**Constructive check.** `check_channels()` differentiates before setting the
imaginary parts to zero. It builds two same-doublet pair spaces and the
symmetric mixed space as three matching ten-dimensional copies. On the first
copy use the $Z_1$ coefficient and the inter-copy $Z_5$ map, identifying local
pair labels. Their joint eigenvalue pairs $(1,1),(1,0),(3,0)$ give dimensions
$6,3,1$. Orthonormalize each joint kernel and lift each vector to all three
copies. On the six antisymmetric mixed states the $Z_4$ coefficient has
eigenvalues $-1,0,2$ with multiplicities $2,3,1$. Completing the columns this
way gives a constant real matrix $U$. The program verifies $U^TU=I_{36}$ and
$U^TMU$ equal to the indicated direct sum as polynomial identities in **all**
seven couplings. This accounts for $20+12+4=36$ states, not just distinct roots.

Impose for each row and both signs, with $S=\operatorname{diag}(1,1,\sqrt2)$,

$$
S(LI\pm B)S\succeq0,\qquad L\pm o\ge0.
$$

This invertible congruence removes radicals without claiming to preserve
eigenvalues. Together with §§3–4 these are all the SDP constraints. Conversely
any feasible coefficients define the displayed potential, and the construction
in §2 supplies the desired multiplicity of doublets.

## 6. Attainment and alignment

Each normalized entry has magnitude at most $L$. In particular $3Z_1\le L$
implies $H\le L/(3s^2)$ for $s>0$. The second row's $e,o$ bound $Z_3,Z_5$
in magnitude by $L$; its off-diagonals and diagonal bound $Z_4,Z_6,Z_7,Z_2$.
Then $C\le\max(H,r)+L$, $d\le2C$ and $T\le H$. The feasible set is closed
and bounded, so a feasible maximum is attained. For $cs\ne0$ the last row
also yields $|H-r|\le L/(3\sqrt2|cs|)$. At $c=0$ the diagonal argument still works.

For $s=0$ the cubic, if fixed, must satisfy $k=c$. The necessary $3r\le L$
then suffices: use only the first quartic $rX^2/2$ and free massive spectators.
Their masses may be arbitrarily large. If either necessary condition fails,
there is no such aligned model.

## 7. Rational certificates, not exact decimal optima

Set $v=246$ GeV, $m_h=125$ GeV, $c=99/101$, $s=20/101$. `build()` solves the
neutral eigenpair and trace equations and, when requested, the cubic equation
at $k=1$. The independent coordinates are $(H,C,Z_2,Z_3,Z_5,Z_7,d,T)$, omitting
$Z_7$ in the fixed case. The verifier archives primal numerators over $10^{12}$
and dual numerators over $2\cdot10^{12}$, storing symmetric upper triangles
row by row. The duals are already symmetrized and padded; no fitting occurs.

The block order is the vacuum Hessian, then $Z_4-Z_5+d,d,2C-d,H-T,C-T$,
$C+(Z_4-Z_5)/2-T,T$, then each channel row in order, minus before plus,
matrix before scalar. This gives seven $3\times3$ and thirteen scalar blocks.

**Bracketing the only transcendental constant.** Put $A=\arctan(1/5)$ and
$B=\arctan(1/239)$. Doubling gives $\tan(2A)=5/12$ and $\tan(4A)=120/119$.
Since $0<B<A$ and $2A<\pi/4$ by the first doubling, $4A-B$ is in the first
quadrant. The subtraction formula gives

$$
\tan(4\arctan(1/5)-\arctan(1/239))=
\frac{120/119-1/239}{1+(120/119)(1/239)}=1.
$$

Thus $\pi=16A-4B$. Write $S_n(b)=\sum_{j=0}^{n-1}(-1)^j/[(2j+1)b^{2j+1}]$.
The alternating terms strictly decrease to zero, so 14 terms give a strict
lower bound and 15 an upper bound. With reversed endpoints for the subtraction,
exact rational comparison gives

$$
3.14159265358979 <16S_{14}(5)-4S_{15}(239)<\pi
<16S_{15}(5)-4S_{14}(239)<3.14159265358980.
$$

**Lower bound.** Only positive constant metric terms increase with $\pi$.
Evaluate the blocks at the smaller decimal and the archived primal. Sylvester's
criterion checks $7\cdot3+13=34$ strictly positive rational leading principal
minors. This point is feasible at the true $\pi$, so its $T$ bounds $T_*$ below.

**Upper bound.** Check the same 34 minors for the dual matrices $Y_i$.
At any true feasible point $x$, the larger decimal gives PSD blocks $F_i^+(x)$.
Each trace pairing is nonnegative by PSD congruence with $Y_i^{1/2}$. Expand
over the rationals and check degree at most one:

$$
T\le T+\sum_i\operatorname{tr}(Y_i F_i^+(x))=b+a^Tx
\le b+1000\sum_j|a_j|.
$$

Indeed §6 gives $0\le T\le H<217$, $0\le C\le217+L$, $0\le d\le2C<1000$,
and the free quartics have magnitude at most $L$. No exact dual stationarity,
strict feasibility theorem or numerical solver status is needed. The added
allowances are $123458911/10201000000000$ (free) and $51748977/25502500000000$
(fixed). The program prints both exact rational bounds $T_-\le T_*\le T_+$.

For integer milli-GeV endpoints $m_-,m_+$ it checks
$m_-^2<246000^2 T_-<246000^2 T_+<m_+^2$. Consequently

| $k$ | Strict enclosure for $M_*$ in GeV |
|---|---:|
| free | $(789.685,789.688)$ |
| 1 | $(615.111,615.114)$ |

These are benchmark enclosures of the maximum of a minimum. Exact feasibility
for arbitrary real inputs does not imply rational optimizers or rational data.

## 8. What an experimental comparison would require

For example, at the second fixed input a genuine exclusion of **every** extra
scalar below 616 GeV would contradict this class. A null search in one decay
channel does not do that. A data analysis would need a specified extension
with production and decay assumptions, compatible definitions of the couplings
and their uncertainties, and actual search coverage. One would project the
whole joint confidence region, taking the supremum of the feasible ceilings,
not insert separate central values. Allowed alignment can remove a uniform
ceiling. Neither input here is a measurement. There is no LHC exclusion,
singlet-portal result, loop or finite-energy guarantee, or proof of uniqueness.

## 9. Relation to previous work

Identifiers below are arXiv records. The contribution presented here is the
**lossless arbitrary-$N$ projection** to one closed-cone global-vacuum and full
contact SDP, optionally at a fixed pair of couplings, together with solver-free
rational two-sided certificates. It is not a first mass bound, a claim to the
individual matrix tests, or a guarantee of worldwide priority.

- **Kanemura & Yagyu** (1509.06060, §§III–IV, Eqs. 40–44 and Figs. 1–3)
  give the general complex two-doublet channels and study the **same minimum**
  over charged and extra neutral masses at fixed vector coupling on numerical
  slices. **Blasi, De Curtis & Yagyu** (1707.05273, §III and App. A) extract a
  second Higgs mass scale from $h(125)$ coupling deviations, including a softly
  broken discrete symmetry in the doublet example.
- **Jurčiukonis & Lavoura** (1807.04244, §§3.1–3.4; 1909.00784) already combine
  general two-doublet unitarity, BFB, vacuum selection, masses, couplings and
  cubics in scans. Their additional phenomenological cuts and sampled points
  differ from a certified envelope at a fixed pair. Compare vev conventions and
  partial-wave cutoffs before comparing numbers.
- **Bahl, Carena, Coyle, Ireland & Wagner** (2210.00024, §§3–6, especially
  Eqs. 57 and 64) use matrix positivity for spectral bounds and compare spatial
  eigenvalues for globality under BFB. In Lorentz coordinates with
  $D=t^2-\sum_i x_i^2$, if $Q=q_0t^2-\sum_i q_i x_i^2$, §4 reduces to
  $\max(0,\max_i q_i)\le d\le\min(q_0,2C)$. With their normalization
  $\zeta=C$. The regular strict case is closely related; the proof here needs
  neither Lorentz diagonalizability nor strictness.
- **Bento, Haber, Romão & Silva** (1708.09408, §4, Eqs. 4.44–46) give an
  arbitrary-doublet coupling-weighted neutral mass bound. Replacing the other
  masses by their minimum and using the coupling sum rule already gives a
  necessary nonalignment ceiling, not by itself attainability. See also
  **Lopes, Milagre & Silva** (2510.02434) on scattering classification and
  BounDS, **Ginzburg & Ivanov** (hep-ph/0508020) on general two-doublet tree
  unitarity and **Logan** (2207.01064) on perturbative unitarity and decoupling.
- **Miró, Nebot & Queiroz** (2411.00084) obtain light states at arbitrary
  multiplicity for spontaneous CP violation in a real theory. **Camacho, Miró,
  Nebot, Queiroz & Tobarra** (2605.15270) study related three-doublet models;
  **Camacho, Miró, Nebot & Tobarra** (2606.02710) bound masses given two local
  minima in the general two-doublet model. Neither extra premise is required here.

### Further context by question

- **Decoupling and symmetries.** Gunion & Haber (hep-ph/0207010) treat
  CP-conserving decoupling; Faro, Romão & Silva (2002.10518) and Carrolo,
  Romão, Silva & Vazão (2102.11303) address multiple doublets. Bhattacharyya,
  Das, Pal & Rebelo (1308.4297) consider global-$U(1)$ quartics and spectral
  constraints; Bhattacharyya & Das (1408.6133) study charged-scalar
  nondecoupling in diphoton decay. Das & Saha (1503.02135) study high-scale
  stable alignment; Das, Levy, Pandey, Saha & Sarkar (2603.23280) study soft
  breaking. Mondal & Yagyu (2505.05104) consider spontaneous CP violation.
- **Vacuum selection versus BFB.** Maniatis, von Manteuffel, Nachtmann & Nagel
  (hep-ph/0605184) develop the bilinear orbit and vacuum analysis; Ivanov &
  Silva (1507.05100) give metastability and eigenvalue tests; Xu (1705.08965)
  distinguishes globality from BFB. Song (2301.09256) addresses quartic
  stability by copositivity. Chowdhury, Mohan, Mondal & Samanta (2607.18380)
  study type-II metastability. For symmetry-restricted three-doublet BFB see
  Jurčiukonis, Lavoura & Milagre (2603.23590), Jurčiukonis & Lavoura (2605.07651)
  and Abu-Ajamieh (2611.01997 and 2612.04443, real and complex Weinberg models).
- **Other scales and observables.** Goodsell & Staub (1805.07306) include
  finite-energy scalar scattering; Chang & Luty (1902.05556) infer a breakdown
  scale from anomalous Higgs interactions, not this minimum mass. Englert,
  Naskar, Pilkington & Spannowsky (2601.14404) study unitarity restoration.
  Arco, Domenech, Herrero & Morales (2307.15693) study heavy-doublet matching;
  Dawson, Giardino & Homiller (2102.02823) address singlet matching and Dawson
  & Giardino (1801.01136) effective-theory Higgs decay.
- **Trilinear phenomenology.** Compare Bahl, Braathen & Weiglein (2202.03453,
  2310.20664) on trilinear constraints, Heinemeyer, Mühlleitner, Radchenko &
  Weiglein (2403.14776) on pair production and interference, Bahl, Braathen,
  Gabelmann, Heinemeyer, Radchenko Serdula, Verduras Schaeidt & Weiglein
  (2603.26633) on single-Higgs versus trilinear sensitivity, and Bahl, Braathen,
  Gabelmann, Radchenko Serdula & Weiglein (2603.28296) on precision predictions.
  These observables are not interchangeable with a fixed tree derivative.
