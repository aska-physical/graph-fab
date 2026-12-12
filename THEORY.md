# What the certificates prove

The analytic arguments below apply under the stated hypotheses. Each replay
checks exact finite consequences for one input. The periodic graph, rolled
ideal sheet and loaded continuum are three distinct problems. No material
constants are inferred from a graph eigenvalue.

## Why do two different zeroes occur?

### 1. The observed zeroes live in different operators

At half filling on the pristine bipartite sheet with equal nearest-neighbor
hopping, an electronic crossing requires
a zero of the adjacency Hamiltonian. The signless zero of a cubic graph
instead means $Ax=-3x$, since $Q=3I+A$. The [pristine torus](certificates/sheet.cert)
has $\det A=140625$ and $\det Q=0$. Its allowed phases are fourth roots of
unity, which exclude the two nonreal cube roots. This separates the two
claims even for uniform hopping.

### 2. What does the alternating sign actually enforce?

Let $M$ have one row per undirected edge $uv$, with ones at $u,v$ and
zeroes elsewhere. Direct multiplication gives

$$
Q=M^\top M=D+A,\qquad x^\top Qx=\sum_{uv\in E}(x_u+x_v)^2.
$$

This is the unsigned incidence operator in the
[complete-graph elasticity calculation](https://github.com/Foundation-0/incentre-lattices/pull/118).
For $K_p$ its Gram matrix is $(p-2)I+\mathbf1\mathbf1^\top$. Replacing
the rows by the actual bonds gives the honeycomb Gram matrix. The shared
prediction is a nullity of one per bipartite connected component. Indeed,
propagating $x_v=-x_u$ around a closed walk gives $x_u=(-1)^\ell x_u$.
An odd walk forces zero throughout its component. Otherwise path parity
gives a consistent coloring, unique up to reversal on a connected graph.

For an off-diagonal hopping Hamiltonian supported on those edges, the
same signs give $S=\mathrm{diag}(\pm1)$ with $SHS=-H$. In a two-site
cell this is $\sigma_z$. Every eigenpair at $E$ has a partner at $-E$.
For $H=\gamma A$, minimizing $\|SH+HS\|_F^2/\gamma^2$ over sign choices
gives eight times the minimum number of monochromatic edges. Each such edge
contributes two entries of squared magnitude four. This maps the obstruction
to chiral symmetry directly to a graph optimization problem.

### 3. Where does the cone come from?

In a primitive Bloch basis choose unit phases $z,w$ along the two
translations, and take $\gamma>0$. The uniform nearest-neighbor problem is

$$
H=\gamma\begin{pmatrix}0&f\\\overline f&0\end{pmatrix},\qquad
f=1+z+w,\qquad E_\pm=\pm\gamma|f|.
$$

A zero needs $|1+z|=1$, hence $\mathrm{Re}(z)=-1/2$ and
$(z,w)=(\omega,\omega^2)$ or its conjugate with $\omega^2+\omega+1=0$.
Perturb the two phases by real angles $x,y$. The linear part of $f$ is
$i(\omega x+\omega^2 y)$ up to conjugation and sign. Its squared norm
$x^2-xy+y^2$ has Gram determinant $3/4>0$. Thus both zeros are simple and
conical. Chiral symmetry excludes a diagonal mass and a simple zero
persists locally under small smooth off-diagonal perturbations by the
implicit function theorem. A large change can annihilate the zeros.
The same bipartite graph with $f=3+z+w$ has $|f|\ge1$ with equality at
$z=w=-1$, hence full gap $2\gamma$.

### 4. Which cones survive the seam?

For a tube infinite along its axis with no flux, single-valuedness requires
$z^nw^m=1$. At the two valleys the exponents of $\omega$ are $n+2m$
and $2n+m$. Both vanish modulo three exactly when $3\mid(n-m)$. This is
the ideal zero-gap criterion. The underlying mechanisms are parity on edges,
cancellation of three equal hopping amplitudes, and the seam phase.

There is also a constructive positive gap bound for the other two residues.
Write $n-m=3q+s$ with $s=\pm1$ and $F=|f|$. The triangle inequality gives

$$
|zw-1|=|zw\bar f-f|\le2F,\qquad
|z^3-1|\le2|z^2+z+1|=2\left||1+z|^2-1\right|\le6F.
$$

For the last step use $\left||1+z|-1\right|\le F$.
The seam gives $1=z^s(z^3)^q(zw)^m$. Telescoping products of unit
phases bounds $|1-z|$ by $(6q+2m)F$. Also
$F\ge |2+w|-|z-1|\ge1-|z-1|$. For an upper witness choose
$z=\omega\exp(-2\pi i s/(3n))$, $w=\omega^2$. This satisfies the seam
and the chord length is bounded by its arc. Thus the full gap satisfies

$$
\frac{2}{1+6q+2m}\le\frac{E_g}{\gamma}
=2\min_{z^nw^m=1}F\le\frac{4\pi}{3n}<\frac{1420}{339n}.
$$

## Tube geometry and the secondary gap

Let the primitive vectors have common length $a$ and dot product $a^2/2$.
Set $C=n a_1+m a_2$, $B=n^2+nm+m^2$, $X=2n+m$, $Y=n+2m$.
Taking the norm, projecting onto $a_1$ and imposing $|C|=\pi d_t$ gives

$$
d_t^2=a^2 B/\pi^2,\qquad \cos^2\theta=X^2/(4B).
$$

Orthogonality of an axial vector with integer coordinates $(u,v)$ requires
$Xu+Yv=0$. For $d_R=\gcd(X,Y)$ the primitive solution with $u>0$ is
$(Y,-X)/d_R$. The fundamental parallelogram has index
$|nv-mu|=2B/d_R$, the number of primitive cells, each containing one
hexagon and two sites.

Use the untwisted leading curvature term for the primary metallic class
from [Kleiner and Eggert, Eq. 8](https://arxiv.org/pdf/cond-mat/0007244#page=2).
With $\theta$ measured from zigzag, the triple-angle identity gives

$$
\cos(3\theta)=\frac{(n-m)XY}{2B^{3/2}},\qquad
E_{\rm curv}=\frac{\gamma a^2}{4d_t^2}|\cos(3\theta)|,\qquad
\left(\frac{E_{\rm curv}}{\gamma\pi^2}\right)^2
=\frac{((n-m)XY)^2}{64 B^5}.
$$

The last expression is rational. It is positive off the armchair line,
including metallic zigzags. At fixed angle, doubling both indices divides
the square by 16. The [$(9,3)$](certificates/tube-9-3.cert) value
$1225/481195728$ becomes $1225/7699131648$ for
[$(18,6)$](certificates/tube-18-6.cert).

For armchairs the seam contains $zw=1$. Mirror-related equal hoppings
give $f=t_0+2t\cos\phi$ there, which crosses zero for $0<t_0<2t$.
This also explains protection beyond simply evaluating the angle factor.
Twist, interactions, arbitrary hopping changes and onsite terms lie outside
this guarantee. The curvature formula is exact algebra within a leading
approximation. Higher orders are outside its scope.

## Why one rotation suffices

### Local geometry and minimality

In bond-length units put the central sites $0,1$ at $(0,0),(0,1)$.
Their other neighbors are $7,25$ at $(\mp\sqrt3/2,-1/2)$ and $2,8$
at $(\pm\sqrt3/2,3/2)$, respectively. A quarter-turn about the midpoint
puts $0,1$ at $(1/2,1/2),(-1/2,1/2)$. Retaining the central edge and
connecting to the two wings on each side removes $0$–$7$ and $1$–$2$
and adds $0$–$2$ and $1$–$7$. This is the connectivity of the
[Stone–Wales transformation](https://pubs.rsc.org/en/content/articlehtml/2022/ra/d2ra01436j).
Atomic relaxation and activation energies are outside this construction.

On a fixed set of labeled vertices in a simple cubic graph, removing one
edge leaves exactly two degree deficits. Replacing it with one edge can
only restore the original pair. Two removals and two additions are
therefore minimal for a nontrivial degree-preserving change. The local
rotation attains this bound, keeps the toroidal surface and breaks
bipartiteness. Atom count and Euler characteristic alone would permit
other edits, such as adding a chord across a hexagonal face and splitting it.

### Face and spectral witnesses

Use vertex $2(x+4y)+s$ with $s=0,1$ for $A,B$ and coordinates modulo four.
The cyclic lists at $A_{xy}$ and $B_{xy}$ are respectively

$$
(B_{xy},B_{x-1,y},B_{x,y-1}),\qquad
(A_{xy},A_{x+1,y},A_{x,y+1}).
$$

After the switch the central lists are $(1,25,2)$ and $(0,8,7)$.
The two exchanged neighbors substitute the new endpoint in the old slot.
Following each directed edge to the next neighbor after the incoming
one partitions the 96 directed edges into simple oriented faces.
This checks the embedding and distinguishes rings from other cycles.

| Invariant | Pristine | Rotated |
|---|---:|---:|
| $(V,E,F)$ | $(32,48,16)$ | $(32,48,16)$ |
| $V-E+F$ | 0 | 0 |
| Pentagons, hexagons, heptagons | 0, 16, 0 | 2, 12, 2 |
| Minimum monochromatic edges | 0 | 2 |
| Squared anticommutator norm in hopping units | 0 | 16 |
| $\operatorname{rank} Q$ | 31 | 32 |
| $\det Q$ | 0 | 231928233984 |
| $\operatorname{tr} A^5$ | 0 | 20 |

The two vertex-disjoint pentagons force at least two uncut edges, and
the original coloring attains two. The two heptagons share the central
edge. This gives the 5–7–7–5 defect. A spectrum symmetric about zero
would have zero odd moments. The nonzero fifth trace rules out even
accidental particle-hole pairing for this uniform real hopping example.

For $d=12,11$ the nonsingular matrices $dQ_{\rm rotated}-I$ have
respectively zero and one negative eigenvalues. Hence

$$
1/12 < \lambda_{\min}(Q_{\rm rotated}) < 1/11.
$$

* Python uses fraction-free elimination. At each shift all leading minors
  are nonzero. Consecutive minor ratios are the diagonal pivots of a
  symmetric congruence, so variations of signs starting at $+1$ count
  negative eigenvalues. At zero shift the leading minor of order 31 is
  positive in both cases.
* C splits the matrix into the two sectors of the commuting involution
  $(x,y,s)\mapsto(-x,-y,1-s)$. It computes power traces and Newton
  coefficients of $\det(tI+M)$ for each symmetric 16-dimensional block
  $M$. All roots are real. After dropping zero coefficients, sign variations
  count positive roots exactly by Descartes' rule applied at $t$ and $-t$
  (their variation counts sum to at most the degree after removing zero
  roots). Trailing zeros count nullity. Shifted determinants stay factored
  to avoid overflow.

These are finite-volume results. With one isolated defect on the infinite
sheet the alternating sign still fails around odd rings, but there is no
positive uniform spectral lower bound. Truncate the alternating vector to
a distant square of side $L$. Boundary edges cost $O(L)$ while its squared
norm grows as $L^2$, so the Rayleigh quotient tends to zero. For the pristine
infinite sheet the alternating pattern is a generalized zero mode
and fails to be square-summable.

## Which mechanical threshold applies?

These cases use illustrative inputs in consistent units. The linear in-plane
elasticity of an ideal hexagonal sheet is isotropic, as discussed by
[Cadelano et al.](https://arxiv.org/pdf/1006.0594#page=3). The anisotropic
case prescribes effective axial stiffness and directional fracture energies.
The isotropic case sets equal inputs on both axes as a control. Stress
denotes force per length in two dimensions. Strain bounds use the assumed
uniaxial law $\epsilon=\sigma/E_x$ in magnitude.

### Compression and the first ripple

Consider a simply supported rectangle under uniform axial compression
$N>0$, with zero transverse load. The linearized Föppl–von Kármán equation
at loss of stability is

$$
D_x w_{xxxx}+2H w_{xxyy}+D_y w_{yyyy}+K w+N w_{xx}=0.
$$

Here $D_x,D_y,H>0$ are orthotropic bending coefficients, with
$H=D_{12}+2D_{66}$. The plate axes coincide with material axes. Swap
$D_A,D_Z$ when the loaded direction changes. The optional linear restoring
force has stiffness $K\ge0$. The `buckle` calculation sets $K=0$.
The `wrinkle` calculation uses $K=k\pi^4/W^4$.

The simply supported sine modes
$\sin(j\pi x/L)\sin(l\pi y/W)$ diagonalize the linear problem, as in
[the plate buckling derivation](https://ocw.tudelft.nl/wp-content/uploads/Lecture_5_-_Buckling_2.pdf#page=28).
Substitution for integers $j,l\ge1$ gives

$$
\frac{N_{jl}}{\pi^2}=
\frac{D_x j^2}{L^2}+\frac{2Hl^2}{W^2}+
\frac{(D_y l^4+k)L^2}{j^2 W^4}.
$$

For each $j$ the minimum is at $l=1$. Write the remaining function as
$U_j=a j^2+b+c_0/j^2$. Its next difference has the sign of
$a j^2(j+1)^2-c_0$, which increases strictly. The first nonnegative
value locates the global minimum over **all** modes. Equality certifies
a tie. Python steps to that index and C brackets and bisects it.
For the minimum $U$ and the rational $\pi$ bounds below, the compressive
stress lies between $\pi_-^2 U$ and $\pi_+^2 U$. The strain endpoints
are those same numbers divided by $E_x$.

| [Directional plate](certificates/plate.cert) | Free $j$ | Free $U$ | Supported $j$ | Supported $U$ |
|---|---:|---:|---:|---:|
| Armchair | 3 | $193/64800$ | 4 | $77/14400$ |
| Zigzag | 2 | $11/3600$ | 3 | $193/25920$ |

The [isotropic plate](certificates/isotropic.cert) has tied supported modes
$j=1,2$ along both axes. The analysis ends at linear onset. Post-buckling
amplitude, thermal rippling and nonlinear constitutive response remain open.

### Tensile cleavage and shielding

In a separate wide-sheet Mode I test, both reference and defect cases
have a pre-crack of length $2c>0$. The reference has no bond rotation.
We use a scalar effective fracture modulus equal to the assumed axial
modulus $E_x$. Let $G$ be the reference critical energy release rate,
$\rho$ the retained fraction and $Y>0$ the stress-intensity factor
multiplier for geometry and shielding. Adopt

$$
K_I=Y\sigma\sqrt{\pi c},\qquad K_I^2/E_x=\rho G,\qquad
P=\pi\sigma_G^2=\frac{E_x\rho G}{cY^2}.
$$

This is a conditional Griffith calculation. [Zhang et al.](https://www.nature.com/articles/ncomms4782)
discuss pre-cracked graphene and possible shielding by Stone–Wales pairs.
The choices below are test assumptions. They are independent of the measured
or simulated behavior of any particular defect.

| Scenario | $\rho$ | $Y$ | $\sigma_G/\sigma_{\rm ref}$ |
|---|---:|---:|---:|
| Reference | 1 | 1 | 1 |
| Exposed rotation | $9/16$ | 1 | $3/4$ |
| Neutral rotation | $9/16$ | $3/4$ | 1 |
| Shielded rotation | $9/16$ | $1/2$ | $3/2$ |

With the other parameters fixed, weakening occurs exactly when $\rho<Y^2$.
The same 5–7–7–5 connectivity is compatible with all three orderings.
Topology supplies neither fracture energy nor shielding.

For $h=10^4$ the computed stress endpoints are
$\lfloor h\sqrt{P/\pi_+}\rfloor/h$ and
$(1+\lfloor h\sqrt{P/\pi_-}\rfloor)/h$.
Python takes integer square roots after flooring the radicand scaled by
$h^2$. C searches by comparing integer squares with cross-products.
Dividing both endpoints by $E_x$ bounds the Griffith strain.

**First tensile limit.** Against an independent strength cap $T$, the
transition half-length is $c_* = E_x\rho G/(\pi Y^2 T^2)$. Replacing
$\pi$ by $\pi_+$ and $\pi_-$ gives strict lower and upper bounds.
Cracks at or above the upper endpoint cleave first. Lengths at or below
the lower endpoint reach the cap first. Inside the bracket the checker
reports `overlap`. For the zigzag example with $c=4,T=8$, the reference
has $\pi\sigma_G^2=225$ and reaches the cap first. The exposed case has
$\pi\sigma_G^2=2025/16$ and cleaves first.

**Compression versus tension.** Compare separate peak tests at compressive
magnitude $p$ and tensile magnitude $rp$ as $p$ increases. For the supported
plate let $N_w$ be the wrinkle onset. The switching ratio is
$r_*=\min(T,\sigma_G)/N_w$. Use the low tensile endpoint over the high
compressive endpoint for the lower bound and vice versa. Below the bracket
wrinkling comes first, above it tension limits first. On the armchair
example $135<r_*<136$ for the reference and $101<r_*<102$ for the exposed
rotation. At $r=120$ the ordering therefore switches. This comparison
assumes no load history, fatigue or coupling of a crack to the buckling modes.

## Exact arithmetic

Use $\pi_-=333/106$ and $\pi_+=355/113$. Machin's identity follows by
doubling the tangent of $\arctan(1/5)$ twice to get $120/119$ and then
subtracting $\arctan(1/239)$ from the angle. The resulting tangent is
one in the first quadrant. For $S_j(b)=\sum_{i=0}^{j-1}(-1)^i/((2i+1)b^{2i+1})$
the alternating-series bounds and rational comparisons give

$$
\pi_- < 16S_4(5)-4S_3(239) < \pi <
16S_5(5)-4S_2(239) < \pi_+ .
$$

Python checks these inequalities between rational endpoints. C uses the
two fixed fractions. C reads only bounded unsigned header values and
compares computed claims digit by digit. Variable-size integer sums,
differences and products use overflow checks. Index arithmetic uses fixed
small dimensions. The signed 128-bit domain accommodates the tube bound
$1024B^5\le1024(3\cdot10^6)^5<2^{127}$.
For plates the first minimizing index is at most 6688, since
$j^2(j+1)^2\ge2000\cdot1000^4$ there. The graph size is fixed and both
shifted blocks are evaluated on every valid sheet replay.
