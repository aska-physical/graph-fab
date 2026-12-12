# graph-fab

Exact certificates for graphene tube geometry, a Stone–Wales bond rotation and
two continuum loading models. All numerical claims use integers or reduced
rational numbers. Factors of $\pi$ remain symbolic or have rational enclosures.

| Question | Certified example | Scope |
|---|---|---|
| Does an allowed momentum hit a Dirac point? | [$(9,3)$](certificates/tube-9-3.cert) does, [$(10,3)$](certificates/tube-10-3.cert) misses both | Equal nearest-neighbor hopping and an ideal periodic seam |
| Does curvature lift that crossing? | Doubling $(9,3)$ divides the leading gap by four. [$(10,10)$](certificates/tube-10-10.cert) has zero correction | Untwisted leading curvature approximation |
| What does one bond rotation change? | [32 atoms](certificates/sheet.cert), signless rank $31\to32$, frustration $0\to2$, $1/12<\lambda_{\min}(Q_{\rm rotated})<1/11$ | A connected $4\times4$ torus with one rotation per supercell |
| Which load is limiting? | [Directional example](certificates/plate.cert) and [isotropic control](certificates/isotropic.cert) bracket stress, strain, crack length and peak-load ratio | Simply supported plate and separate Mode I tensile tests with assumed material inputs |

[Derivations and counterexamples](THEORY.md) explain why a bipartite sheet can
be gapped and why the fracture threshold can decrease, stay fixed or increase
after a rotation. The calculations make no prediction of synthesis yield,
fabrication feasibility or measured strength.

## Reproduce

Use Linux, Python 3.10 or later, `sha256sum` and a C11 compiler with
`__int128`, checked arithmetic builtins and sanitizer runtimes. No packages,
network or accelerator are needed.

```sh
export CUDA_VISIBLE_DEVICES=""
sha256sum -c SHA256SUMS
python3 -I -B check.py
```

The runner checks the manifest, builds optimized and ASan+UBSan binaries in
a temporary directory, and compares the complete test output under `-I -B`,
`-I -O -B` and `-I -B -W error`. Each run exercises both binaries and the
Python verifier on identical bytes. A crash, diagnostic, wrong exit status or
wrong output fails the run. The suite includes single-field substitutions,
correlated false claims, omitted and repeated rows, invalid parameters and
noncanonical spellings of both valid and invalid evidence. Counts refer to
distinct input mutations. Peak per-process RSS is reported on stderr.

## Generate and check one certificate

```sh
python3 -I -B certify.py tube 9 3 > tube.cert
python3 -I -B certify.py verify < tube.cert
gcc -std=c11 -O3 -Wall -Wextra -Werror verify.c -o verify
./verify < tube.cert
python3 -I -B certify.py sheet | ./verify
python3 -I -B certify.py plate 120 60 2 5 2 24 320 300 2 3 4 8 | ./verify
```

Each verifier reads one certificate on stdin. `ACCEPT` exits 0 and `REJECT`
exits 1. The Python checker regenerates the unique byte string from the
header. The standalone [C checker](verify.c) derives the expected tokens
directly, with no Python calls, generated tables or fixture access. The header
defines the problem. To pin a particular specimen, also match its header or
use the manifest for the included examples.

## Format

The first line starts with `graphene-v1` followed by one of the input forms
below. Use ASCII, one space between tokens, one LF per line including the
last, and at most 4096 bytes. Integers are decimal with no leading zeroes,
plus sign or negative zero. Fractions use coprime integers and a positive
denominator greater than one. Booleans are `0` or `1`. Row order is fixed.

### `tube n m`

Use $1\le n\le1000$ and $0\le m\le n$ in the conventional symmetry sector.
The lattice constant $a$ is the primitive translation length.

| Row | Fields after the label, in order |
|---|---|
| `diameter2` | $\pi^2 d_t^2/a^2$, lower and upper bounds on $d_t^2/a^2$ |
| `geometry` | $\cos^2\theta$, $d_R$, signed primitive axial coordinates $u,v$, hexagons per repeat |
| `valleys` | Two seam exponents modulo three, ideal metallic flag, armchair flag, full ideal gap bounds in hopping units |
| `curvature` | $\cos^2(3\theta)$, $(E_{\rm curv}/(\gamma\pi^2))^2$ for this tube and its doubled indices. Both gaps are `na` outside the primary metallic class |

### `sheet`

| Row | Fields after the label, in order |
|---|---|
| `bloch` | Node norm squared, coefficients of $x^2,xy,y^2$ in the squared cone slope, Gram determinant, full gap for hoppings $(3,1,1)$ |
| `switch` | $u,v,a,b$ specifying replacement of $ua,vb$ by $ub,va$ |
| `pristine` and `rotated` | Vertex, edge and face counts, Euler characteristic, counts of 5-, 6- and 7-faces, bipartite flag, minimum uncut edges, squared anticommutator norm in hopping units, rank and determinant of $Q$, determinant of $A$, $\mathrm{tr}(A^5)$ |
| `ring` | Oriented odd face starting at its least vertex, one per row in lexicographic order |
| `sturm` | Two pairs of denominator $d$ and number of eigenvalues of rotated $Q$ strictly below $1/d$ |

### `plate L W DA DZ H k EA EZ GA GZ c cap`

All twelve inputs are integers in $[1,1000]$ in consistent units. $L,W$
are the plate length and width. $D_A,D_Z,H$ are bending coefficients and
$k=KW^4/\pi^4$ is the scaled foundation stiffness. $E_A,E_Z$ are effective
moduli and $G_A,G_Z$ are reference fracture energies. The independent
tensile test uses crack half-length $c$ and tensile stress cap `cap`.
Each axis block (`armchair` then `zigzag`) contains the following rows.

| Row | Fields after the label, in order |
|---|---|
| `buckle` and `wrinkle` | Two half-wave counts, tie with the next longitudinal mode, critical compressive load divided by $\pi^2$, load and strain bounds |
| `reference`, `exposed`, `neutral` and `shielded` | Retained fracture energy fraction, geometry factor, squared Griffith stress ratio, $\pi\sigma_G^2$, Griffith stress and strain bounds, transition half-length bounds, first tensile limit (`crack`, `cap` or `overlap`), tension/compression peak ratio bounds |

Each pair of bounds gives the lower endpoint first. A tie uses the smaller
mode index. An overlap leaves the tensile ordering unresolved.
