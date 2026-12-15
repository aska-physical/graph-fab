# Exact Rational Sturm-Habicht Spectral Certification

This study provides an exact rational spectral certifier for symmetric matrices arising in graph fabrication: combinatorial Laplacians, signless Laplacians, pin-jointed truss stiffness matrices, and parity-reduced periodic lattice blocks. Given a symmetric rational matrix $M \in \mathbb{Q}^{n \times n}$ ($1 \le n \le 16$) and a rational interval $(a, b] \subset \mathbb{Q}$, the certifier determines the exact number of eigenvalues in $(a, b)$, the exact multiplicities at the endpoints $a$ and $b$, the full multiplicity partition of the spectrum, and the global inertia $(n_+, n_-, n_0)$ without floating-point arithmetic.

Numerical eigensolvers in IEEE-754 binary64 arithmetic compute eigenvalues to roughly $10^{-16} \|M\|_2$, which is adequate when all eigenvalues sit at comparable scales. That margin breaks down on stiff-versus-soft assemblies, narrow mode clusters, or rational feasibility bounds placed close to a spectral edge. Replacing approximate eigenvalues with exact rational root counting removes rounding error from connectivity counts, positive-semidefiniteness checks, and spectral-gap enclosures.

## Independent Exact Oracles

Every matrix in the benchmark suite is checked by four distinct rational computations that share no intermediate spectral counts:

1. **Faddeev-LeVerrier, Sturm-Habicht, and Hankel minors.** The monic characteristic polynomial $p(t) = \det(tI - M)$ (the polynomial whose roots are the eigenvalues of $M$) is computed by Faddeev-LeVerrier recursion and verified entry-by-entry against the Cayley-Hamilton residual $B_n + c_n I = 0$. A regular Sturm-Habicht signed subresultant sequence (a scaled polynomial remainder chain whose sign variations at rational points count real roots) is then evaluated on each square-free layer obtained by peeling off $\gcd(p, p')$. The leading coefficients of the top chain are checked for exact equality against the leading principal minors of the Hankel matrix of Newton power sums $(m_{i+j})$, confirming that every root is real and fixing the count of distinct eigenvalues.
2. **Symmetric block-$LDL^\top$ Sylvester congruence.** Independently of any polynomial computation, the shifted matrices $M$, $M - aI$, and $M - bI$ are factored over $\mathbb{Q}$ as $P A P^\top = L D L^\top$ with $1\times 1$ and $2\times 2$ diagonal blocks in $D$. The reconstruction $P A P^\top = L D L^\top$ is checked entry-by-entry, and Sylvester's law of inertia yields the exact counts of positive, negative, and zero eigenvalues at $0$, $a$, and $b$.
3. **Shifted Descartes sign counts.** Expanding $p(t + a)$, $p(t + b)$, and $p(t)$ directly over $\mathbb{Q}$ gives exact sign-variation counts above and below each endpoint, which saturate to the degree $n$ whenever all roots are real.
4. **Hermite window localizer.** The symmetric Hankel quadratic form associated with the quadratic weight $(t - a)(b - t)$ over the Newton moments is factored by exact congruence. Its positive inertia must equal the exact number of distinct eigenvalues in the open interval $(a, b)$, and its nullity must equal $(n - d) + \mathbf{1}_{p(a)=0} + \mathbf{1}_{p(b)=0}$ where $d$ is the number of distinct roots.

An independent ISO C11 implementation (`sturm_habicht_oracle.c`) repeats the entire 83-case suite and all four oracles using fixed-capacity base-$2^{32}$ big integers, zero dynamic allocation (`malloc` is absent), zero floating-point types, and no `<math.h>`. Compiling with `-std=c11 -O3 -Wall -Wextra -Werror -pedantic` and with AddressSanitizer and UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`) produces byte-identical certificate output and matching SHA-256 digests against Python run in `-I -B`, `-I -O -B`, and `-I -B -W error` modes.

## Structural Findings on the 4x4 Honeycomb Torus

Applying the certifier to the $16\times 16$ inversion-parity blocks of the 32-site periodic honeycomb lattice before and after a single Stone-Wales bond switch (rotating one edge between two adjacent hexagons into a 5-7-7-5 pentagon-heptagon pair) establishes the following exact identities for both the signless Laplacian $Q = 3I + A$ and the combinatorial Laplacian $L = 3I - A$:

- **Even-parity invariance.** Both $Q|_{+1}$ and $L|_{+1}$ are entry-for-entry identical before and after the bond rotation, because the switched edges are exchanged by the lattice inversion and cancel identically in the $+1$ eigenspace.
- **Fourth-moment coincidence.** In the $-1$ parity sector, the pristine and rotated characteristic polynomials share identical coefficients $c_0, c_1, c_2, c_3, c_4$ (and hence identical trace moments $m_1$ through $m_4$). They first diverge at degree 5, with $\Delta c_5(Q|_{-1}) = -4$ and $\Delta c_5(L|_{-1}) = +4$, reflecting the emergence of pentagon walks of length 5.
- **Degeneracy lifting and signless gap.** The bond rotation increases the number of distinct eigenvalues in the $-1$ sector from 5 to 13. The pristine zero mode of $Q|_{-1}$ lifts strictly above zero and is enclosed in $(1/12, 1/11]$ and more tightly in $(17/200, 851/10000]$.
- **Fiedler gap drop.** Both graphs remain connected (`mult(0) = 1` in $L|_{+1}$ and `0` in $L|_{-1}$). On the pristine torus, the Fiedler value $\lambda_2(L)$ (the smallest positive Laplacian eigenvalue, which bounds graph cut resistance) equals $3 - \sqrt{5} \in (7639/10000, 764/1000]$ with total multiplicity 6 across both sectors. After the Stone-Wales defect, a single defect mode in $L|_{-1}$ drops the algebraic connectivity into $(6289/10000, 629/1000]$, a reduction of roughly 17.7 percent, while the 3 modes in $L|_{+1}$ remain unchanged.

The benchmark also includes the 5-node periodic and antiperiodic signed-cycle pair (`fab_signed_cycle_5_*`), whose trace moments $m_1, \dots, m_4$ agree identically (`10, 30, 100, 350`) before splitting at $m_5$ (`1250` versus `1270`), while their Sturm-Habicht counts over $(0, 12/25]$ separate immediately (`0` versus `2` modes).

## Exact Certification vs Floating-Point Eigensolvers

The diagnostic script `compare_float64.py` compares the exact certifier against a pure-Python IEEE-754 binary64 cyclic Jacobi eigensolver and, when NumPy is installed, against LAPACK `dsyevd` using a standard zero tolerance of $10^{-12}$.

On 7 of the 8 well-conditioned $4\times 4$ torus integer blocks, that $10^{-12}$ tolerance resolves floating-point zero-mode jitter cleanly. Even there, LAPACK shifts the exact zero eigenvalue of `torus_pristine_Q_minus` to a small positive floating-point value, causing the half-open interval $(0, 1]$ to count 4 eigenvalues instead of 3.

On the five high-contrast adversarial matrices, binary64 fails macroscopically even with the $10^{-12}$ zero tolerance:

| Case | Exact in binary64 | Exact `(n_neg, n_zero, N_(a,b])` | Binary64 Jacobi | LAPACK `dsyevd` | Failure mode |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `trap_exact64_psd_cliff` | yes | `(0, 1, 1)` | `(1, 0, 0)` | `(1, 0, 0)` | Spurious negative mode (`-0.0056`), misses `1000` in `(999.999, 1000.001]` |
| `trap_exact64_cluster_1000_1001` | yes | `(0, 1, 1)` | `(0, 0, 0)` | `(0, 0, 0)` | Loses zero mode (`+0.0302`), pushes `1000` past upper bound `1000` |
| `trap_ghost_negative_buckling` | no | `(1, 0, 1)` | `(0, 0, 0)` | `(0, 0, 0)` | Flips `-1e-10` buckling mode to `+3.9e-8` (false safe PSD) |
| `trap_clustered_modes_1e_10` | no | `(0, 0, 1)` | `(0, 0, 1)` | `(0, 0, 0)` | Drifts `{1, 1 + 1e-10}` by `~5e-8` (`500x` spacing) |
| `trap_weak_bridge_laplacian` | no | `(0, 1, 1)` | `(0, 2, 0)` | `(0, 2, 0)` | Collapses Fiedler mode `~1e-9` to `0.0` (false disconnection) |

The first two matrices (`trap_exact64_psd_cliff` and `trap_exact64_cluster_1000_1001`) are representable in IEEE-754 binary64 with zero input rounding error; the misclassifications arise solely inside floating-point orthogonal reduction when large stiff modes ($\sim 2^{48}$) mix with small modes (`0` and `1000`). The fifth matrix is a physical 4-node connected spring network combining stiff beams ($10^9$) with a soft bridge ($10^{-9}$), where both floating-point solvers report a disconnected graph while `certify_spectral_gap` proves connectivity (`mult(0) = 1`) and encloses the Fiedler eigenvalue in $(9\times 10^{-10}, 11\times 10^{-10}]$.

## Benchmark Coverage and Verification

The canonical certificate (`certificate.txt`) covers 83 exact symmetric rational cases:

- 8 inversion-parity blocks from the $4\times 4$ honeycomb torus (`Q` and `L`, pristine and Stone-Wales rotated)
- 8 fabrication Laplacians, pinned truss stiffness matrices (braced, sway mechanism, and buckled tangent stiffness), and signed cycles
- 5 high-contrast floating-point failure traps
- 50 deterministic LCG-generated matched random nulls (25 weighted graph Laplacians for $n \in [4, 8]$ and 25 dense symmetric rational matrices for $n \in [3, 6]$)
- 12 negative, degenerate, zero-diagonal, scalar, rank-1, and endpoint-hitting controls

`test_sturm_habicht.py` contains zero bare `assert` statements and exercises 37 semantic mutations (18 API and algebraic rejection mutants plus 19 certificate tamper mutants, 14 of which re-sign the trailing SHA-256 footer so only full exact recomputation kills them) against both Python and the compiled C11 verifier. All 37 mutations are killed in `-I -B`, `-I -O -B`, and `-I -B -W error` modes.

## Scope and Limitations

This certifier operates on small-to-moderate exact symmetric rational matrices up to dimension $n \le 16$ (or reduced symmetry blocks of larger periodic lattices). Because exact Faddeev-LeVerrier coefficients and Sturm-Habicht subresultant chains grow linearly in bit-width with dimension and input bit-length, the static C11 oracle fixes `MAX_LIMBS = 160` (5120 bits, failing closed on overflow) and targets dense blocks up to $16\times 16$ rather than large sparse finite-element meshes. Exact spectral bounds on discrete graph Laplacians and linearised stiffness matrices establish algebraic connectivity and stability of the model; they do not predict physical synthesis yield, nonlinear material failure, or experimental fracture strength.

## Reproduction

Run the complete local check from the repository root:

```sh
sh studies/sturm-habicht-spectral-cert/check.sh
```

The script checks source hygiene, compiles both `-O3 -pedantic` and ASan/UBSan C11 binaries into a temporary directory, verifies 5-way byte-identical parity with `certificate.txt`, runs the 37-mutant suite across all three Python `-I` modes against the C11 oracle, runs the floating-point drift comparison, verifies peak child RSS stays below 250 MiB, and validates `SHA256SUMS`.
