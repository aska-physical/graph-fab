"""Exact rational Sturm-Habicht, Hermite, Descartes, and Sylvester spectral certifier.

Zero floating-point arithmetic and zero bare asserts. Every spectral count,
multiplicity, and interval enclosure is cross-checked across four independent
exact-Q mechanisms:
  1. Faddeev-LeVerrier characteristic polynomial with full Cayley-Hamilton check
     plus exact Sturm-Habicht signed subresultant sequence with square-free peel
     and Hankel leading-minor equality (lc(S_j) == D_j).
  2. Exact rational symmetric Bunch-Kaufman block-LDL^T Sylvester congruence on
     M, M - a*I, and M - b*I with explicit reconstruction check P*A*P^T == L*D*L^T.
  3. Shifted Descartes rule of signs on p(t + a), p(t + b), and p(t) with
     real-rootedness saturation verification.
  4. Hermite window localizer form L_n = H_n((t - a)(b - t)) inertia check.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from math import gcd
import sys
from typing import Any, Sequence

MAX_DIM = 16
MAX_CERT_BYTES = 131072
LCG_MULT = 6364136223846793005
LCG_INC = 1442695040888963407
LCG_MASK = (1 << 64) - 1
LCG_SEED = 20261214


class CertError(ValueError):
    """Fail-closed exact certification error with structured code."""

    def __init__(self, code: str, detail: str) -> None:
        self.code = code
        self.detail = detail
        super().__init__(f"{code}: {detail}")


def require_cert(condition: bool, code: str, detail: str) -> None:
    if not condition:
        raise CertError(code, detail)


def parse_strict_int(value: Any, *, min_value: int | None = None, max_value: int | None = None) -> int:
    if isinstance(value, bool):
        raise CertError("BOOL_NOT_INT", "boolean value rejected where strict integer required")
    if isinstance(value, int):
        out = value
    elif isinstance(value, str):
        s = value
        require_cert(len(s) > 0 and s.isascii(), "BAD_INT_STR", "empty or non-ASCII integer string")
        neg = s[0] == "-"
        body = s[1:] if neg else s
        require_cert(len(body) > 0 and body.isdecimal(), "BAD_INT_DIGITS", f"invalid integer literal {s!r}")
        require_cert(len(body) == 1 or body[0] != "0", "LEADING_ZERO", f"leading zero in {s!r}")
        if neg:
            require_cert(body != "0", "NEGATIVE_ZERO", "negative zero rejected")
        out = -int(body) if neg else int(body)
    else:
        raise CertError("BAD_INT_TYPE", f"expected strict int, got {type(value).__name__}")
    if min_value is not None:
        require_cert(out >= min_value, "INT_TOO_SMALL", f"{out} < {min_value}")
    if max_value is not None:
        require_cert(out <= max_value, "INT_TOO_LARGE", f"{out} > {max_value}")
    return out


def parse_strict_fraction(value: Any) -> Fraction:
    if isinstance(value, bool):
        raise CertError("BOOL_NOT_FRAC", "boolean value rejected where rational required")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value, 1)
    if isinstance(value, str):
        s = value
        require_cert(len(s) > 0 and s.isascii(), "BAD_FRAC_STR", "empty or non-ASCII fraction string")
        require_cert(" " not in s and "\t" not in s and "\n" not in s and "\r" not in s,
                     "FRAC_WHITESPACE", "whitespace inside rational literal")
        if "/" in s:
            parts = s.split("/")
            require_cert(len(parts) == 2, "FRAC_SLASHES", f"malformed fraction {s!r}")
            num = parse_strict_int(parts[0])
            den = parse_strict_int(parts[1], min_value=2)
            require_cert(gcd(abs(num), den) == 1, "FRAC_NOT_REDUCED", f"non-coprime fraction {s!r}")
            return Fraction(num, den)
        num = parse_strict_int(s)
        return Fraction(num, 1)
    raise CertError("BAD_FRAC_TYPE", f"expected exact rational, got {type(value).__name__}")


def frac_to_str(x: Fraction) -> str:
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def parse_symmetric_matrix(M_raw: Any, *, max_dim: int = MAX_DIM) -> list[list[Fraction]]:
    require_cert(isinstance(M_raw, (list, tuple)) and len(M_raw) > 0,
                 "EMPTY_MATRIX", "matrix must be a non-empty sequence of rows")
    n = len(M_raw)
    require_cert(1 <= n <= max_dim, "DIM_OUT_OF_RANGE", f"dimension {n} outside [1, {max_dim}]")
    M: list[list[Fraction]] = []
    for i, row in enumerate(M_raw):
        require_cert(isinstance(row, (list, tuple)) and len(row) == n,
                     "MATRIX_NOT_SQUARE", f"row {i} has wrong length")
        M.append([parse_strict_fraction(v) for v in row])
    for i in range(n):
        for j in range(i + 1, n):
            require_cert(M[i][j] == M[j][i], "MATRIX_NOT_SYMMETRIC",
                         f"asymmetry at ({i},{j}): {M[i][j]} != {M[j][i]}")
    return M


# ------------------------------------------------------------------------------
# Exact univariate Q[t] polynomial arithmetic (descending degree)
# ------------------------------------------------------------------------------

def _poly_trim(p: list[Fraction]) -> list[Fraction]:
    i = 0
    while i < len(p) - 1 and p[i] == 0:
        i += 1
    return p[i:]


def _poly_monic(p: list[Fraction]) -> list[Fraction]:
    p = _poly_trim(p)
    if p[0] == 0:
        return [Fraction(0)]
    lead = p[0]
    return [c / lead for c in p]


def _poly_deriv(p: list[Fraction]) -> list[Fraction]:
    deg = len(p) - 1
    if deg <= 0:
        return [Fraction(0)]
    return [p[i] * Fraction(deg - i) for i in range(deg)]


def _poly_divmod(a: list[Fraction], b: list[Fraction]) -> tuple[list[Fraction], list[Fraction]]:
    a = _poly_trim(a)
    b = _poly_trim(b)
    require_cert(b != [Fraction(0)], "POLY_DIV_ZERO", "polynomial division by zero")
    if len(a) < len(b):
        return [Fraction(0)], a
    rem = a[:]
    deg_b = len(b) - 1
    lead_b = b[0]
    quot = [Fraction(0)] * (len(a) - len(b) + 1)
    for i in range(len(quot)):
        coef = rem[i] / lead_b
        quot[i] = coef
        if coef != 0:
            for j in range(deg_b + 1):
                rem[i + j] -= coef * b[j]
    return _poly_trim(quot), _poly_trim(rem)


def _poly_eval(p: list[Fraction], x: Fraction) -> Fraction:
    val = Fraction(0)
    for c in p:
        val = val * x + c
    return val


def _sign_changes_nonzero(seq: Sequence[Fraction]) -> int:
    nz = [x for x in seq if x != 0]
    return sum(1 for u, v in zip(nz, nz[1:]) if (u > 0) != (v > 0))


# ------------------------------------------------------------------------------
# Oracle 1: Faddeev-LeVerrier + Cayley-Hamilton + Sturm-Habicht + Hankel
# ------------------------------------------------------------------------------

def _mat_mul(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    n = len(A)
    z = Fraction(0)
    out = [[z] * n for _ in range(n)]
    for i in range(n):
        row_i = out[i]
        a_i = A[i]
        for k in range(n):
            aik = a_i[k]
            if aik != 0:
                b_k = B[k]
                for j in range(n):
                    bkj = b_k[j]
                    if bkj != 0:
                        row_i[j] += aik * bkj
    return out


def characteristic_polynomial(M: list[list[Fraction]]) -> tuple[Fraction, ...]:
    """Monic det(t*I - M) via Faddeev-LeVerrier with full Cayley-Hamilton check."""
    n = len(M)
    coeffs: list[Fraction] = [Fraction(1)]
    B = [row[:] for row in M]
    tr = sum((B[i][i] for i in range(n)), Fraction(0))
    coeffs.append(-tr)
    for k in range(2, n + 1):
        shifted = [row[:] for row in B]
        ck_prev = coeffs[-1]
        for i in range(n):
            shifted[i][i] += ck_prev
        B = _mat_mul(M, shifted)
        tr = sum((B[i][i] for i in range(n)), Fraction(0))
        coeffs.append(-tr / Fraction(k))

    # Full Cayley-Hamilton residual check: B_n + c_n * I == 0
    cn = coeffs[-1]
    for i in range(n):
        for j in range(n):
            res = B[i][j] + (cn if i == j else Fraction(0))
            require_cert(res == 0, "CAYLEY_HAMILTON_FAIL", f"nonzero residual at ({i},{j})")
    return tuple(coeffs)


def newton_moments(p: Sequence[Fraction]) -> list[Fraction]:
    n = len(p) - 1
    m = [Fraction(n)]
    for j in range(1, 2 * n + 1):
        total = j * p[j] if j <= n else Fraction(0)
        for h in range(1, min(n + 1, j)):
            total += p[h] * m[j - h]
        m.append(-total)
    return m


def hankel_leading_minors(m: Sequence[Fraction], size: int, offset: int = 0) -> list[Fraction]:
    """Successive positive leading minors of H_size = (m[i+j+offset]), starting at 1."""
    g = [[m[i + j + offset] for j in range(size)] for i in range(size)]
    minors = [Fraction(1)]
    for i in range(size):
        pivot = g[i][i]
        if pivot == 0:
            require_cert(
                all(g[r][c] == 0 for r in range(i, size) for c in range(i, size)),
                "HANKEL_NOT_FLAT",
                "nonzero residual beyond zero Gram pivot",
            )
            break
        require_cert(pivot > 0, "HANKEL_NOT_PSD", "negative Gram pivot on real spectrum")
        minors.append(minors[-1] * pivot)
        for j in range(i + 1, size):
            factor = g[j][i] / pivot
            if factor != 0:
                for h in range(i + 1, size):
                    g[j][h] -= factor * g[i][h]
    return minors


def habicht_chain(p: Sequence[Fraction]) -> list[list[Fraction]]:
    """Regular signed Sturm-Habicht subresultant chain of a monic real-rooted p."""
    p0 = list(p)
    require_cert(len(p0) >= 2 and p0[0] == 1, "HABICHT_NOT_MONIC", "expected monic poly deg >= 1")
    chain: list[list[Fraction]] = [p0, _poly_deriv(p0)]
    while len(chain[-1]) > 1:
        u, v = chain[-2], chain[-1]
        _, rem = _poly_divmod(u, v)
        if rem == [Fraction(0)]:
            break
        require_cert(
            len(rem) == len(v) - 1 and rem[0] < 0,
            "HABICHT_NON_REGULAR",
            "expected regular interlacing (non-real root or degenerate step)",
        )
        scale = (v[0] / u[0]) ** 2
        chain.append([-scale * c for c in rem])
    return chain


def _variation_one_sided(chain: list[list[Fraction]], x: Fraction, side: int) -> int:
    signs: list[Fraction] = []
    for poly in chain:
        factor = 1
        cur = poly
        val = _poly_eval(cur, x)
        while val == 0:
            factor *= side
            cur = _poly_deriv(cur)
            require_cert(cur != [Fraction(0)], "ZERO_POLY_IN_CHAIN", "identically zero polynomial")
            val = _poly_eval(cur, x)
        signs.append(val if factor > 0 else -val)
    return _sign_changes_nonzero(signs)


def _variation_inf(chain: list[list[Fraction]], sign_inf: int) -> int:
    signs: list[Fraction] = []
    for poly in chain:
        deg = len(poly) - 1
        lead = poly[0]
        if sign_inf < 0 and (deg % 2 == 1):
            signs.append(-lead)
        else:
            signs.append(lead)
    return _sign_changes_nonzero(signs)


def sturm_habicht_interval(
    p: Sequence[Fraction], a: Fraction, b: Fraction
) -> tuple[int, int, int, int, int, int, int, int, list[Fraction], tuple[tuple[int, int], ...]]:
    """Exact root counts on (a, b), endpoints a, b, and global inertia via square-free peel."""
    require_cert(a < b, "INTERVAL_ORDER", "expected a < b")
    distinct_total = 0
    distinct_open = 0
    total_open = 0
    mult_left = 0
    mult_right = 0
    n_neg = 0
    n_zero = 0
    n_pos = 0
    leading: list[Fraction] = []

    layer_distinct: list[int] = []
    cur = list(p)
    while len(cur) > 1:
        ch = habicht_chain(cur)
        deg_cur = len(cur) - 1
        deg_gcd = len(ch[-1]) - 1
        d_layer = deg_cur - deg_gcd
        layer_distinct.append(d_layer)

        v_a_plus = _variation_one_sided(ch, a, 1)
        v_b_minus = _variation_one_sided(ch, b, -1)
        inside = v_a_plus - v_b_minus
        require_cert(inside >= 0, "NEGATIVE_INTERVAL_COUNT", "negative Sturm variation drop")

        v_neg_inf = _variation_inf(ch, -1)
        v_zero_minus = _variation_one_sided(ch, Fraction(0), -1)
        v_zero_plus = _variation_one_sided(ch, Fraction(0), 1)
        v_pos_inf = _variation_inf(ch, 1)
        neg_layer = v_neg_inf - v_zero_minus
        pos_layer = v_zero_plus - v_pos_inf
        zero_layer = 1 if _poly_eval(ch[0], Fraction(0)) == 0 else 0
        require_cert(
            neg_layer >= 0 and pos_layer >= 0 and neg_layer + zero_layer + pos_layer == d_layer,
            "STURM_GLOBAL_MISMATCH",
            "Sturm global count != distinct root count in layer",
        )

        if not leading:
            distinct_total = d_layer
            distinct_open = inside
            leading = [poly[0] for poly in ch]

        total_open += inside
        if _poly_eval(ch[0], a) == 0:
            mult_left += 1
        if _poly_eval(ch[0], b) == 0:
            mult_right += 1
        n_neg += neg_layer
        n_zero += zero_layer
        n_pos += pos_layer

        cur = _poly_monic(ch[-1])

    # Layer k counts distinct roots with multiplicity >= k + 1.
    # Number of distinct roots with exact multiplicity m is layer[m-1] - layer[m].
    mult_spec: list[tuple[int, int]] = []
    for idx, d_cnt in enumerate(layer_distinct):
        nxt = layer_distinct[idx + 1] if idx + 1 < len(layer_distinct) else 0
        exact_m = d_cnt - nxt
        if exact_m > 0:
            mult_spec.append((idx + 1, exact_m))

    require_cert(
        n_neg + n_zero + n_pos == len(p) - 1,
        "STURM_DEGREE_MISMATCH",
        "sum of global root counts != degree",
    )
    return (
        distinct_total,
        distinct_open,
        total_open,
        mult_left,
        mult_right,
        n_pos,
        n_neg,
        n_zero,
        leading,
        tuple(mult_spec),
    )


# ------------------------------------------------------------------------------
# Oracle 2: Exact rational Bunch-Kaufman block-LDL^T Sylvester congruence
# (ZERO shared polynomial code!)
# ------------------------------------------------------------------------------

def sylvester_inertia_pldl(M: list[list[Fraction]]) -> tuple[int, int, int]:
    """Compute exact inertia (n_pos, n_neg, n_zero) via P*M*P^T = L*D*L^T and verify identity."""
    n = len(M)
    A = [row[:] for row in M]
    perm = list(range(n))
    z = Fraction(0)
    one = Fraction(1)
    L = [[one if i == j else z for j in range(n)] for i in range(n)]
    D = [[z] * n for _ in range(n)]

    def swap_rc(i1: int, i2: int, k_cur: int) -> None:
        if i1 == i2:
            return
        perm[i1], perm[i2] = perm[i2], perm[i1]
        A[i1], A[i2] = A[i2], A[i1]
        for row in A:
            row[i1], row[i2] = row[i2], row[i1]
        for c in range(k_cur):
            L[i1][c], L[i2][c] = L[i2][c], L[i1][c]

    k = 0
    while k < n:
        best_i = -1
        best_abs = z
        for i in range(k, n):
            av = abs(A[i][i])
            if av > best_abs:
                best_abs = av
                best_i = i

        if best_i >= 0:
            swap_rc(k, best_i, k)
            piv = A[k][k]
            D[k][k] = piv
            for i in range(k + 1, n):
                L[i][k] = A[i][k] / piv
            for i in range(k + 1, n):
                lik = L[i][k]
                if lik != 0:
                    for j in range(k + 1, n):
                        A[i][j] -= lik * A[k][j]
            k += 1
            continue

        found_i = -1
        found_j = -1
        for i in range(k, n):
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    found_i, found_j = i, j
                    break
            if found_i >= 0:
                break

        if found_i < 0:
            break

        swap_rc(k, found_i, k)
        swap_rc(k + 1, found_j, k)

        b = A[k][k + 1]
        D[k][k] = z
        D[k][k + 1] = b
        D[k + 1][k] = b
        D[k + 1][k + 1] = z
        for i in range(k + 2, n):
            L[i][k] = A[i][k + 1] / b
            L[i][k + 1] = A[i][k] / b
        for i in range(k + 2, n):
            l0 = L[i][k]
            l1 = L[i][k + 1]
            for j in range(k + 2, n):
                A[i][j] -= l0 * A[k][j] + l1 * A[k + 1][j]
        k += 2

    # Explicitly verify P*M*P^T == L*D*L^T
    LD = _mat_mul(L, D)
    LT = [[L[j][i] for j in range(n)] for i in range(n)]
    LDLT = _mat_mul(LD, LT)
    for i in range(n):
        pi = perm[i]
        for j in range(n):
            require_cert(
                M[pi][perm[j]] == LDLT[i][j],
                "SYLVESTER_RECON_FAIL",
                f"P*M*P^T != L*D*L^T at ({i},{j})",
            )

    # Read exact inertia of block-diagonal D
    n_pos = n_neg = n_zero = 0
    i = 0
    while i < n:
        if i + 1 < n and D[i][i + 1] != 0:
            a0 = D[i][i]
            b0 = D[i][i + 1]
            c0 = D[i + 1][i + 1]
            det = a0 * c0 - b0 * b0
            tr = a0 + c0
            if det < 0:
                n_pos += 1
                n_neg += 1
            elif det > 0:
                if tr > 0:
                    n_pos += 2
                else:
                    n_neg += 2
            else:
                if tr > 0:
                    n_pos += 1
                    n_zero += 1
                else:
                    n_neg += 1
                    n_zero += 1
            i += 2
        else:
            d0 = D[i][i]
            if d0 > 0:
                n_pos += 1
            elif d0 < 0:
                n_neg += 1
            else:
                n_zero += 1
            i += 1
    require_cert(n_pos + n_neg + n_zero == n, "SYLVESTER_SUM_FAIL", "inertia sum != n")
    return (n_pos, n_neg, n_zero)


def _shift_matrix(M: list[list[Fraction]], x: Fraction) -> list[list[Fraction]]:
    n = len(M)
    out = [row[:] for row in M]
    for i in range(n):
        out[i][i] -= x
    return out


# ------------------------------------------------------------------------------
# Oracle 3: Shifted Descartes rule of signs on p(t + x)
# ------------------------------------------------------------------------------

def descartes_above(p: Sequence[Fraction], x: Fraction) -> tuple[int, int, int]:
    """Return (above_x, below_x, at_x) for real-rooted monic p via p(t + x)."""
    n = len(p) - 1
    # shifted[j] = coeff of t^j in p(t + x)
    shifted = [Fraction(0)] * (n + 1)
    shifted[0] = p[0]
    for i in range(1, n + 1):
        for j in range(i, 0, -1):
            shifted[j] = shifted[j - 1] + x * shifted[j]
        shifted[0] = p[i] + x * shifted[0]
    # Convert to descending order [t^n, ..., t^0]
    desc = list(reversed(shifted))
    at_x = 0
    while len(desc) > 1 and desc[-1] == 0:
        desc.pop()
        at_x += 1
    above_x = _sign_changes_nonzero(desc)
    # p(-t + x): flip odd powers of t
    deg_rem = len(desc) - 1
    alt = [c if ((deg_rem - idx) % 2 == 0) else -c for idx, c in enumerate(desc)]
    below_x = _sign_changes_nonzero(alt)
    require_cert(
        above_x + below_x + at_x == n,
        "DESCARTES_NOT_REAL_ROOTED",
        f"Descartes counts {above_x}+{below_x}+{at_x} != {n}",
    )
    return (above_x, below_x, at_x)


# ------------------------------------------------------------------------------
# Combined Multi-Oracle Spectral Interval Certificate
# ------------------------------------------------------------------------------

@dataclass(frozen=True)
class SpectralIntervalCert:
    dim: int
    a: Fraction
    b: Fraction
    charpoly: tuple[Fraction, ...]
    distinct_total: int
    distinct_open: int
    total_open: int
    mult_left: int
    mult_right: int
    total_half_open: int
    total_closed: int
    n_pos: int
    n_neg: int
    n_zero: int
    multiplicity_spectrum: tuple[tuple[int, int], ...]
    habicht_hankel_exact: bool
    hermite_window_inertia: tuple[int, int, int]
    charpoly_sha256_prefix: str


def certify_spectral_interval(M_raw: Any, a_raw: Any, b_raw: Any) -> SpectralIntervalCert:
    """Certify exact eigenvalue counts on (a, b] and (a, b) via 4 independent exact-Q oracles."""
    M = parse_symmetric_matrix(M_raw)
    a = parse_strict_fraction(a_raw)
    b = parse_strict_fraction(b_raw)
    require_cert(a < b, "INTERVAL_ORDER", f"expected a < b, got {a} >= {b}")
    n = len(M)

    # Oracle 1: Faddeev-LeVerrier + Cayley-Hamilton + Sturm-Habicht + Hankel minors
    p = characteristic_polynomial(M)
    m = newton_moments(p)
    (
        distinct_total,
        distinct_open,
        total_open,
        mult_left,
        mult_right,
        n_pos,
        n_neg,
        n_zero,
        leading,
        mult_spec,
    ) = sturm_habicht_interval(p, a, b)
    hankel_minors = hankel_leading_minors(m, n + 1, 0)
    require_cert(
        hankel_minors == leading,
        "HABICHT_HANKEL_MISMATCH",
        "Sturm-Habicht principal coefficients != Hankel leading minors",
    )
    require_cert(len(hankel_minors) - 1 == distinct_total, "HANKEL_RANK_MISMATCH", "Hankel rank != distinct")

    total_half_open = total_open + mult_right
    total_closed = mult_left + total_open + mult_right

    # Oracle 2: Independent exact rational Sylvester congruence on M, M - aI, M - bI
    syl_0 = sylvester_inertia_pldl(M)
    syl_a = sylvester_inertia_pldl(_shift_matrix(M, a))
    syl_b = sylvester_inertia_pldl(_shift_matrix(M, b))
    require_cert(syl_0 == (n_pos, n_neg, n_zero), "SYLVESTER_GLOBAL_DISAGREE",
                 f"Sylvester {syl_0} != Sturm {(n_pos, n_neg, n_zero)}")
    require_cert(syl_a[2] == mult_left, "SYLVESTER_LEFT_DISAGREE",
                 f"Sylvester mult_left {syl_a[2]} != Sturm {mult_left}")
    require_cert(syl_b[2] == mult_right, "SYLVESTER_RIGHT_DISAGREE",
                 f"Sylvester mult_right {syl_b[2]} != Sturm {mult_right}")
    syl_half_open = syl_a[0] - syl_b[0]
    syl_open = syl_a[0] - syl_b[0] - syl_b[2]
    require_cert(syl_half_open == total_half_open, "SYLVESTER_HALF_OPEN_DISAGREE",
                 f"Sylvester (a,b] {syl_half_open} != Sturm {total_half_open}")
    require_cert(syl_open == total_open, "SYLVESTER_OPEN_DISAGREE",
                 f"Sylvester (a,b) {syl_open} != Sturm {total_open}")

    # Oracle 3: Shifted Descartes rule of signs on p(t+a), p(t+b), p(t)
    da_pos, da_neg, da_at = descartes_above(p, a)
    db_pos, db_neg, db_at = descartes_above(p, b)
    d0_pos, d0_neg, d0_at = descartes_above(p, Fraction(0))
    require_cert((d0_pos, d0_neg, d0_at) == (n_pos, n_neg, n_zero), "DESCARTES_GLOBAL_DISAGREE",
                 "Descartes global inertia != Sturm")
    require_cert(da_at == mult_left and db_at == mult_right, "DESCARTES_ENDPOINT_DISAGREE",
                 "Descartes endpoint multiplicities != Sturm")
    require_cert(da_pos - db_pos == total_half_open, "DESCARTES_HALF_OPEN_DISAGREE",
                 "Descartes (a,b] != Sturm")
    require_cert(da_pos - db_pos - db_at == total_open, "DESCARTES_OPEN_DISAGREE",
                 "Descartes (a,b) != Sturm")

    # Oracle 4: Hermite window localizer form L_n = H_n((t-a)(b-t))
    ab_sum = a + b
    ab_prod = a * b
    win_vals = [ab_sum * m[r + 1] - ab_prod * m[r] - m[r + 2] for r in range(2 * n - 1)]
    L_win = [[win_vals[i + j] for j in range(n)] for i in range(n)]
    win_inertia = sylvester_inertia_pldl(L_win)
    expected_win_zero = (n - distinct_total) + (1 if mult_left > 0 else 0) + (1 if mult_right > 0 else 0)
    require_cert(
        win_inertia[0] == distinct_open and win_inertia[2] == expected_win_zero,
        "HERMITE_WINDOW_DISAGREE",
        f"Hermite window {win_inertia} disagrees with distinct_open={distinct_open}, zero={expected_win_zero}",
    )

    p_str = " ".join(frac_to_str(c) for c in p)
    p_hash = sha256(p_str.encode("ascii")).hexdigest()[:16]

    return SpectralIntervalCert(
        dim=n,
        a=a,
        b=b,
        charpoly=p,
        distinct_total=distinct_total,
        distinct_open=distinct_open,
        total_open=total_open,
        mult_left=mult_left,
        mult_right=mult_right,
        total_half_open=total_half_open,
        total_closed=total_closed,
        n_pos=n_pos,
        n_neg=n_neg,
        n_zero=n_zero,
        multiplicity_spectrum=mult_spec,
        habicht_hankel_exact=True,
        hermite_window_inertia=win_inertia,
        charpoly_sha256_prefix=p_hash,
    )


def certify_spectral_gap(
    M_raw: Any, g_lo_raw: Any, g_hi_raw: Any
) -> tuple[SpectralIntervalCert, SpectralIntervalCert]:
    """Certify PSD, exact zero-mode multiplicity, strict lower gap > g_lo, and mode in (g_lo, g_hi]."""
    g_lo = parse_strict_fraction(g_lo_raw)
    g_hi = parse_strict_fraction(g_hi_raw)
    require_cert(0 < g_lo < g_hi, "GAP_BOUNDS_ORDER", "expected 0 < g_lo < g_hi")
    c_zero = certify_spectral_interval(M_raw, Fraction(0), g_lo)
    require_cert(c_zero.n_neg == 0, "GAP_MATRIX_NOT_PSD", f"found {c_zero.n_neg} negative eigenvalues")
    require_cert(c_zero.total_half_open == 0, "GAP_LOWER_VIOLATED",
                 f"found {c_zero.total_half_open} eigenvalues in (0, {g_lo}]")
    c_band = certify_spectral_interval(M_raw, g_lo, g_hi)
    require_cert(c_band.total_half_open >= 1, "GAP_UPPER_EMPTY",
                 f"no eigenvalue found in ({g_lo}, {g_hi}]")
    return c_zero, c_band


# ------------------------------------------------------------------------------
# Benchmark Matrix Constructors (mirrored identically in sturm_habicht_oracle.c)
# ------------------------------------------------------------------------------

def _honeycomb_4x4() -> list[list[int]]:
    def site(x: int, y: int, s: int) -> int:
        return 2 * ((x % 4) + 4 * (y % 4)) + s

    rot: list[list[int]] = []
    for y in range(4):
        for x in range(4):
            rot.append([site(x, y, 1), site(x - 1, y, 1), site(x, y - 1, 1)])
            rot.append([site(x, y, 0), site(x + 1, y, 0), site(x, y + 1, 0)])
    return rot


def _rotate_stone_wales(pristine: list[list[int]]) -> list[list[int]]:
    g = [row[:] for row in pristine]
    left = g[0][1]
    right = g[1][1]
    i = g[left].index(0)
    j = g[right].index(1)
    g[left][i] = 1
    g[right][j] = 0
    g[0][1] = g[0][2]
    g[1][1] = g[1][2]
    g[0][2] = right
    g[1][2] = left
    return g


def torus_parity_block(rotated: bool, scale: int, shift: int, sign: int) -> list[list[Fraction]]:
    g = _honeycomb_4x4()
    if rotated:
        g = _rotate_stone_wales(g)
    cells = 16

    def site(x: int, y: int, s: int) -> int:
        return 2 * ((x % 4) + 4 * (y % 4)) + s

    mate = [site(-(i % 4), -(i // 4), 1) for i in range(cells)]
    M: list[list[Fraction]] = []
    for i in range(cells):
        row: list[Fraction] = []
        for j in range(cells):
            same = 1 if (2 * j) in g[2 * i] else 0
            cross = 1 if mate[j] in g[2 * i] else 0
            same_m = 1 if mate[j] in g[mate[i]] else 0
            cross_m = 1 if (2 * j) in g[mate[i]] else 0
            require_cert(same == same_m and cross == cross_m, "TORUS_INV_FAIL", "inversion check failed")
            val = scale * (same + sign * cross) + (shift if i == j else 0)
            row.append(Fraction(val, 1))
        M.append(row)
    return M


def _laplacian_from_edges(n: int, edges: Sequence[tuple[int, int, Fraction]]) -> list[list[Fraction]]:
    z = Fraction(0)
    L = [[z] * n for _ in range(n)]
    for u, v, w in edges:
        L[u][u] += w
        L[v][v] += w
        L[u][v] -= w
        L[v][u] -= w
    return L


def _householder_conj(v: Sequence[int], diag: Sequence[Fraction]) -> list[list[Fraction]]:
    n = len(v)
    denom = sum(x * x for x in v)
    Q = [[(Fraction(1) if i == j else Fraction(0)) - Fraction(2 * v[i] * v[j], denom)
          for j in range(n)] for i in range(n)]
    D = [[diag[i] if i == j else Fraction(0) for j in range(n)] for i in range(n)]
    return _mat_mul(_mat_mul(Q, D), Q)


def _truss_stiffness(n_dof: int, bars: Sequence[tuple[Sequence[Fraction], Fraction]]) -> list[list[Fraction]]:
    z = Fraction(0)
    K = [[z] * n_dof for _ in range(n_dof)]
    for bvec, k_bar in bars:
        for i in range(n_dof):
            if bvec[i] != 0:
                for j in range(n_dof):
                    if bvec[j] != 0:
                        K[i][j] += k_bar * bvec[i] * bvec[j]
    return K


def _signed_cycle(n: int, antiperiodic: bool) -> list[list[Fraction]]:
    z = Fraction(0)
    M = [[z] * n for _ in range(n)]
    for i in range(n):
        M[i][i] = Fraction(2)
        nxt = (i + 1) % n
        val = Fraction(1) if (antiperiodic and i == n - 1) else Fraction(-1)
        M[i][nxt] = val
        M[nxt][i] = val
    return M


def build_benchmark_suite() -> list[tuple[str, str, list[list[Fraction]], Fraction, Fraction]]:
    """Return the exact deterministic 83-case benchmark suite: (group, name, M, a, b)."""
    cases: list[tuple[str, str, list[list[Fraction]], Fraction, Fraction]] = []

    # 1. graph-fab 4x4 honeycomb torus (8 parity-sector blocks: Q=3I+A and L=3I-A)
    cases.append(("torus", "torus_pristine_Q_minus", torus_parity_block(False, 1, 3, -1), Fraction(0), Fraction(1)))
    cases.append(("torus", "torus_pristine_Q_plus", torus_parity_block(False, 1, 3, 1), Fraction(0), Fraction(1)))
    cases.append(("torus", "torus_rotated_Q_minus", torus_parity_block(True, 1, 3, -1), Fraction(1, 12), Fraction(1, 11)))
    cases.append(("torus", "torus_rotated_Q_plus", torus_parity_block(True, 1, 3, 1), Fraction(0), Fraction(1)))
    cases.append(("torus", "torus_pristine_L_minus", torus_parity_block(False, -1, 3, -1), Fraction(7639, 10000), Fraction(764, 1000)))
    cases.append(("torus", "torus_pristine_L_plus", torus_parity_block(False, -1, 3, 1), Fraction(7639, 10000), Fraction(764, 1000)))
    cases.append(("torus", "torus_rotated_L_minus", torus_parity_block(True, -1, 3, -1), Fraction(6289, 10000), Fraction(629, 1000)))
    cases.append(("torus", "torus_rotated_L_plus", torus_parity_block(True, -1, 3, 1), Fraction(7639, 10000), Fraction(764, 1000)))

    # 2. Fabrication graph Laplacians, truss stiffness matrices, and signed cycles (8 cases)
    # 8-node 2x4 fabrication ladder: edges along two rails + 4 rungs, Fiedler = 2 - sqrt(2) in (585/1000, 586/1000]
    ladder_edges = [
        (0, 1, Fraction(1)), (1, 2, Fraction(1)), (2, 3, Fraction(1)),
        (4, 5, Fraction(1)), (5, 6, Fraction(1)), (6, 7, Fraction(1)),
        (0, 4, Fraction(1)), (1, 5, Fraction(1)), (2, 6, Fraction(1)), (3, 7, Fraction(1)),
    ]
    cases.append(("fab", "fab_ladder_8", _laplacian_from_edges(8, ladder_edges), Fraction(585, 1000), Fraction(586, 1000)))

    # Disconnected 2-component 6-node patch (K_3 U K_3)
    disc_edges = [
        (0, 1, Fraction(1)), (1, 2, Fraction(1)), (0, 2, Fraction(1)),
        (3, 4, Fraction(1)), (4, 5, Fraction(1)), (3, 5, Fraction(1)),
    ]
    cases.append(("fab", "fab_disconnected_2comp_6", _laplacian_from_edges(6, disc_edges), Fraction(0), Fraction(3)))

    # 4-DOF 2D pinned square bay (bottom two joints pinned; top two joints have DOFs u2,v2,u3,v3)
    # Bars: left vertical (0,1,0,0), right vertical (0,0,0,1), top horizontal (-1,0,1,0),
    # diagonal from bottom-left to top-right (0,0,1,1) with factor 1/2 (unit length sqrt(2), k=EA/L)
    braced_bars = [
        ([Fraction(0), Fraction(1), Fraction(0), Fraction(0)], Fraction(4)),
        ([Fraction(0), Fraction(0), Fraction(0), Fraction(1)], Fraction(4)),
        ([Fraction(-1), Fraction(0), Fraction(1), Fraction(0)], Fraction(4)),
        ([Fraction(0), Fraction(0), Fraction(1), Fraction(1)], Fraction(1)),
        ([Fraction(1), Fraction(-1), Fraction(0), Fraction(0)], Fraction(1)),
    ]
    K_braced = _truss_stiffness(4, braced_bars)
    cases.append(("fab", "fab_braced_truss_4", K_braced, Fraction(0), Fraction(2)))

    # Under-braced 4-DOF square frame (no diagonals -> sway mechanism u2=u3, v2=v3=0 => mult(0)=1!)
    unbraced_bars = braced_bars[:3]
    K_unbraced = _truss_stiffness(4, unbraced_bars)
    cases.append(("fab", "fab_mechanism_frame_4", K_unbraced, Fraction(0), Fraction(4)))

    # Buckled pre-stressed tangent stiffness K_T = K_braced - P*G (with P=6 destabilizing sway)
    K_buckled = [row[:] for row in K_braced]
    K_buckled[0][0] -= Fraction(6)
    K_buckled[2][2] -= Fraction(6)
    cases.append(("fab", "fab_buckled_frame_4", K_buckled, Fraction(-10), Fraction(0)))

    # Pristine 6-ring Laplacian C_6: eigs {0, 1, 1, 3, 3, 4}
    c6_edges = [(i, (i + 1) % 6, Fraction(1)) for i in range(6)]
    cases.append(("fab", "fab_c6_ring_6", _laplacian_from_edges(6, c6_edges), Fraction(0), Fraction(1)))

    # Signed-cycle 5x5 moment-ambiguity pair (same m_1..m_4 = 10,30,100,350; split on (0, 12/25))
    cases.append(("fab", "fab_signed_cycle_5_periodic", _signed_cycle(5, False), Fraction(0), Fraction(12, 25)))
    cases.append(("fab", "fab_signed_cycle_5_antiperiodic", _signed_cycle(5, True), Fraction(0), Fraction(12, 25)))

    # 3. Adversarial Float64 Traps (5 cases)
    # Trap 1: 100% binary64-exact 5x5 PSD matrix where BOTH LAPACK and Jacobi get false negative & miss 1000
    M_ex64_f = _householder_conj(
        [1, 1, 1, 1, 2],
        [Fraction(0), Fraction(1000), Fraction(1000) + Fraction(1, 2), Fraction(1 << 47), Fraction((1 << 48) - (1 << 46))],
    )
    cases.append(("trap", "trap_exact64_psd_cliff", M_ex64_f, Fraction(999999, 1000), Fraction(1000001, 1000)))

    # Trap 2: 100% binary64-exact 5x5 matrix where LAPACK loses zero mode and pushes 1000 out of (999, 1000]
    M_ex64_c = _householder_conj(
        [1, 1, 1, 1, 2],
        [Fraction(0), Fraction(1000), Fraction(1001), Fraction((1 << 48) - (1 << 46)), Fraction(1 << 48)],
    )
    cases.append(("trap", "trap_exact64_cluster_1000_1001", M_ex64_c, Fraction(999), Fraction(1000)))

    # Trap 3: Hidden tiny negative buckling mode -10^-10 masked by 2*10^9 stiff modes
    M_ghost = _householder_conj(
        [1, 2, 3, 1],
        [Fraction(-1, 10**10), Fraction(1), Fraction(10**9), Fraction(2 * 10**9)],
    )
    cases.append(("trap", "trap_ghost_negative_buckling", M_ghost, Fraction(-1), Fraction(0)))

    # Trap 4: Distinct clustered modes {1, 1 + 10^-10} separated cleanly by narrow rational window
    M_clust = _householder_conj(
        [1, 2, 3, 1],
        [Fraction(1), Fraction(1) + Fraction(1, 10**10), Fraction(10**9), Fraction(10**9 + 1)],
    )
    cases.append(("trap", "trap_clustered_modes_1e_10", M_clust,
                  Fraction(1) - Fraction(1, 10**11), Fraction(1) + Fraction(5, 10**11)))

    # Trap 5: High-contrast physical 4-node connected spring Laplacian (10^9 beams + 10^-9 hinge)
    W_stiff = Fraction(10**9)
    w_hinge = Fraction(1, 10**9)
    L_weak = _laplacian_from_edges(4, [(0, 1, W_stiff), (2, 3, W_stiff), (0, 2, w_hinge)])
    cases.append(("trap", "trap_weak_bridge_laplacian", L_weak, Fraction(0), Fraction(1, 10**8)))

    # 4. Matched Random Nulls (50 cases: 25 Laplacians + 25 symmetric rational) + 12 Negative/Degenerate Controls
    state = LCG_SEED

    def next_u64() -> int:
        nonlocal state
        state = (LCG_MULT * state + LCG_INC) & LCG_MASK
        return state

    def next_int(lo: int, hi: int) -> int:
        span = hi - lo + 1
        return lo + ((next_u64() >> 16) % span)

    # 25 random weighted graph Laplacians (n in 4..8)
    for idx in range(25):
        n = 4 + (idx % 5)
        edges: list[tuple[int, int, Fraction]] = []
        for u in range(n):
            for v in range(u + 1, n):
                r = next_int(0, 9)
                if r < 4:
                    w_num = next_int(1, 4)
                    w_den = 1 if (idx % 3 != 0) else 2
                    edges.append((u, v, Fraction(w_num, w_den)))
        L_rand = _laplacian_from_edges(n, edges)
        a_num = next_int(0, 3)
        width = next_int(1, 6)
        a_q = Fraction(a_num, 2)
        b_q = Fraction(a_num + width, 2)
        cases.append(("null_lap", f"null_lap_{idx:02d}_n{n}", L_rand, a_q, b_q))

    # 25 random dense symmetric rational matrices (n in 3..6)
    for idx in range(25):
        n = 3 + (idx % 4)
        M_rand = [[Fraction(0)] * n for _ in range(n)]
        den = 1 if (idx % 2 == 0) else 2
        for i in range(n):
            for j in range(i, n):
                val = Fraction(next_int(-3, 3), den)
                M_rand[i][j] = val
                M_rand[j][i] = val
        a_num = next_int(-4, 1)
        width = next_int(1, 5)
        cases.append(("null_sym", f"null_sym_{idx:02d}_n{n}", M_rand, Fraction(a_num, 2), Fraction(a_num + width, 2)))

    # 12 explicit negative / degenerate / zero-diagonal / endpoint-hitting controls
    cases.append(("ctrl", "ctrl_zero_diag_2x2_indef",
                  [[Fraction(0), Fraction(3)], [Fraction(3), Fraction(0)]], Fraction(-4), Fraction(0)))
    cases.append(("ctrl", "ctrl_zero_diag_4x4_indef",
                  [[Fraction(0), Fraction(1), Fraction(2), Fraction(-1)],
                   [Fraction(1), Fraction(0), Fraction(0), Fraction(2)],
                   [Fraction(2), Fraction(0), Fraction(0), Fraction(1)],
                   [Fraction(-1), Fraction(2), Fraction(1), Fraction(0)]], Fraction(-2), Fraction(2)))
    k4_edges = [(u, v, Fraction(1)) for u in range(4) for v in range(u + 1, 4)]
    L_k4 = _laplacian_from_edges(4, k4_edges)
    M_negdef = [[-L_k4[i][j] - (Fraction(1) if i == j else Fraction(0)) for j in range(4)] for i in range(4)]
    cases.append(("ctrl", "ctrl_neg_definite_4", M_negdef, Fraction(-6), Fraction(0)))
    cases.append(("ctrl", "ctrl_scalar_mult_5",
                  [[Fraction(2) if i == j else Fraction(0) for j in range(5)] for i in range(5)], Fraction(1), Fraction(2)))
    cases.append(("ctrl", "ctrl_zero_matrix_4",
                  [[Fraction(0) for _ in range(4)] for _ in range(4)], Fraction(-1), Fraction(1)))
    v_r1 = [Fraction(1), Fraction(2), Fraction(-1), Fraction(1)]
    M_r1 = [[v_r1[i] * v_r1[j] for j in range(4)] for i in range(4)]
    cases.append(("ctrl", "ctrl_rank1_projector_4", M_r1, Fraction(0), Fraction(7)))
    M_ep_both = _householder_conj([1, 1, 1, 1], [Fraction(1), Fraction(2), Fraction(3), Fraction(4)])
    cases.append(("ctrl", "ctrl_endpoint_both_4", M_ep_both, Fraction(1), Fraction(4)))
    M_ep_r2 = _householder_conj([1, 1, 1, 1], [Fraction(0), Fraction(2), Fraction(3), Fraction(3)])
    cases.append(("ctrl", "ctrl_endpoint_mult2_right", M_ep_r2, Fraction(1), Fraction(3)))
    M_ep_l2 = _householder_conj([1, 1, 1, 1], [Fraction(1), Fraction(1), Fraction(2), Fraction(5)])
    cases.append(("ctrl", "ctrl_endpoint_mult2_left", M_ep_l2, Fraction(1), Fraction(4)))
    # 5x5 symmetric tridiagonal Wilkinson-style matrix (diag=[2,1,0,1,2], offdiag=1)
    M_wilk = [[Fraction(0)] * 5 for _ in range(5)]
    w_diag = [2, 1, 0, 1, 2]
    for i in range(5):
        M_wilk[i][i] = Fraction(w_diag[i])
        if i + 1 < 5:
            M_wilk[i][i + 1] = Fraction(1)
            M_wilk[i + 1][i] = Fraction(1)
    cases.append(("ctrl", "ctrl_wilkinson_tridiag_5", M_wilk, Fraction(0), Fraction(3)))
    L_c6_shift = _shift_matrix(_laplacian_from_edges(6, c6_edges), Fraction(3, 2))
    cases.append(("ctrl", "ctrl_nonpsd_c6_shifted", L_c6_shift, Fraction(-2), Fraction(1)))
    k6_edges = [(u, v, Fraction(1)) for u in range(6) for v in range(u + 1, 6)]
    cases.append(("ctrl", "ctrl_complete_k6_mult5", _laplacian_from_edges(6, k6_edges), Fraction(0), Fraction(6)))

    return cases


def emit_canonical_certificate() -> bytes:
    """Compute the full 83-case multi-oracle certificate and return canonical ASCII bytes."""
    suite = build_benchmark_suite()
    lines: list[str] = ["graph-fab-sturm-v1"]
    group_counts: dict[str, int] = {}

    torus_polys: dict[str, tuple[Fraction, ...]] = {}
    torus_blocks: dict[str, list[list[Fraction]]] = {}

    for group, name, M, a, b in suite:
        cert = certify_spectral_interval(M, a, b)
        group_counts[group] = group_counts.get(group, 0) + 1
        if group == "torus":
            torus_polys[name] = cert.charpoly
            torus_blocks[name] = M
        mspec = ",".join(f"{m}x{cnt}" for m, cnt in cert.multiplicity_spectrum)
        line = (
            f"case {group} {name} {cert.dim} {frac_to_str(cert.a)} {frac_to_str(cert.b)}"
            f" {cert.distinct_total} {cert.distinct_open} {cert.total_open}"
            f" {cert.mult_left} {cert.mult_right} {cert.total_half_open} {cert.total_closed}"
            f" {cert.n_pos} {cert.n_neg} {cert.n_zero}"
            f" {cert.hermite_window_inertia[0]} {cert.hermite_window_inertia[1]} {cert.hermite_window_inertia[2]}"
            f" {int(cert.habicht_hankel_exact)} {mspec} {cert.charpoly_sha256_prefix}"
        )
        lines.append(line)

    # Verify exact torus structural theorems and spectral-gap enclosures
    q_plus_eq = int(torus_blocks["torus_pristine_Q_plus"] == torus_blocks["torus_rotated_Q_plus"])
    l_plus_eq = int(torus_blocks["torus_pristine_L_plus"] == torus_blocks["torus_rotated_L_plus"])
    require_cert(q_plus_eq == 1 and l_plus_eq == 1, "TORUS_PLUS_SECTOR_BROKEN", "+1 sector must be invariant")

    p_pqm = torus_polys["torus_pristine_Q_minus"]
    p_rqm = torus_polys["torus_rotated_Q_minus"]
    p_plm = torus_polys["torus_pristine_L_minus"]
    p_rlm = torus_polys["torus_rotated_L_minus"]
    q_c0_4_eq = int(p_pqm[:5] == p_rqm[:5])
    l_c0_4_eq = int(p_plm[:5] == p_rlm[:5])
    delta_c5_q = p_rqm[5] - p_pqm[5]
    delta_c5_l = p_rlm[5] - p_plm[5]
    require_cert(
        q_c0_4_eq == 1 and l_c0_4_eq == 1 and delta_c5_q == -4 and delta_c5_l == 4,
        "TORUS_MOMENT_SEPARATION_FAIL",
        "unexpected c_0..c_5 separation on 4x4 Stone-Wales torus",
    )

    # Exact tighter Q_rot gap bracket and L_pris vs L_rot Fiedler gap brackets
    _, q_rot_tight = certify_spectral_gap(torus_blocks["torus_rotated_Q_minus"], Fraction(17, 200), Fraction(851, 10000))
    _, l_pris_m = certify_spectral_gap(torus_blocks["torus_pristine_L_minus"], Fraction(7639, 10000), Fraction(764, 1000))
    _, l_pris_p = certify_spectral_gap(torus_blocks["torus_pristine_L_plus"], Fraction(7639, 10000), Fraction(764, 1000))
    _, l_rot_m = certify_spectral_gap(torus_blocks["torus_rotated_L_minus"], Fraction(6289, 10000), Fraction(629, 1000))
    _, l_rot_p = certify_spectral_gap(torus_blocks["torus_rotated_L_plus"], Fraction(7639, 10000), Fraction(764, 1000))
    _, lap_weak_gap = certify_spectral_gap(
        _laplacian_from_edges(4, [(0, 1, Fraction(10**9)), (2, 3, Fraction(10**9)), (0, 2, Fraction(1, 10**9))]),
        Fraction(9, 10**10),
        Fraction(11, 10**10),
    )

    lines.append(
        f"torus_invariants {q_plus_eq} {l_plus_eq} {q_c0_4_eq} {l_c0_4_eq}"
        f" {frac_to_str(delta_c5_q)} {frac_to_str(delta_c5_l)}"
        f" {q_rot_tight.total_half_open}"
        f" {l_pris_m.total_half_open + l_pris_p.total_half_open}"
        f" {l_rot_m.total_half_open} {l_rot_p.total_half_open}"
        f" {lap_weak_gap.total_half_open}"
    )

    # Moment-ambiguity signed-cycle 5x5 witness (m_1..m_4 identical, m_5 separates by +20)
    m_per = newton_moments(characteristic_polynomial(_signed_cycle(5, False)))
    m_anti = newton_moments(characteristic_polynomial(_signed_cycle(5, True)))
    require_cert(m_per[:5] == m_anti[:5] and m_anti[5] - m_per[5] == 20,
                 "SIGNED_CYCLE_MOMENT_FAIL", "expected m_1..m_4 match and m_5 diff +20")
    lines.append(
        "signed_cycle_5 "
        + " ".join(frac_to_str(m_per[i]) for i in range(1, 6))
        + " "
        + frac_to_str(m_anti[5])
    )

    lines.append(
        f"summary total={len(suite)}"
        f" torus={group_counts.get('torus', 0)}"
        f" fab={group_counts.get('fab', 0)}"
        f" trap={group_counts.get('trap', 0)}"
        f" null_lap={group_counts.get('null_lap', 0)}"
        f" null_sym={group_counts.get('null_sym', 0)}"
        f" ctrl={group_counts.get('ctrl', 0)}"
    )

    body = ("\n".join(lines) + "\n").encode("ascii")
    body_sha = sha256(body).hexdigest()
    return body + f"sha256 {body_sha}\n".encode("ascii")


def verify_canonical_certificate(data: bytes) -> bool:
    """Strictly verify canonical ASCII certificate bytes against fresh exact recomputation."""
    if type(data) is not bytes or not (0 < len(data) <= MAX_CERT_BYTES):
        return False
    if b"\r" in data or b"\x00" in data:
        return False
    try:
        expected = emit_canonical_certificate()
    except CertError:
        return False
    return data == expected


def main(args: Sequence[str]) -> int:
    if args == ["--emit"]:
        sys.stdout.buffer.write(emit_canonical_certificate())
        return 0
    if args == ["--verify"]:
        data = sys.stdin.buffer.read(MAX_CERT_BYTES + 1)
        if verify_canonical_certificate(data):
            sys.stdout.write("ACCEPT\n")
            return 0
        sys.stdout.write("REJECT\n")
        return 1
    sys.stderr.write("usage: sturm_habicht.py [--emit | --verify]\n")
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
