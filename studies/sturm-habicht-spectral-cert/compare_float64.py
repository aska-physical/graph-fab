"""Empirical comparison: exact-Q Sturm-Habicht vs IEEE-754 binary64 eigensolvers.

This script is strictly diagnostic and is NOT part of the exact certification path.
It runs a self-contained pure-Python IEEE-754 binary64 cyclic Jacobi solver (zero
external dependencies) and, when numpy is installed, LAPACK dsyevd via
numpy.linalg.eigvalsh, comparing both against the exact Sturm-Habicht certifier
on the five adversarial traps and the 4x4 honeycomb torus parity blocks.
"""

from __future__ import annotations

from fractions import Fraction
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import sturm_habicht as sh


def is_exact_binary64(q: Fraction) -> bool:
    """Return True iff rational q is represented with zero rounding error in IEEE-754 binary64."""
    if q == 0:
        return True
    den = q.denominator
    if (den & (den - 1)) != 0:
        return False
    num = abs(q.numerator)
    while (num & 1) == 0:
        num >>= 1
    if num.bit_length() > 53:
        return False
    return Fraction(float(q)) == q


def jacobi_eigvals_f64(M_q: list[list[Fraction]], max_sweeps: int = 80) -> list[float]:
    """Textbook symmetric IEEE-754 binary64 Jacobi eigensolver (pure stdlib)."""
    n = len(M_q)
    A = [[float(M_q[i][j]) for j in range(n)] for i in range(n)]
    for _ in range(max_sweeps * n * n):
        p, q = 0, 1
        max_off = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                v = abs(A[i][j])
                if v > max_off:
                    max_off = v
                    p, q = i, j
        if max_off == 0.0:
            break
        app = A[p][p]
        aqq = A[q][q]
        apq = A[p][q]
        scale = max(abs(app), abs(aqq), 1.0)
        if max_off <= 1e-16 * scale:
            break
        tau = (aqq - app) / (2.0 * apq)
        if tau >= 0.0:
            t = 1.0 / (tau + math.hypot(1.0, tau))
        else:
            t = -1.0 / (-tau + math.hypot(1.0, tau))
        c = 1.0 / math.hypot(1.0, t)
        s = t * c
        A[p][p] = app - t * apq
        A[q][q] = aqq + t * apq
        A[p][q] = 0.0
        A[q][p] = 0.0
        for r in range(n):
            if r != p and r != q:
                arp = A[r][p]
                arq = A[r][q]
                nrp = c * arp - s * arq
                nrq = s * arp + c * arq
                A[r][p] = nrp
                A[p][r] = nrp
                A[r][q] = nrq
                A[q][r] = nrq
    return sorted(A[i][i] for i in range(n))


def classify_f64(eigs: list[float], a: Fraction, b: Fraction, zero_tol: float = 1e-12) -> tuple[int, int, int]:
    """Count (n_neg, n_zero, half_open_count) using a standard 1e-12 zero tolerance."""
    af = float(a)
    bf = float(b)
    n_neg = sum(1 for v in eigs if v < -zero_tol)
    n_zero = sum(1 for v in eigs if abs(v) <= zero_tol)
    in_ab = sum(1 for v in eigs if af < v <= bf)
    return n_neg, n_zero, in_ab


def main() -> int:
    try:
        import numpy as np  # type: ignore[import-not-found]
    except ImportError:
        np = None

    suite = sh.build_benchmark_suite()
    targets = [row for row in suite if row[0] in ("trap", "torus")]

    print("Exact Sturm-Habicht vs IEEE-754 binary64 comparison (zero_tol=1e-12)")
    print(f"numpy available: {np is not None}")
    print("-" * 108)
    header = (
        f"{'case':32s} {'ex64':4s} "
        f"{'exact(neg,0,(a,b])':19s} {'jacobi(neg,0,(a,b])':20s}"
    )
    if np is not None:
        header += f" {'lapack(neg,0,(a,b])':20s}"
    header += " status"
    print(header)
    print("-" * 108)

    trap_failures = 0
    for group, name, M, a, b in targets:
        cert = sh.certify_spectral_interval(M, a, b)
        ex64 = all(is_exact_binary64(v) for row in M for v in row)
        e_jac = jacobi_eigvals_f64(M)
        j_cls = classify_f64(e_jac, a, b)
        ex_cls = (cert.n_neg, cert.n_zero, cert.total_half_open)

        mismatch = j_cls != ex_cls
        np_str = ""
        if np is not None:
            arr = np.array([[float(v) for v in row] for row in M], dtype=np.float64)
            e_np = sorted(float(v) for v in np.linalg.eigvalsh(arr))
            n_cls = classify_f64(e_np, a, b)
            np_str = f" {str(n_cls):20s}"
            mismatch = mismatch or (n_cls != ex_cls)

        if group == "trap" and mismatch:
            trap_failures += 1

        tag = "FLOAT64_DRIFT" if mismatch else "AGREE"
        print(
            f"{name:32s} {('yes' if ex64 else 'no'):4s} "
            f"{str(ex_cls):19s} {str(j_cls):20s}{np_str} {tag}"
        )

    print("-" * 108)
    print(f"Adversarial traps showing binary64 misclassification: {trap_failures}/5")
    return 0


if __name__ == "__main__":
    sys.exit(main())
