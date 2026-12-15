"""Verification and semantic mutation suite for the Sturm-Habicht spectral certifier.

Zero bare asserts: every check raises TestFailure explicitly so `-I -O -B`
executes every single guard and mutation test identically to `-I -B`.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import sturm_habicht as sh


class TestFailure(RuntimeError):
    """Explicit failure raised when a verification or mutation test fails."""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise TestFailure(msg)


def expect_cert_error(fn, expected_code: str, label: str) -> None:
    try:
        fn()
    except sh.CertError as exc:
        if exc.code != expected_code:
            raise TestFailure(f"{label}: expected {expected_code}, got {exc.code} ({exc})") from exc
        return
    raise TestFailure(f"{label}: expected CertError({expected_code}), but succeeded")


def run_unit_checks() -> None:
    # 1x1 edge case
    c1 = sh.certify_spectral_interval([[Fraction(3, 2)]], Fraction(1), Fraction(2))
    require(c1.distinct_total == 1 and c1.total_open == 1 and c1.n_pos == 1, "1x1 open count failed")
    c1_ep = sh.certify_spectral_interval([[Fraction(2)]], Fraction(1), Fraction(2))
    require(c1_ep.mult_right == 1 and c1_ep.total_half_open == 1 and c1_ep.total_open == 0, "1x1 endpoint failed")

    # Torus Stone-Wales exact spectral-gap bounds
    q_rot = sh.torus_parity_block(True, 1, 3, -1)
    c0, cb = sh.certify_spectral_gap(q_rot, Fraction(1, 12), Fraction(1, 11))
    require(c0.n_zero == 0 and c0.n_neg == 0 and cb.total_half_open == 1, "torus Q_rot (1/12, 1/11] failed")

    l_pris_m = sh.torus_parity_block(False, -1, 3, -1)
    l_pris_p = sh.torus_parity_block(False, -1, 3, 1)
    l_rot_m = sh.torus_parity_block(True, -1, 3, -1)
    l_rot_p = sh.torus_parity_block(True, -1, 3, 1)
    c_pm0, c_pmb = sh.certify_spectral_gap(l_pris_m, Fraction(7639, 10000), Fraction(764, 1000))
    c_pp0, c_ppb = sh.certify_spectral_gap(l_pris_p, Fraction(7639, 10000), Fraction(764, 1000))
    c_rm0, c_rmb = sh.certify_spectral_gap(l_rot_m, Fraction(6289, 10000), Fraction(629, 1000))
    c_rp0, c_rpb = sh.certify_spectral_gap(l_rot_p, Fraction(7639, 10000), Fraction(764, 1000))
    require(c_pm0.n_zero == 0 and c_pp0.n_zero == 1, "pristine torus connectivity zero-mode sector failed")
    require(c_rm0.n_zero == 0 and c_rp0.n_zero == 1, "rotated torus connectivity zero-mode sector failed")
    require(c_pmb.total_half_open == 3 and c_ppb.total_half_open == 3, "pristine torus Fiedler multiplicity failed")
    require(c_rmb.total_half_open == 1 and c_rpb.total_half_open == 3, "rotated torus Fiedler split failed")

    # 8-node fabrication ladder Fiedler gap: 2 - sqrt(2) in (585/1000, 586/1000]
    ladder = sh._laplacian_from_edges(8, [
        (0, 1, Fraction(1)), (1, 2, Fraction(1)), (2, 3, Fraction(1)),
        (4, 5, Fraction(1)), (5, 6, Fraction(1)), (6, 7, Fraction(1)),
        (0, 4, Fraction(1)), (1, 5, Fraction(1)), (2, 6, Fraction(1)), (3, 7, Fraction(1)),
    ])
    cl0, clb = sh.certify_spectral_gap(ladder, Fraction(585, 1000), Fraction(586, 1000))
    require(cl0.n_zero == 1 and clb.total_half_open == 1, "ladder Fiedler gap failed")

    # Parse strict valid strings
    c_str = sh.certify_spectral_interval([["2", "-1/2"], ["-1/2", "3"]], "0", "4")
    require(c_str.total_open == 2 and c_str.n_pos == 2, "strict string parsing failed")


def run_api_mutations() -> int:
    """Run 18 non-tautological semantic mutations against the Python certification API."""
    killed = 0

    # M01: asymmetric matrix
    expect_cert_error(
        lambda: sh.certify_spectral_interval([[1, 2], [0, 1]], 0, 3),
        "MATRIX_NOT_SYMMETRIC", "M01_asymmetric",
    )
    killed += 1

    # M02: inverted interval a > b
    expect_cert_error(
        lambda: sh.certify_spectral_interval([[1, 0], [0, 2]], 3, 1),
        "INTERVAL_ORDER", "M02_inverted_interval",
    )
    killed += 1

    # M03: degenerate interval a == b
    expect_cert_error(
        lambda: sh.certify_spectral_interval([[1, 0], [0, 2]], 1, 1),
        "INTERVAL_ORDER", "M03_equal_endpoints",
    )
    killed += 1

    # M04: float entry in matrix
    expect_cert_error(
        lambda: sh.certify_spectral_interval([[1.0, 0], [0, 2]], 0, 3),
        "BAD_FRAC_TYPE", "M04_float_matrix",
    )
    killed += 1

    # M05: float bound
    expect_cert_error(
        lambda: sh.certify_spectral_interval([[1, 0], [0, 2]], 0.5, 3),
        "BAD_FRAC_TYPE", "M05_float_bound",
    )
    killed += 1

    # M06: bool in matrix
    expect_cert_error(
        lambda: sh.certify_spectral_interval([[True, 0], [0, 2]], 0, 3),
        "BOOL_NOT_FRAC", "M06_bool_matrix",
    )
    killed += 1

    # M07: bool bound
    expect_cert_error(
        lambda: sh.certify_spectral_interval([[1, 0], [0, 2]], False, 3),
        "BOOL_NOT_FRAC", "M07_bool_bound",
    )
    killed += 1

    # M08: unreduced rational string
    expect_cert_error(
        lambda: sh.certify_spectral_interval([["2/4"]], 0, 2),
        "FRAC_NOT_REDUCED", "M08_unreduced_frac",
    )
    killed += 1

    # M09: leading zero string
    expect_cert_error(
        lambda: sh.certify_spectral_interval([["01"]], 0, 2),
        "LEADING_ZERO", "M09_leading_zero",
    )
    killed += 1

    # M10: unit denominator string "3/1"
    expect_cert_error(
        lambda: sh.certify_spectral_interval([["3/1"]], 0, 4),
        "INT_TOO_SMALL", "M10_unit_denom",
    )
    killed += 1

    # M11: negative zero string "-0"
    expect_cert_error(
        lambda: sh.certify_spectral_interval([["-0"]], -1, 1),
        "NEGATIVE_ZERO", "M11_neg_zero",
    )
    killed += 1

    # M12: non-square matrix
    expect_cert_error(
        lambda: sh.certify_spectral_interval([[1, 0, 0], [0, 1]], 0, 2),
        "MATRIX_NOT_SQUARE", "M12_non_square",
    )
    killed += 1

    # M13: dim > MAX_DIM (17x17)
    big = [[1 if i == j else 0 for j in range(17)] for i in range(17)]
    expect_cert_error(
        lambda: sh.certify_spectral_interval(big, 0, 2),
        "DIM_OUT_OF_RANGE", "M13_dim_17",
    )
    killed += 1

    # M14: gap certification on buckled non-PSD stiffness matrix
    expect_cert_error(
        lambda: sh.certify_spectral_gap([[-1, 0], [0, 4]], Fraction(1, 2), Fraction(5)),
        "GAP_MATRIX_NOT_PSD", "M14_gap_non_psd",
    )
    killed += 1

    # M15: gap lower bound violated (eigenvalue inside (0, g_lo])
    expect_cert_error(
        lambda: sh.certify_spectral_gap([[0, 0], [0, 1]], Fraction(1), Fraction(2)),
        "GAP_LOWER_VIOLATED", "M15_gap_lower_violated",
    )
    killed += 1

    # M16: gap upper window empty (no eigenvalue in (g_lo, g_hi])
    expect_cert_error(
        lambda: sh.certify_spectral_gap([[0, 0], [0, 5]], Fraction(1), Fraction(2)),
        "GAP_UPPER_EMPTY", "M16_gap_upper_empty",
    )
    killed += 1

    # M17: non-real-rooted polynomials rejected by Sturm-Habicht, Hankel, and Descartes
    # (a) (t - 1)(t^2 + 1) saturates Descartes (3 + 0 == 3) yet fails Sturm-Habicht & Hankel
    p_sat = [Fraction(1), Fraction(-1), Fraction(1), Fraction(-1)]
    expect_cert_error(lambda: sh.habicht_chain(p_sat), "HABICHT_NON_REGULAR", "M17a_complex_habicht")
    m_sat = sh.newton_moments(p_sat)
    expect_cert_error(
        lambda: sh.hankel_leading_minors(m_sat, 4, 0),
        "HANKEL_NOT_PSD", "M17b_complex_hankel",
    )
    # (b) t^2 + 1 fails Sturm-Habicht, Hankel, AND Descartes
    p_quad = [Fraction(1), Fraction(0), Fraction(1)]
    expect_cert_error(lambda: sh.habicht_chain(p_quad), "HABICHT_NON_REGULAR", "M17c_quad_habicht")
    expect_cert_error(
        lambda: sh.descartes_above(p_quad, Fraction(0)),
        "DESCARTES_NOT_REAL_ROOTED", "M17d_quad_descartes",
    )
    killed += 1

    # M18: gap bounds order g_lo <= 0 or g_lo >= g_hi rejected
    expect_cert_error(
        lambda: sh.certify_spectral_gap([[0, 0], [0, 2]], Fraction(0), Fraction(3)),
        "GAP_BOUNDS_ORDER", "M18_gap_zero_lower",
    )
    killed += 1

    return killed


def _replace_once(text: str, old: str, new: str, label: str) -> bytes:
    require(old in text, f"{label}: target snippet not found in canonical certificate")
    mutated = text.replace(old, new, 1)
    require(mutated != text, f"{label}: mutation was a no-op")
    return mutated.encode("ascii")


def _resign_body(mutated_full: bytes, label: str) -> bytes:
    """Recompute trailing sha256 line so semantic mutants defeat any hash-only verifier."""
    lines = mutated_full.splitlines(keepends=True)
    require(len(lines) >= 2 and lines[-1].startswith(b"sha256 "), f"{label}: missing sha256 footer")
    body = b"".join(lines[:-1])
    digest = hashlib.sha256(body).hexdigest().encode("ascii")
    return body + b"sha256 " + digest + b"\n"


def build_cert_mutants(canonical: bytes) -> list[tuple[str, bytes]]:
    """Construct 19 non-tautological certificate mutants (12 re-signed semantic + 7 framing)."""
    text = canonical.decode("ascii")
    lines = text.splitlines(keepends=True)

    def edit_case(case_name: str, field_idx: int, new_val: str, label: str) -> bytes:
        out = []
        hit = False
        for ln in lines:
            parts = ln.rstrip("\n").split(" ")
            if len(parts) > field_idx and parts[0] == "case" and parts[2] == case_name:
                require(parts[field_idx] != new_val, f"{label}: no-op edit")
                parts[field_idx] = new_val
                out.append(" ".join(parts) + "\n")
                hit = True
            else:
                out.append(ln)
        require(hit, f"{label}: case {case_name} not found")
        return _resign_body("".join(out).encode("ascii"), label)

    mutants: list[tuple[str, bytes]] = [
        ("C01_torus_Q_rot_half_open", edit_case("torus_rotated_Q_minus", 11, "0", "C01")),
        ("C02_torus_Q_rot_distinct", edit_case("torus_rotated_Q_minus", 6, "12", "C02")),
        ("C03_trap1_false_neg", edit_case("trap_exact64_psd_cliff", 14, "1", "C03")),
        ("C04_trap3_false_psd", edit_case("trap_ghost_negative_buckling", 14, "0", "C04")),
        ("C05_trap5_false_disconn", edit_case("trap_weak_bridge_laplacian", 15, "2", "C05")),
        ("C06_ctrl_mult_right", edit_case("ctrl_endpoint_mult2_right", 10, "1", "C06")),
        ("C07_ctrl_mult_left", edit_case("ctrl_endpoint_mult2_left", 9, "1", "C07")),
        ("C08_habicht_hankel_flag", edit_case("fab_ladder_8", 19, "0", "C08")),
        ("C09_charpoly_hash_tamper", edit_case("fab_ladder_8", 21, "0000000000000000", "C09")),
        ("C10_torus_delta_c5", _resign_body(_replace_once(text, "torus_invariants 1 1 1 1 -4 4", "torus_invariants 1 1 1 1 0 4", "C10"), "C10")),
        ("C11_signed_cycle_m5", _resign_body(_replace_once(text, "signed_cycle_5 10 30 100 350 1250 1270", "signed_cycle_5 10 30 100 350 1250 1250", "C11"), "C11")),
        ("C12_header_version", _resign_body(_replace_once(text, "graph-fab-sturm-v1\n", "graph-fab-sturm-v2\n", "C12"), "C12")),
        ("C13_sha256_tamper", canonical[:-2] + (b"0" if canonical[-2:-1] != b"0" else b"1") + b"\n"),
        ("C14_crlf_line1", text.replace("\n", "\r\n", 1).encode("ascii")),
        ("C15_truncated_eof", canonical[:-1]),
        ("C16_duplicate_case_line", _resign_body(("".join(lines[:2] + [lines[1]] + lines[2:])).encode("ascii"), "C16")),
        ("C17_trailing_space", _resign_body((lines[0] + lines[1].rstrip("\n") + " \n" + "".join(lines[2:])).encode("ascii"), "C17")),
        ("C18_empty_stdin", b""),
        ("C19_nul_byte", canonical[:-1] + b"\x00\n"),
    ]
    return mutants


def run_verifier_mutations(canonical: bytes, c_bin: str | None) -> int:
    mutants = build_cert_mutants(canonical)
    killed = 0
    for label, payload in mutants:
        require(not sh.verify_canonical_certificate(payload), f"Python verifier accepted mutant {label}")
        if c_bin is not None:
            proc = subprocess.run([c_bin, "--verify"], input=payload, capture_output=True)
            require(
                proc.returncode == 1 and proc.stdout == b"REJECT\n" and proc.stderr == b"",
                f"C11 verifier mishandled mutant {label}: rc={proc.returncode} out={proc.stdout!r} err={proc.stderr!r}",
            )
        killed += 1
    return killed


def main() -> int:
    run_unit_checks()
    canonical = sh.emit_canonical_certificate()
    require(sh.verify_canonical_certificate(canonical), "Python --verify rejected canonical certificate")

    cert_path = HERE / "certificate.txt"
    if cert_path.exists():
        committed = cert_path.read_bytes()
        require(committed == canonical, "Committed certificate.txt differs from freshly emitted certificate")

    c_bin = os.environ.get("STURM_C_ORACLE")
    if c_bin:
        p_emit = subprocess.run([c_bin, "--emit"], capture_output=True)
        require(
            p_emit.returncode == 0 and p_emit.stderr == b"" and p_emit.stdout == canonical,
            f"C11 oracle --emit parity failed (rc={p_emit.returncode}, stderr={p_emit.stderr!r})",
        )
        p_ver = subprocess.run([c_bin, "--verify"], input=canonical, capture_output=True)
        require(
            p_ver.returncode == 0 and p_ver.stderr == b"" and p_ver.stdout == b"ACCEPT\n",
            f"C11 oracle --verify failed (rc={p_ver.returncode}, out={p_ver.stdout!r})",
        )

    api_killed = run_api_mutations()
    cert_killed = run_verifier_mutations(canonical, c_bin)
    total_killed = api_killed + cert_killed
    digest = hashlib.sha256(canonical).hexdigest()
    print(
        f"PASS: unit_checks=ok api_mutants={api_killed}/{api_killed} "
        f"cert_mutants={cert_killed}/{cert_killed} total_killed={total_killed}/{total_killed} "
        f"c_oracle={'yes' if c_bin else 'no'} cert_sha256={digest}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
