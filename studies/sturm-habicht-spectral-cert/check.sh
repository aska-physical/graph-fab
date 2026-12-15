#!/bin/sh
set -eu

export CUDA_VISIBLE_DEVICES=""
export HF_HUB_OFFLINE=1
export PYTHONDONTWRITEBYTECODE=1

DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

echo "[1/7] Hygiene scan: zero bare asserts in Python, zero floats/math.h/malloc in C11"
python3 -I -B - "$DIR" << 'PY'
import ast, pathlib, re, sys

d = pathlib.Path(sys.argv[1])
for name in ("sturm_habicht.py", "test_sturm_habicht.py", "compare_float64.py"):
    src = (d / name).read_text(encoding="ascii")
    tree = ast.parse(src, filename=name)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise SystemExit(f"FAIL: bare assert found in {name}:{node.lineno}")
    if name == "sturm_habicht.py":
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, float):
                raise SystemExit(f"FAIL: float literal in {name}:{node.lineno}")
            if isinstance(node, ast.Name) and node.id == "float":
                raise SystemExit(f"FAIL: float reference in {name}:{node.lineno}")

c_src = (d / "sturm_habicht_oracle.c").read_text(encoding="ascii")
# Strip C block/line comments before checking for banned tokens
c_code = re.sub(r"/\*.*?\*/", "", c_src, flags=re.S)
c_code = re.sub(r"//.*", "", c_code)
for pat in (r"\bfloat\b", r"\bdouble\b", r"<math\.h>", r"<float\.h>", r"\bmalloc\b", r"\bcalloc\b", r"\brealloc\b", r"\bfree\b", r"__int128", r"__builtin_"):
    if re.search(pat, c_code):
        raise SystemExit(f"FAIL: banned C11 token matched {pat}")
print("  hygiene: OK (0 bare asserts, 0 floats in certifier, 0 float/math.h/malloc/GNU-ext in C11)")
PY

echo "[2/7] Compile ISO C11 oracles (-O3 -pedantic and ASan/UBSan)"
cc -std=c11 -O3 -Wall -Wextra -Werror -pedantic "$DIR/sturm_habicht_oracle.c" -o "$TMP/oracle_opt"
cc -std=c11 -O1 -g -fno-omit-frame-pointer -Wall -Wextra -Werror -pedantic \
   -fsanitize=address,undefined -fno-sanitize-recover=all \
   "$DIR/sturm_habicht_oracle.c" -o "$TMP/oracle_san"

echo "[3/7] 5-way exact byte-identical parity (Python 3x -I == C11 -O3 == C11 ASan/UBSan)"
python3 -I -B "$DIR/sturm_habicht.py" --emit > "$TMP/py_ib.txt" 2> "$TMP/py_ib.err"
python3 -I -O -B "$DIR/sturm_habicht.py" --emit > "$TMP/py_iob.txt" 2> "$TMP/py_iob.err"
python3 -I -B -W error "$DIR/sturm_habicht.py" --emit > "$TMP/py_iw.txt" 2> "$TMP/py_iw.err"
"$TMP/oracle_opt" --emit > "$TMP/c_opt.txt" 2> "$TMP/c_opt.err"
"$TMP/oracle_san" --emit > "$TMP/c_san.txt" 2> "$TMP/c_san.err"

for tag in py_ib py_iob py_iw c_opt c_san; do
    if [ -s "$TMP/$tag.err" ]; then
        echo "FAIL: non-empty stderr in $tag" >&2
        cat "$TMP/$tag.err" >&2
        exit 1
    fi
    cmp -s "$TMP/py_ib.txt" "$TMP/$tag.txt" || { echo "FAIL: output mismatch on $tag" >&2; exit 1; }
done

if [ -f "$DIR/certificate.txt" ]; then
    cmp -s "$DIR/certificate.txt" "$TMP/py_ib.txt" || { echo "FAIL: certificate.txt out of sync" >&2; exit 1; }
fi

for bin in "$TMP/oracle_opt" "$TMP/oracle_san"; do
    out=$("$bin" --verify < "$TMP/py_ib.txt" 2> "$TMP/ver.err")
    if [ "$out" != "ACCEPT" ] || [ -s "$TMP/ver.err" ]; then
        echo "FAIL: C11 --verify failed on $bin" >&2
        exit 1
    fi
done

CERT_SHA=$(sha256sum "$TMP/py_ib.txt" | awk '{print $1}')
echo "  5-way parity: OK (sha256=$CERT_SHA)"

echo "[4/7] Run unit + 37 semantic mutation tests in all 3 Python -I modes (cross-checking C11 -O3)"
STURM_C_ORACLE="$TMP/oracle_opt" python3 -I -B "$DIR/test_sturm_habicht.py"
STURM_C_ORACLE="$TMP/oracle_opt" python3 -I -O -B "$DIR/test_sturm_habicht.py"
STURM_C_ORACLE="$TMP/oracle_opt" python3 -I -B -W error "$DIR/test_sturm_habicht.py"

echo "[5/7] Empirical float64 drift comparison"
python3 -I -B "$DIR/compare_float64.py"

echo "[6/7] Memory footprint check (Python and C11 -O3 < 250 MiB RSS)"
python3 -I -B - "$DIR/sturm_habicht.py" "$TMP/oracle_opt" << 'PY'
import resource, subprocess, sys

for label, cmd in (
    ("python_emit", [sys.executable, "-I", "-B", sys.argv[1], "--emit"]),
    ("c11_opt_emit", [sys.argv[2], "--emit"]),
):
    subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
rss_kib = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
rss_mib = rss_kib / 1024.0
print(f"  peak child RSS (Python + C11 -O3): {rss_mib:.2f} MiB")
if rss_mib >= 250.0:
    raise SystemExit(f"FAIL: RSS {rss_mib:.2f} MiB >= 250 MiB")
PY

echo "[7/7] Verify SHA256SUMS"
if [ -f "$DIR/SHA256SUMS" ]; then
    (cd "$DIR" && sha256sum -c SHA256SUMS)
else
    echo "  SHA256SUMS not generated yet (skipping)"
fi

echo "ALL CHECKS PASSED"
