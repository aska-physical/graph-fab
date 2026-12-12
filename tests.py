"""Exercise the Python API and both independent C binaries with the same bytes."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import runpy
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
api = runpy.run_path(str(ROOT / "certify.py"))
generate = api["generate"]
verify = api["verify"]


def require(condition, context):
    if not condition:
        raise RuntimeError(context)


def valid_cases():
    for path in sorted((ROOT / "certificates").glob("*.cert")):
        yield path.stem, path.read_bytes()
    # Includes both nonzero residues, small degeneracies and the arithmetic limit.
    for n in (*range(1, 9), 999, 1000):
        for m in sorted({0, 1, n//2, n-1, n, max(0, n-3)}):
            yield f"tube-{n}-{m}", generate("tube", n, m)
    for i, args in enumerate((
        (1,)*12,
        (1000,)*12,
        (1000, 1, 1, 1000, 1000, 1000, 1000, 1, 1, 1000, 1000, 1),
        (999, 997, 941, 937, 919, 911, 997, 991, 911, 997, 991, 977),
    )):
        yield f"bounds-{i}", generate("plate", *args)
    for modulus, crack, first in ((355, 113, b"cap"), (333, 106, b"crack"),
                                  (688, 219, b"overlap")):
        sample = generate("plate", 900, 900, 1, 4, 1, 3, modulus, 300, 1, 1, crack, 1)
        require(sample.splitlines()[2].startswith(b"buckle 1 1 1 "), "lost mode tie")
        require(sample.splitlines()[4].split()[-3] == first, "incorrect boundary")
        yield f"boundary-{modulus}", sample


def alternative(token):
    if token in ("crack", "cap", "overlap"):
        return "cap" if token == "crack" else "crack"
    if token == "na":
        return "0"
    if token in ("0", "1"):
        return str(1-int(token))
    return str(Fraction(token) + 1)


def mutants(fixtures):
    # Single-field, well-spelled substitutions for every scientific field.
    groups = {
        "diameter2": "geometry", "geometry": "geometry", "valleys": "bands",
        "curvature": "bands", "bloch": "bands", "switch": "rotation", "pristine": "graph",
        "rotated": "graph", "ring": "rotation", "sturm": "graph",
        "buckle": "buckling", "wrinkle": "buckling",
        "reference": "fracture", "exposed": "fracture",
        "neutral": "fracture", "shielded": "fracture",
    }
    for name in ("tube-9-3", "tube-10-10", "tube-10-3", "tube-8-0",
                 "sheet", "isotropic", "plate"):
        lines = fixtures[name].decode("ascii").splitlines(keepends=True)
        for i, line in enumerate(lines):
            tokens = line.split()
            group = groups.get(tokens[0], "header")
            for j in range(2 if i == 0 else 1, len(tokens)):
                changed = tokens.copy()
                changed[j] = alternative(tokens[j])
                parts = [*lines[:i], " ".join(changed)+"\n", *lines[i+1:]]
                yield group, "".join(parts).encode("ascii")
            yield "omission", "".join(lines[:i] + lines[i+1:]).encode("ascii")
            yield "duplicate", "".join(lines[:i+1] + lines[i:]).encode("ascii")
            yield "tag", "".join([*lines[:i], "x"+line, *lines[i+1:]]).encode("ascii")

    good = fixtures["tube-9-3"]
    wrong = good.replace(b"valleys 0 0 1", b"valleys 0 0 0")
    for seed in (good, wrong):
        for spelling in (b"09", b"+9", b"9.0", b"9e0", b"-9", b"true", b'"9"',
                         b"9/1", b"0", b"1001", b"2", b"1"*100, b"9\x00"):
            yield "syntax", seed.replace(b"tube 9 ", b"tube "+spelling+b" ")
        for spelling in (b"98/104", b"0/0", b"49/0", b"049/52", b"49/052"):
            yield "syntax", seed.replace(b"49/52", spelling)
        for data in (seed[:-1], seed+b"\n", seed+b"\0", seed+seed, b" "+seed,
                     seed.replace(b" ", b"  "), seed.replace(b" ", b"\t"),
                     seed.replace(b"\n", b"\r\n"), seed.replace(b"9", b"\xff", 1)):
            yield "syntax", data
    for data in (b"", b" ", b"\n", b"\x00", b"x"*4096, b"x"*4097, b"x"*65536,
                 b"graphene-v1", b"graphene-v2 sheet\n", b"graphene-v1 tube 1\n"):
        yield "syntax", data

    # Consistent claims with out-of-domain parameters. The formulas alone
    # cannot disqualify a zero foundation, an oversized sheet or an extra tube.
    for length, k in ((1001, 1), (55, 0)):
        args = (length, 55, 2, 3, 1, k, 300, 300, 1, 1, 1, 2)
        yield "domain", (api["row"]("graphene-v1", "plate", *args)
                         + api["plate"](*args)).encode("ascii")
    # Swapping 9 and 3 preserves the norm, both gaps and the valley residues.
    yield "domain", good.replace(b"9 3\n", b"3 9\n").replace(
        b"49/52 3 5 -7", b"25/52 3 7 -5")
    # Correlated, internally plausible forgeries rather than spelling errors.
    sheet = fixtures["sheet"]
    yield "rotation", sheet.replace(b"0 2 27 26 25", b"0 25 26 27 2")
    yield "graph", sheet.replace(b"0 2 16 32 231928233984 28125 20", b"1 0 0 31 0 140625 0")
    yield "bands", good.replace(b"1225/481195728 1225/7699131648", b"0 0")
    yield "bands", good.replace(b"valleys 0 0 1 0 0 0", b"valleys 1 2 0 0 2/19 142/339")
    yield "fracture", fixtures["plate"].replace(b"shielded 9/16 1/2 9/4", b"shielded 9/16 1 9/16")
    yield "buckling", fixtures["isotropic"].replace(b"wrinkle 1 1 1", b"wrinkle 2 1 0")


def run_command(command, data, accepted, case):
    result = subprocess.run(command, input=data, capture_output=True, timeout=10)
    want = (0, b"ACCEPT\n", b"") if accepted else (1, b"REJECT\n", b"")
    got = (result.returncode, result.stdout, result.stderr)
    require(got == want, (case, command, got))


def contrasts(examples):
    def lines(name):
        return [line.split() for line in examples[name].decode("ascii").splitlines()]

    arm = lines("tube-10-10")
    small, large = lines("tube-9-3"), lines("tube-18-6")
    require(arm[3][3:5] == ["1", "1"] and arm[4][2] == "0", "armchair protection")
    require(small[3][3:5] == ["1", "0"] and Fraction(small[4][2]) > 0,
            "secondary gap")
    require(small[4][3] == large[4][2], "doubled chiral vector")
    plate, isotropic = lines("plate"), lines("isotropic")
    require(isotropic[2:8] == isotropic[9:15], "isotropic control")
    require([plate[i][1] for i in (2, 3, 9, 10)] == ["3", "4", "2", "3"],
            "directional mode change")
    require(Fraction(plate[5][-1]) < 120 < Fraction(plate[4][-2]),
            "peak ratio switch")
    require([plate[i][-3] for i in (11, 12)] == ["cap", "crack"],
            "zigzag cleavage switch")


def test(binaries):
    require(len(binaries) == 2, "need release and sanitized binaries")
    examples = {}
    for name, data in valid_cases():
        if name in examples:
            require(examples[name] == data, ("fixture mismatch", name))
        examples[name] = data
    require(len(set(examples.values())) == len(examples), "duplicate valid cases")
    fixtures = list((ROOT / "certificates").glob("*.cert"))
    require(len(fixtures) == 9, "missing certificate")
    rejected = Counter()
    seen = set()
    digest = sha256()

    def exercise(data, accepted, case):
        require(verify(data) is accepted, ("Python", case))
        for binary in binaries:
            run_command([binary], data, accepted, case)
        digest.update(sha256(data).digest() + bytes((accepted,)))

    for name, data in examples.items():
        exercise(data, True, name)
    contrasts(examples)
    # Also drive stdin through the isolated Python CLI for each certificate
    # and one failure per group. Other Python calls use the same verify().
    command = [sys.executable, *sys.orig_argv[1:sys.orig_argv.index(sys.argv[0])],
               str(ROOT / "certify.py"), "verify"]
    for path in fixtures:
        run_command(command, path.read_bytes(), True, path.name)
    for group, data in mutants(examples):
        if data in seen:
            continue
        seen.add(data)
        if not rejected[group]:
            run_command(command, data, False, group)
        rejected[group] += 1
        exercise(data, False, (group, rejected[group], data[:120]))
    scientific = ("geometry", "bands", "rotation", "graph", "buckling", "fracture")
    require(all(rejected[g] >= 10 for g in scientific), "missing scientific coverage")
    require(sum(rejected[g] for g in scientific) >= 80, "too few scientific mutations")
    print(f"Python, C11 and sanitized C11 each accepted {len(examples)} certificates")
    print(f"Each rejected {len(seen)}/{len(seen)} distinct mutants"
          f" including {sum(rejected[g] for g in scientific)} scientific cases")
    print(" ".join(f"{g}={n}" for g, n in sorted(rejected.items())))
    print("Case and verdict SHA-256", digest.hexdigest())


if __name__ == "__main__":
    test(sys.argv[1:])
