"""Rebuild both C checkers and compare all three isolated Python runs."""

from hashlib import sha256
import os
from pathlib import Path
from resource import RUSAGE_CHILDREN, RUSAGE_SELF, getrusage
import subprocess
import sys
from tempfile import TemporaryDirectory


def main():
    os.chdir(Path(__file__).resolve().parent)
    os.environ.update(CUDA_VISIBLE_DEVICES="", LC_ALL="C",
                      ASAN_OPTIONS="detect_leaks=1:halt_on_error=1",
                      UBSAN_OPTIONS="halt_on_error=1")
    subprocess.run(["sha256sum", "-c", "SHA256SUMS"], check=True)
    with TemporaryDirectory() as work:
        release = str(Path(work) / "verify")
        sanitized = str(Path(work) / "sanitized")
        cc = ["gcc", "-std=c11", "-Wall", "-Wextra", "-Werror", "verify.c"]
        subprocess.run([*cc, "-O3", "-o", release], check=True)
        subprocess.run([*cc, "-O1", "-g", "-fno-omit-frame-pointer", "-no-pie",
                        "-fsanitize=address,undefined", "-fno-sanitize-recover=all",
                        "-o", sanitized], check=True)
        runs = []
        for flags in (("-I", "-B"), ("-I", "-O", "-B"), ("-I", "-B", "-W", "error")):
            output = subprocess.check_output([sys.executable, *flags, "tests.py",
                                              release, sanitized])
            runs.append(output)
        if len(set(runs)) != 1:
            raise RuntimeError("different results across interpreter modes")
        print(runs[0].decode("ascii"), end="")
        print("Three identical suite outputs, SHA-256", sha256(runs[0]).hexdigest())
    peak = max(getrusage(group).ru_maxrss for group in (RUSAGE_SELF, RUSAGE_CHILDREN))
    print(f"Peak per-process RSS including compilers {peak} KiB", file=sys.stderr)
    if peak >= 250*1024:
        raise RuntimeError("RSS limit exceeded")


if __name__ == "__main__":
    main()
