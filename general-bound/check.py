"""Offline replay. Run from any directory with python -B path/to/check.py."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PROGRAMS = ("verify.py", "stress.py", "windows.py")


def check_files():
    entries = {}
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        key, name = line.split("  ", 1)
        if name in entries:
            raise SystemExit(f"Duplicate entry for {name}")
        entries[name] = key
    required = {"README.md", "manuscript.md", "SOURCES.md", "REPRODUCE.md",
                "check.py", "data/expected.txt"} | {"checks/" + s for s in PROGRAMS}
    if set(entries) != required:
        raise SystemExit("Unexpected manifest contents")
    for name, key in entries.items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != key:
            raise SystemExit(f"SHA-256 mismatch for {name}. Check file bytes and line endings.")
    print(f"PASS {len(entries)} SHA-256 entries", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_files()
    output = []
    for name in PROGRAMS:
        print(f"Running {name}", flush=True)
        run = subprocess.run(
            [sys.executable, "-I", "-B", "-S", "checks/" + name],
            cwd=ROOT, capture_output=True, text=True, encoding="utf-8", check=False
        )
        if run.returncode or run.stderr:
            sys.stderr.write(run.stderr)
            raise SystemExit(f"Failed in {name} (exit {run.returncode})")
        output.append("---- " + name)
        output.extend(run.stdout.splitlines())
    expected = (ROOT / "data/expected.txt").read_text(encoding="utf-8").splitlines()
    if output != expected:
        for i, (actual, reference) in enumerate(zip(output, expected), 1):
            if actual != reference:
                raise SystemExit(f"Mismatch at line {i}\nExpected {reference}\nObserved {actual}")
        raise SystemExit(f"Length mismatch. Expected {len(expected)} lines, got {len(output)}.")
    print(f"Matched {len(output)} output lines including section headers")
    print("PASS finite checks only")


if __name__ == "__main__":
    main()
