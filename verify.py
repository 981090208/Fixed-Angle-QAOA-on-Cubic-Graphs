"""Run the fixed-angle proof with freshly compiled libraries in an isolated directory."""

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
SOURCES = ("tree", "cross", "audit", "diagnostics")
INPUTS = ("checked_conv.h", "qaoa_conv.py", "test_convolution.py")


def integrity():
    """Check the released files against the manifest, including the proof inputs."""
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, rel = line.split("  ", 1)
        path = (ROOT / rel).resolve()
        if path in seen or not path.is_relative_to(ROOT):
            raise ValueError(f"Invalid manifest entry {rel}")
        seen.add(path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Digest mismatch in {rel}")
    if not seen:
        raise SystemExit("Empty manifest")
    print(f"PASS checksums for {len(seen)} files")


def run(destination, cc, local):
    if sys.byteorder != "little" or sys.maxsize < 2**63 - 1:
        raise SystemExit("A little-endian 64-bit Python is required.")
    for folder in SOURCES:
        for source in (ROOT / folder).rglob("*"):
            if source.suffix not in (".c", ".py", ".h") and source != ROOT / "tree/score3/fixedp3.json":
                continue
            target = destination / source.relative_to(ROOT)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
    for name in INPUTS:
        shutil.copyfile(ROOT / name, destination / name)

    env = os.environ.copy()
    env.pop("QAOA_CHECK", None)
    env.update(CC=cc, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    compiler = [cc]
    if Path(cc).stem.lower() == "zig":
        compiler.append("cc")
    compiler.extend(["-UNDEBUG", "-ftrapv", "-fno-strict-aliasing"])
    start = time.monotonic()

    def step(program, *args, marker):
        print(f"\n> {program}", flush=True)
        cmd = [sys.executable, "-B", "-u", program, *args]
        found = False
        with subprocess.Popen(cmd, cwd=destination, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, encoding="utf-8", errors="replace") as task:
            for line in task.stdout:
                print(line, end="", flush=True)
                found |= line.startswith(marker)
        if task.returncode != 0 or not found:
            raise SystemExit(f"FAILED {program} (exit {task.returncode}, marker present: {found})")

    if local:
        step("tree/run.py", "--local", *compiler, marker="PASS: explicit rational schedule")
    else:
        step("tree/run.py", *compiler, marker="PASS: cubic fixed-angle certificate")
    step("test_convolution.py", "tree", marker="PASS tree convolution")
    step("cross/obstruction.py", marker="PASS integer bipartite example")
    if local:
        print("PASS local check at the rational reference only.")
        return

    step("tree/unsplit.py", marker="PASS: unrestricted convolution agrees")
    step("audit/test/treegrid.py", marker="PASS tree Fourier identity")
    step("cross/export_d.py", "tree", marker="EXPORTED")
    step("audit/test/burnside.py", "--match", marker="PASS Burnside count")
    step("diagnostics/orbits_direct.py", marker="PASS explicit singleton factors")
    step("cross/strict.py", cc, marker="PASS integer cross-check")
    step("cross/angle.py", "tree", cc, marker="PASS second tree check")
    step("audit/test/tree_jets.py", marker="PASS all 84 derivative values")
    step("audit/test/stationary.py", marker="PASS global maximizer enclosure")
    print(f"\nPASS full fixed-angle verification in {time.monotonic()-start:.1f} s.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--local", action="store_true", help="Check only the rational setting and the example.")
    mode.add_argument("--full", action="store_true", help="Run the entire verification (default).")
    mode.add_argument("--integrity", action="store_true", help="Check SHA256SUMS only.")
    parser.add_argument("--cc", default=os.environ.get("CC"), help="Compiler executable, e.g. gcc, clang or zig.")
    parser.add_argument("--output", type=Path, help="Keep all files in a new directory outside this repository.")
    args = parser.parse_args()
    if args.integrity:
        integrity()
        return
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Enable Python assertions. Remove -O and unset PYTHONOPTIMIZE.")
    cc = shutil.which(args.cc) if args.cc else next(
        (shutil.which(name) for name in ("clang", "gcc", "zig", "cc") if shutil.which(name)), None)
    if not cc:
        raise SystemExit("Specify a C11 compiler with --cc. For Zig pass --cc zig.")
    cc = os.path.abspath(cc)
    if args.output:
        where = args.output.resolve()
        if where.is_relative_to(ROOT):
            raise SystemExit("Choose a new --output directory outside this repository.")
        where.mkdir(parents=True, exist_ok=False)
        run(where, cc, args.local)
    else:
        with tempfile.TemporaryDirectory(prefix="cubic-qaoa-") as name:
            run(Path(name), cc, args.local)


if __name__ == "__main__":
    main()
