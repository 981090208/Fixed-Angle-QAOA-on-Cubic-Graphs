# Verifying the depth-three fixed-angle result

The [English proof](docs/fixed-angle.pdf) states the theorem and the reductions. The [arithmetic notes](cross/NOTES.md) give explicit rounding and coverage bounds. All calculations use the standard, ideal, unweighted MaxCut circuit.

## Environment and commands

The reference environment is 64-bit little-endian Windows with Python 3.12.3, NumPy 2.4.6 and Zig 0.14.1. The C code requires C11, signed `__int128`, arithmetic right shifts of signed negative integers and shared-library support. Python assertions must be enabled. Use a fresh virtual environment if needed. From the root of a source checkout run

```sh
python -m pip install -r requirements.txt
python verify.py --integrity
python verify.py --local --cc zig
python verify.py --full --cc zig
```

- `--integrity` checks the packaged files against `SHA256SUMS`. It does not run the proof.
- `--local` builds the native kernels and verifies the rational setting, the convolution checks and a small bipartite example. It does not certify global optimality.
- `--full` includes the local calculation and reconstructs the complete argument. Running `--local` first is optional. Allow tens of minutes for a CPU run. The problem size is fixed, with no input graph or quantum hardware required.
- Use `--cc gcc`, `--cc clang` or an absolute executable path for another compatible compiler. With Zig, pass the executable alone. The wrapper supplies the `cc` subcommand. The other compiler options are provided for portability and were not tested in this release.
- By default the runner compiles and computes in a temporary directory. To inspect the results after a run, use a **new** directory outside the repository, e.g. `python verify.py --full --cc zig --output ../cubic-run`. The retained directory includes native libraries and intermediate data.

No network access is required after installing the dependencies. Every stage must exit successfully and emit its expected completion marker. The final line for a complete run begins with `PASS full fixed-angle verification`.

## Inputs

[fixedp3.json](tree/score3/fixedp3.json) specifies the exact rational setting and the transfer. Its angle rows store $x_j=\tan(\gamma_j/2)$ and $y_j=\tan\beta_j$, respectively. Use $\gamma_j=2\arctan x_j$ and $\beta_j=\arctan y_j$ to recover angles in radians. The integer array `rows` uses the order produced by [catalogue()](tree/motifs.py). The coefficient of the six-cycle count is 165 and the transfer denominator is 100,000.

The rational setting is a reference. The proof uses stationarity and a complete covering of the angle domain to pass from this reference to every exact tree maximizer.

## What the full check does

| Part of the argument | Programs | Expected check |
|---|---|---|
| Rooted graph enumeration and local inequalities | [compact3.py](tree/compact3.py), [kernel3.py](tree/kernel3.py) | 123 parents, 6,288 internal extensions up to symmetry, 930,449 rooted types |
| Integer local evaluation by direct evolution | [strict.py](cross/strict.py), [qint.c](cross/qint.c), [counter.c](cross/counter.c) | 930,447 ordinary types satisfy the corrected lower bound 0.79377 |
| Orbit count | [burnside.py](audit/test/burnside.py), [orbits_direct.py](diagnostics/orbits_direct.py) | All 123 counts agree, covering 76,999,584 extensions before quotienting |
| Tree polynomial | [laurent.py](tree/laurent.py), [unsplit.py](tree/unsplit.py) | 1,208, 69,120 and 277,660 nonzero entries in the three components |
| Deterministic identity check | [treegrid.py](audit/test/treegrid.py), [treegrid.c](audit/test/treegrid.c) | 4,762,800 slots including zeros, with three distinct primes |
| Continuous maximization | [treepin.py](tree/treepin.py), [angle.py](cross/angle.py) | 64 charts, 1,118 leaves, 6 candidates |
| Derivatives and the final error | [tree_jets.py](audit/test/tree_jets.py), [stationary.py](audit/test/stationary.py) | 84 matching exact derivatives including the value, displacement below $3\times10^{-7}$ |

The two angle checks share the subdivision paths and the same polynomial. The two local checks share the graph representatives and the input coefficients. The second calculation verifies orbit coverage and recomputes the classical and quantum terms. The separate finite-field calculation evaluates the tree by spin histories. None of these steps relies on locating a maximum by a numerical optimizer.

## Relation to the Chinese research note

The [original PDF](docs/QAOA_fixed.pdf) has SHA-256 digest

```text
3108c533342be68e624dfd332c47badd5b950060424c64c28f279f3f4524625c
```

Its final page uses the earlier package name `QAOA_fixed3.zip`. In this repository, `tree/run.py` corresponds to that package's `run.py`. Use the top-level `verify.py` commands above to include the additional checks. The PDF is unchanged. The [English note](docs/fixed-angle.pdf) updates the quantitative estimates as follows.

| Quantity | Archived note | Current proof |
|---|---:|---:|
| Error allowed in one edge probability when passing to a tree maximizer | 0.00120 | 0.000006 |
| Certified margin on an ordinary neighborhood after correction | 0.00017 | 0.00136 |
| Coefficient of the uncut fraction for arbitrary cubic graphs | 0.519 | 0.515 |

The theorem and its equality conditions are the same in both documents. The tighter constants use the stationary-point calculation after the global cover.
