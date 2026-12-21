# Reference outputs

These small files record a run of the [published programs](../verify.py) on 21 December 2026. The verifier computes its inputs from source. None of these outputs is read by the proof scripts.

| Reference file | File generated under `--output` | What it records |
|---|---|---|
| [strict.json](strict.json) | `cross/strict.json` | Orbit count and the minimum corrected lower bound over ordinary types in the direct integer calculation |
| [witness.json](witness.json) | `cross/witness.json` | The 12-vertex bipartite graph, a bipartition and exact lower roundings of the cut probabilities |
| [treepin_regions.json](treepin_regions.json) | `tree/treedata/treepin_regions.json` | The 64 charts and the binary subdivision paths of all 1,118 leaves |
| [treepin.json](treepin.json) | `tree/treedata/treepin.json` | The six candidate boxes, with upper bounds on weighted and coordinate deviations in units of $10^{-12}$ |
| [angle.json](angle.json) | `cross/angle.json` | The second matrix calculation, including deviations in units of $10^{-15}$ and the error budget |
| [checks.txt](checks.txt) | Selected standard output | Counts, integer bounds, derivative bounds and completion markers |

In `strict.json` divide `minimum_lower_numerator` by `denominator`. That rational number exceeds $0.79377$. It refers to the corrected probability at the rational setting. The approximation ratio in the theorem uses a separate optimization of the tree objective.

In `treepin_regions.json` a path records successive left and right halves as `0` and `1`. The coordinates cycle through $\gamma_3,4\beta_2,\gamma_2,\gamma_1,4\beta_1$. A leaf at depth $k$ covers a fraction $2^{-k}$ of its chart in these coordinates. The leaves in each chart form a prefix-free set with total weight one. The second calculation replays these paths using new arithmetic. The final stationary-point calculation checks the links between the polynomial, the cover and the six boxes.

To compare a fresh run, use `python verify.py --full --cc zig --output ../cubic-run` in the repository root. Compare JSON data after parsing. The `source` and `cover` fields are SHA-256 digests of the exact generated input files used by that run.
