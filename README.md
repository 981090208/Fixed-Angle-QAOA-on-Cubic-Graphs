# Fixed angles for depth-three QAOA on cubic MaxCut

**Zhaoyang Song** · [Zenodo v1.0.0](https://zenodo.org/records/25478307) · [DOI 10.5281/zenodo.25478307](https://doi.org/10.5281/zenodo.25478307)

[中文说明](README.zh-CN.md) · [Proof in English, 5 pages](docs/fixed-angle.pdf) · [Original Chinese note, 16 pages](docs/QAOA_fixed.pdf) · [Verification guide](VERIFY.md) · [Reference outputs](results/README.md)

**Every set of angles that maximizes the central-edge cut probability on the cubic tree gives the sharp depth-three approximation guarantee on every cubic graph.** The worst case occurs exactly on bipartite graphs of girth at least eight.

## Theorem

Let $G$ be a finite, nonempty, simple, unweighted 3-regular graph. Disconnected graphs and $K_4$ are included. Let $m$ be its number of edges, $F_G(\theta)=\langle C\rangle_\theta/m$ the expected cut fraction at depth three, and $X_G=\operatorname{MaxCut}(G)/m$. For the same circuit on the cubic tree, write $t(\theta)$ for the central-edge cut probability and $\tau=\max_\theta t(\theta)$.

For **every** $\theta^\star$ attaining $\tau$,

$$
\frac{\max_\theta F_G(\theta)}{X_G}
\ge \frac{F_G(\theta^\star)}{X_G}
\ge \tau,\qquad 0.7923984287635127 < \tau \le 0.79239843.
$$

Either ratio equals $\tau$ if and only if $G$ is bipartite and has girth at least eight. The often quoted $0.7924$ is rounded. The denominator in the approximation ratio is the maximum cut size.

The circuit starts in the uniform superposition. Each layer applies the MaxCut cost pulse followed by the transverse-field mixer, with a single angle for each pulse. The result concerns the ideal circuit at degree three and depth three.

## What the proof measures

A low score on one edge may be compensated by the scores of its neighbors. For example, joining two copies of $K_{3,3}$ after deleting an edge in each gives two connecting edges with cut probabilities near $0.627$ at the reference angles, while the graph average is near $0.855$. The [12-vertex example](cross/obstruction.py) is evaluated by exact full-state evolution.

The proof redistributes scores between neighboring edges with a term that sums to zero. It separately charges unavoidable uncut edges using weighted nonbacktracking walks. Let $r_G$ be the fraction of edges whose depth-three neighborhoods are neither trees nor $K_4$. The resulting quantitative bound is

$$
F_G(\theta^\star)-\tau X_G
\ge (\tau-0.515)(1-X_G)+0.00136\,r_G .
$$

For graphs without a $K_4$ component, the coefficient $0.515$ can be replaced by $0.48$. The [proof](docs/fixed-angle.pdf) derives both bounds. Its final step controls every global maximizer over the continuous angle domain, including the final mixer.

## Reproduce the calculation

Use a 64-bit little-endian system, Python 3.12, NumPy and a C11 compiler with signed 128-bit integers. The release was checked with Zig 0.14.1 on Windows. From this directory run

```sh
python -m pip install -r requirements.txt
python verify.py --integrity
python verify.py --full --cc zig
```

For a shorter check use `python verify.py --local --cc zig`. It only verifies the rational reference and the example. See the [verification guide](VERIFY.md) for other compilers, intermediate files and expected results. The [input file](tree/score3/fixedp3.json) contains tangent coordinates, 123 integer coefficients and the six-cycle weight. All graph representatives, probabilities, Fourier coefficients and angle subdivisions are regenerated.

## Citation and licenses

> Song, Z. (2026). *Fixed angles for depth-three QAOA on cubic MaxCut* (Version 1.0.0) [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.25478307](https://doi.org/10.5281/zenodo.25478307)

Use the [version DOI](https://doi.org/10.5281/zenodo.25478307) when citing the verified release. The [concept DOI](https://doi.org/10.5281/zenodo.25478306) covers all versions. [CITATION.cff](CITATION.cff) supplies the metadata for GitHub’s citation tool.

Copyright © 2026 Zhaoyang Song. The source code is licensed under the [MIT License](LICENSE-MIT). The proofs, documentation and data are licensed under [CC BY 4.0](LICENSE-CC-BY-4.0). See [license scope](LICENSE.md).

## Research record

- The [archived Chinese PDF](docs/QAOA_fixed.pdf) is the unmodified research note dated **16 December 2026**. This date identifies the document. Public availability of this repository is recorded in its Git history.
- On **20 December 2026**, Qingyun Qian and Huai-Ming Yu [posted a related solution to PC-90470](https://github.com/OpenRSI-Foundation/physics-commons/issues/4212). Their [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/tree/fac604510510a24b6035e8dc26b2c5617c736557/problems/PC-090470-cubic-qaoa) uses cycle charges. The graph inequality here uses a line-graph Laplacian and a local weighted uncut cost.
- The [English note](docs/fixed-angle.pdf) and its [LaTeX source](docs/fixed-angle.tex) give the current argument, including the sharper error bound obtained from stationarity. The Chinese PDF retains the earlier constants and file names. [VERIFY.md](VERIFY.md) explains the correspondence.

This is a computer-assisted research result. OpenAI Codex assisted with the derivations, implementation, verification and writing. The arithmetic cross-checks are part of this project.

## Background

The fixed-angle question originates in [Wurtz and Love](https://doi.org/10.1103/PhysRevA.103.042612) and [Wurtz and Lykov](https://doi.org/10.1103/PhysRevA.104.052419). See also [Binkowski, Conjecture 2](https://arxiv.org/abs/2609.27703) and [open problem A45](https://openquantumproblems.com/p/A45). The tree contraction follows [Basso et al.](https://doi.org/10.4230/LIPIcs.TQC.2022.7). The count of 930,449 neighborhoods was also reported by [Braida, Martiel and Todinca](https://doi.org/10.1038/s41534-024-00832-x).
