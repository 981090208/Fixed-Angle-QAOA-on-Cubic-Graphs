# 三正则图上三层 QAOA 的固定角度保证

**Zhaoyang Song** · [Zenodo 归档 v1.0.0](https://zenodo.org/records/25478307) · [DOI 10.5281/zenodo.25478307](https://doi.org/10.5281/zenodo.25478307)

[English](README.md) · [中文原始研究记录，16 页](docs/QAOA_fixed.pdf) · [英文证明，5 页](docs/fixed-angle.pdf) · [复核说明](VERIFY.md) · [复核结果](results/README.md)

**把三正则树上任意一组最优角直接用于任意三正则图，都能达到同一个最坏近似比保证。恰好在围长至少为 8 的二分图上取等号。**

## 定理

设 $G$ 为非空有限无权简单三正则图，允许非连通，也包括四点完全图 $K_4$。记边数为 $m$，三层 QAOA 的期望割边比例为 $F_G(\theta)=\langle C\rangle_\theta/m$，经典最大割占全部边的比例为 $X_G=\operatorname{MaxCut}(G)/m$。记 $t(\theta)$ 为同一电路在无限三正则树上的中心边割概率，$\tau=\max_\theta t(\theta)$。

对任意满足 $t(\theta^\star)=\tau$ 的角度，均有

$$
\frac{\max_\theta F_G(\theta)}{X_G}
\ge \frac{F_G(\theta^\star)}{X_G}
\ge \tau,\qquad 0.7923984287635127 < \tau \le 0.79239843 .
$$

两个近似比各自取到 $\tau$ 的充要条件相同，即 $G$ 是围长至少为 8 的二分图。这里的近似比是期望割边数除以最大割边数。通常写成的 $0.7924$ 是四舍五入后的近似值。

本结果针对标准理想电路，从均匀叠加态出发，每层依次作用最大割代价算符和横场混合算符。每层中的所有边共用一个代价角，所有顶点共用一个混合角。

## 证明的关键

把两份 $K_{3,3}$ 各删去一条边，再用两条新边连接。取文中的参考角时，两条新边各自被割开的概率只有约 $0.627$，整张图的平均值却约为 $0.855$。[这个例子](cross/obstruction.py)说明，单独要求每一条边都达到树上的割概率会漏掉相邻边之间的补偿。

证明先用线图的拉普拉斯算子在邻边间重新分配贡献，保持总和不变，再用带权非回溯游走估计局部结构中必然割不断的边。记 $r_G$ 为三层局部图既非树又非 $K_4$ 的边所占的比例，则

$$
F_G(\theta^\star)-\tau X_G
\ge (\tau-0.515)(1-X_G)+0.00136\,r_G .
$$

当图中没有 $K_4$ 连通分量时，式中的 $0.515$ 可换为 $0.48$。这给出了偏离最坏情形时的定量保证。证明覆盖全部树最优角，无需假设数值优化恰好找到了全局最优点。

## 复核

使用 64 位小端系统、Python 3.12、NumPy，以及支持有符号 128 位整数的 C11 编译器。此次复核使用 Windows 和 Zig 0.14.1。在仓库根目录运行

```sh
python -m pip install -r requirements.txt
python verify.py --integrity
python verify.py --full --cc zig
```

只检查有理参考角时，可运行 `python verify.py --local --cc zig`。完整复核还会重建树的傅里叶多项式，在连续角域中定位全部最优点，并检查误差界。详见[复核说明](VERIFY.md)和[整数运算说明](cross/NOTES.md)。

## 引用与许可

> Song, Z. (2026). *Fixed angles for depth-three QAOA on cubic MaxCut* (Version 1.0.0) [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.25478307](https://doi.org/10.5281/zenodo.25478307)

引用本次复核的版本时，请使用[版本 DOI](https://doi.org/10.5281/zenodo.25478307)。[通用 DOI](https://doi.org/10.5281/zenodo.25478306) 涵盖所有版本。GitHub 的引用信息来自 [CITATION.cff](CITATION.cff)。

版权所有 © 2026 Zhaoyang Song。源代码采用 [MIT 许可证](LICENSE-MIT)，证明、文档和数据采用 [CC BY 4.0 许可](LICENSE-CC-BY-4.0)。详见[许可适用范围](LICENSE.md)。

## 研究记录和相关工作

- [中文研究记录](docs/QAOA_fixed.pdf)原样保留，文档日期是 **2026 年 12 月 16 日**。本仓库的公开时间见 GitHub 提交记录。
- **2026 年 12 月 20 日**，Qingyun Qian 和 Huai-Ming Yu [公开了同一问题的另一份解答](https://github.com/OpenRSI-Foundation/physics-commons/issues/4212)。[他们的证明](https://github.com/QingyunQian/OpenProblemHunter/tree/fac604510510a24b6035e8dc26b2c5617c736557/problems/PC-090470-cubic-qaoa)按短圈分摊代价。本仓库采用邻边间的零和转移与局部加权未割代价。
- [英文证明](docs/fixed-angle.pdf)和 [LaTeX 源文件](docs/fixed-angle.tex)给出了进一步利用驻点条件收紧误差界后的结果。中文原件保留当时的常数与程序名称，对应关系见[复核说明](VERIFY.md)。

这是计算机辅助证明。OpenAI Codex 参与了推导、程序编写、验证和文字整理。两套算术复核均由本项目完成。

相关背景可见 [Wurtz 和 Love](https://doi.org/10.1103/PhysRevA.103.042612)、[Wurtz 和 Lykov](https://doi.org/10.1103/PhysRevA.104.052419)、[Binkowski 的猜想 2](https://arxiv.org/abs/2609.27703) 和[公开问题 A45](https://openquantumproblems.com/p/A45)。本文处理其中度数为 3、深度为 3 的情形。
