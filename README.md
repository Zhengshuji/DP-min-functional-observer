# DP-min-functional-observer

精确的**最小阶功能观测器**求解库：给定线性系统与规定的功能行，精确计算最小行数，并给出有理数见证。核心是 Kronecker/行空间约化，全程使用有理算术（SymPy），不做浮点近似。

本仓库是**软件**仓库；数学成果、证明与 Lean 在
[`Minimal-Order-Functional-Observers`](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers)。
模块与理论成果的对应见 [ALGORITHMS.md](ALGORITHMS.md)。

## 解决的问题

给定 `A`、`C` 与规定行 `L0`，求矩阵 `L = [L0; R]`（共 `q` 行），使

$$
\operatorname{rank}\begin{bmatrix}LA\\L\\CA\\C\end{bmatrix}
=\operatorname{rank}\begin{bmatrix}L\\CA\\C\end{bmatrix},
\qquad
\operatorname{rank}\begin{bmatrix}\lambda L-LA\\CA\\C\end{bmatrix}
=\operatorname{rank}\begin{bmatrix}L\\CA\\C\end{bmatrix}
\quad(\forall\lambda\in\mathbb C).
$$

软件计算最小 `q`、完整可行阶谱，并在 `find` 时返回精确有理见证 `L`。返回的是
**增广功能矩阵**，不是观测器矩阵：`q` 是行槽数，可能大于观测器的独立动态状态数；
Sylvester 方程与极点配置尚未实现。

**术语说明**：本文档中的“功能观测器”指满足 (5a)(5b) 的行块 `L`（增广功能矩阵），
不是 `(F, G, H, P, Q)` 形式的观测器实现；`q` 是行槽数，不等于观测器的动态状态数。

验证见证通过只证明**可行**，不证明**最小**；最小性依赖理论仓库中的 DP 定理
（03.02.03/03.03.01）。

## 安装

```bash
git clone https://github.com/Zhengshuji/DP-min-functional-observer.git
cd DP-min-functional-observer
pip install -e .
```

需要 Python ≥ 3.10、SymPy ≥ 1.12。

如果只是跑示例，**不安装也可以**（示例会把仓库的 `src/` 临时加入路径）：

```bash
python examples/quickstart.py
python examples/fernando_examples.py
```

要在自己的脚本里 `import functional_observer`，仍需 `pip install -e .`，或设置
`PYTHONPATH=src`。

## 快速开始

```python
import functional_observer as fo

A = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
C = [[1, 0, 0]]
L0 = [[0, 0, 1]]

result = fo.find(A, C, L0, model="output-independent")
print(result.q_min)                       # 2
print(result.L)                           # 精确有理增广矩阵
print(fo.verify(A, C, result.L).valid)    # True
```

更多示例：`examples/quickstart.py`、`examples/fernando_examples.py`。

## `model` 参数是什么

`model` **不是**机器学习模型，也不是求解算法；它指定**观测器行数的约定**（数学上不同的三个判定问题）：

| `model` | 行数约定 | 阶谱性质 |
|---|---|---|
| `row-slots`（默认） | `L` 恰有 `q` 行；允许线性相关行与零行 | 原始 q1；可行阶向上饱和 |
| `row-full-rank` | 额外要求 `rank(L) = q` | 可能出现阶谱空档 |
| `output-independent` | 额外要求 `rank([C;L]) = rank(C) + q` | 可能出现阶谱空档 |

三者的可行阶集合可以不同。例如同一个 8 维系统，`row-slots` 的谱是
`(4,5,6,7,8)`，`output-independent` 只有 `(4,5)`。因此跨论文/跨软件比较时，必须先对齐
`model`，否则即使两边都正确也会得到不同答案。

`q` 始终是 `L` 的行数（行槽数），不是状态维数或观测器维数。

## 公开接口

| 函数 | 含义 |
|---|---|
| `fo.decide(A, C, L0, q, model)` | DEC：是否存在恰为 `q` 行的观测器 |
| `fo.optimize(A, C, L0, model)` | OPT：精确 `q_min` 与完整可行阶谱 |
| `fo.find(A, C, L0, q=None, model)` | FIND：返回精确有理 `L`（与 `R`），并用独立验证器复核 |
| `fo.lower_bound(A, C, L0)` | BOUND：已证阶数下界（谱下界；`s0 = 0` 时退化为 `q ≥ r0`） |
| `fo.verify(A, C, L, model, L0, q)` | VERIFY：独立检查 (5a)、(5b)、规定行保留与模型秩约束 |

## 精确性与适用范围

- 全程精确有理数；浮点按十进制字符串精确有理化（`0.1 → 1/10`），不静默近似。
- 拒绝 NaN/Inf、符号、无理数、复数输入。
- `find` 的见证由独立验证器复核：(5a)，以及对**每个有限复 `λ`** 的 (5b)（Smith 形）。
- 规定行不在可观测空间时按**不可行**处理（`DEC=False`、`OPT/FIND` 返回 `None`）：
  `row(L) ⊆ O_C` 是 (5a)+(5b) 的必要条件，证明见 [ALGORITHMS.md](ALGORITHMS.md)。
- 行槽版端到端位复杂度在理论仓库中是**候选**结果；本库只声称精确，不声称多项式时间上界。

## 文献算例

`tests/data/` 下的两个 8 维算例：

- `fernando_2026a.json`：Fernando 2026a，*A Minimum-Order Functional Observer Beyond
  the Darouach and Luenberger Constructions*（arXiv:2609.33615）中的 8 维算例；
  可观测秩 7，`row(L0) ⊆ O_C`，谱下界 3。
- `fernando_2026b.json`：Fernando 2026b，*Complete Characterization of Minimum-Order
  Functional Observers from Darouach to Luenberger*（arXiv:2609.37992）Section VII 的
  8 维算例；代数最小阶 3、谱可行最小阶 4。

`legacy/fernando_2026b_input.json` 是旧研究求解器自带的同一算例，已与上述文件逐元素核对。
旧求解器本身放在 `legacy/legacy_solver.py`，只作迁移基线，不对外使用。

## 状态

未发布（0.1.0）：DEC / OPT / FIND / BOUND / VERIFY 与三种行数约定。
观测器矩阵、Sylvester 方程与极点配置计划在 0.2.0。

## 性能实验

`benchmarks/timing.py` 对两个文献算例分别记录约化/DP、见证恢复与独立验证的耗时：

```bash
python benchmarks/timing.py
```

## 测试

```bash
python -m pytest -q                  # 快速测试
python -m pytest -q -m slow          # 与旧求解器的一致性对照
```

覆盖：两个 8 维文献算例、三种模型的谱与空档、逐阶 DEC/OPT/FIND 一致性、独立验证、
篡改拒绝、退化输入、旧求解器对照。

另有两个测试辅助判定器：

- `tests/independent_r0.py`：`q = r0` 时没有自由行，`L = L0` 固定，直接检查 (5a)(5b)，
  因此在这个子情形上是**完备**的独立判定（不导入 `functional_observer`）。
- `tests/independent_oracle.py`：在 `{-1,0,1}` 网格上枚举候选 `L`。它独立于 DP 的搜索
  过程，但复用仓库的基础线性代数与验证器；只能发现 DP 的假阴性，**不是完备判定**，
  不进入公开 API。

## 许可证

BSD-3-Clause。正式发布前请项目所有者最终确认。
