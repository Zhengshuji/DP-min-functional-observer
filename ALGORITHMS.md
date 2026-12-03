# 算法与理论对应

本库是旧研究求解器 `workspace/kronecker/verification/general_solver/q1_paper2_general.py`
（`Zhengshuji/q1-test-temp`，提交 `a2b058f3`，blob
`616390ce19fa6df6b5a20424b3be740913a84e8c`）的重构版本。原文件按字节保存在
`legacy/legacy_solver.py`，只作迁移基线与新旧对照，不进入公开 API。

理论来源：`Zhengshuji/Minimal-Order-Functional-Observers`，分支
`restructure/atomic-results`，提交 `6775dd8`。下表链接固定到该提交，不指向会移动的分支。

| 模块 | 主要函数 | 理论成果（固定提交） |
|---|---|---|
| `core.py` | 精确有理输入、秩、行/零空间基、可观测矩阵、压缩 | [00.01.01](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/6775dd8/docs/%E6%88%90%E6%9E%9C/00_%E5%8E%9F%E5%A7%8B%E9%97%AE%E9%A2%98%E7%9A%84%E7%AD%89%E4%BB%B7%E5%8F%98%E5%BD%A2/00.01_%E5%8E%8B%E7%BC%A9%E7%A9%BA%E9%97%B4%E4%B8%8E%E7%A7%A9%E6%81%92%E7%AD%89%E5%BC%8F/00.01.01_%E7%A7%A9%E6%81%92%E7%AD%89%E5%BC%8F.md)、[00.01.02](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/6775dd8/docs/%E6%88%90%E6%9E%9C/00_%E5%8E%9F%E5%A7%8B%E9%97%AE%E9%A2%98%E7%9A%84%E7%AD%89%E4%BB%B7%E5%8F%98%E5%BD%A2/00.01_%E5%8E%8B%E7%BC%A9%E7%A9%BA%E9%97%B4%E4%B8%8E%E7%A7%A9%E6%81%92%E7%AD%89%E5%BC%8F/00.01.02_%E5%8E%8B%E7%BC%A9%E5%88%A4%E6%8D%AE%EF%BC%88%E4%BB%A3%E6%95%B0%E4%B8%8E%E8%B0%B1%E5%BD%A2%E5%BC%8F%EF%BC%89.md) |
| `kronecker/reduction.py` | 可观测阶梯、右块长度、系数系统、核链 | [06.01.01](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/6775dd8/docs/%E6%88%90%E6%9E%9C/06_Kronecker%E7%BB%93%E6%9E%84%E7%BA%A6%E5%8C%96/06.01_%E5%87%A0%E4%BD%95%E7%BA%A6%E5%8C%96/06.01.01_%E5%8E%9F%E5%A7%8B%E5%8E%8B%E7%BC%A9%E4%B8%8E%E5%8F%B3%E5%9D%97%E6%8F%90%E5%8F%96.md)、[00.03.02](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/6775dd8/docs/%E6%88%90%E6%9E%9C/00_%E5%8E%9F%E5%A7%8B%E9%97%AE%E9%A2%98%E7%9A%84%E7%AD%89%E4%BB%B7%E5%8F%98%E5%BD%A2/00.03_%E6%8A%95%E5%BD%B1%E4%B8%8E%E7%BB%93%E6%9E%84%E7%95%8C/00.03.02_%E7%BB%93%E6%9E%84%E7%95%8C%E4%B8%8E%E6%8A%95%E5%BD%B1%E8%90%BD%E5%9C%A8%20S.md) |
| `kronecker/selection.py` | 根处秩分层、参考子式、独立代表（拟阵交） | [06.02.01](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/6775dd8/docs/%E6%88%90%E6%9E%9C/06_Kronecker%E7%BB%93%E6%9E%84%E7%BA%A6%E5%8C%96/06.02_%E7%BB%84%E5%90%88%E5%88%A4%E6%8D%AE%E4%B8%8E%E5%8A%A8%E6%80%81%E8%A7%84%E5%88%92/06.02.01_%E5%9B%BA%E5%AE%9A%E5%88%86%E8%A3%82%E5%9E%8B%E7%9A%84%E9%80%89%E5%88%97%E5%88%A4%E6%8D%AE.md) |
| `kronecker/sections.py` — `profile`、`splitting_layers`、`dimensions` | 截面 profile 与动态规划 | [06.02.03](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/6775dd8/docs/%E6%88%90%E6%9E%9C/06_Kronecker%E7%BB%93%E6%9E%84%E7%BA%A6%E5%8C%96/06.02_%E7%BB%84%E5%90%88%E5%88%A4%E6%8D%AE%E4%B8%8E%E5%8A%A8%E6%80%81%E8%A7%84%E5%88%92/06.02.03_%E5%8A%A8%E6%80%81%E8%A7%84%E5%88%92%E4%B8%8E%E5%8E%8B%E7%BC%A9.md) |
| `kronecker/sections.py` — `choose_columns`、`witness`；`solver.lift` | 固定分裂型选列与提升 | 06.02.01、[06.03.01](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/6775dd8/docs/%E6%88%90%E6%9E%9C/06_Kronecker%E7%BB%93%E6%9E%84%E7%BA%A6%E5%8C%96/06.03_%E8%A1%8C%E6%A7%BD%E6%A8%A1%E5%9E%8B%E4%B8%8E%E5%A4%8D%E6%9D%82%E5%BA%A6/06.03.01_%E8%A1%8C%E6%A7%BD%E6%A8%A1%E5%9E%8B%E7%9A%84%E6%9C%80%E5%B0%8F%E9%98%B6.md) |
| `kronecker/solver.py` — `analyze` / `recover_witness` | DEC/OPT 只算到阶谱；FIND 才恢复见证 | 06.02.03、06.03.01 |
| `verification.py` | 独立复核 (5a)/(5b)（Smith 形） | 原始条件，00.01.02 |
| `bounds.py` | 谱下界 | [04.02.01](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/6775dd8/docs/%E6%88%90%E6%9E%9C/04_%E6%9C%80%E5%B0%8F%E9%98%B6%E4%B8%8E%E6%9E%84%E9%80%A0/04.02_%E8%B0%B1%E4%B8%8B%E7%95%8C%E4%B8%8E%E7%B4%A7%E6%80%A7/04.02.01_%E8%B0%B1%E4%B8%8B%E7%95%8C.md) |

## 三种行数约定

| API 的 `model` | 旧求解器模式 | 理论 |
|---|---|---|
| `row-slots` | `paper-ii` | 原始 q1 行槽模型（06.03.01） |
| `row-full-rank` | `row-full-rank` | 06.03.02 第一种变体 |
| `output-independent` | `output-independent` | 06.03.02 第二种变体 |

旧名 `paper-ii` 只在 `legacy/legacy_solver.py` 内部保留，公开 API 不暴露。

## 可观测空间的必要条件

约化使用

\[
\operatorname{row} L_0 \subseteq \mathcal O_C
:=\operatorname{row}\begin{bmatrix} C \\ CA \\ \vdots \\ CA^{n-1}\end{bmatrix},
\]

**不是** `row[C; CA]`。这是 (5a)+(5b) 的必要条件，不是额外建模假设：

令 \(\mathcal U=\ker\mathcal O_C\)，它是 \(A\)-不变子空间。由 (5a) 可写
\(LA=FL+GCA+JC\)；在 \(\mathcal U\) 上得到 \(LAu=FLu\)，故 \(L(\mathcal U)\) 是
\(F\)-不变子空间。若 \(L(\mathcal U)\neq0\)，取 \(F|_{L(\mathcal U)}\) 的特征向量 \(w\)，
特征值 \(\lambda_0\)，并取 \(u\in\mathcal U_{\mathbb C}\) 使 \(Lu=w\)。则
\((\lambda_0L-LA)u=0\)、\(Cu=CAu=0\)，但 \(Lu\neq0\)，于是铅笔核严格大于
\(\ker[L;CA;C]\)，与 (5b) 矛盾。因此 \(L(\mathcal U)=0\)，即
\(\operatorname{row}L\subseteq\mathcal O_C\)，特别地 \(\operatorname{row}L_0\subseteq\mathcal O_C\)。

所以这类输入被判为**不可行**（`DEC=False`，`OPT/FIND` 返回 `None`），不是“不支持”。
该结论只对全复谱条件成立，不自动适用于仅要求渐近稳定的观测器。

## DEC / OPT / FIND 的分工

`analyze()` 完成阶梯 → 右块 → 截面 profile → 动态规划，返回可行阶谱；
`decide` 与 `optimize` 只读这张表。只有 `find` 调用 `recover_witness()`
（`choose_columns`、`source_annihilator`、`lift`）。测试
`test_dec_and_opt_do_not_recover_witness` 会把 `recover_witness` 换成必抛异常的函数，
确认 DEC/OPT 仍能完成。

## 已知边界

- `bounds` 只实现谱下界，没有移植 FODC 的下界算法。
- 位复杂度：行槽版账本仍是候选结果（06.03.03/06.03.04）；本库只声称精确，不声称多项式时间上界。
- 尚未实现观测器矩阵、Sylvester 方程与极点配置（计划 0.2.0）。
