# 旧求解器（迁移基线）

本目录只保存重构前的原研究求解器，用于新旧结果对照，不进入公开 API，也不作为依赖。

- `legacy_solver.py`：与 `q1-test-temp@a2b058f3` 的
  `workspace/kronecker/verification/general_solver/q1_paper2_general.py` 逐字节相同
  （blob `616390ce19fa6df6b5a20424b3be740913a84e8c`）。
- `fernando_2026b_input.json`：该求解器自带的 Fernando 2026b 八维算例输入。
- `fernando_2026b_result.json`：该求解器对应的输出结果。

## 迁移记录

- 原始仓库：`Zhengshuji/q1-test-temp`
- 基线提交：`a2b058f389d0e93cf2469f8c95294bddf940cda8`
- 原始路径：`workspace/kronecker/verification/general_solver/q1_paper2_general.py`
- 原始大小：41,591 字节 / 879 行
- 对应 tag：`migration-baseline-a2b058f3`

## 基线命令与结果

| 命令 | 结果 |
|---|---|
| `python legacy_solver.py --self-test` | exit 0，PASS（Fernando 2026b 算例、相似变换协变、多列选列、精确根分层、行模型回归） |
| `python legacy_solver.py --example` | n=8，右指数 [2,2]，可行阶 [4..8]，q_min=4，见证通过 |
| `python legacy_solver.py --example --q 3` | exit 1，`DEC(q=3) = False`，q_min=4 |
| `python legacy_solver.py --example --q 4` | exit 0，见证满足 (5a)(5b) |

这些结果现在由 `tests/test_legacy_parity.py` 的慢速测试**现场重跑**并与新实现对照，
不再保存为静态日志。

## 使用

```bash
cd legacy
python legacy_solver.py --self-test
python legacy_solver.py --example
python legacy_solver.py --example --q 4
```

## 命名说明

文件内部保留了历史命名（例如模式名 `paper-ii`、文档字符串中的 "Paper II"），
这是为了保持与原始文件的字节一致性；**公开接口与文档不使用这些名字**：
`paper-ii` 在软件中对应 `row-slots`，两个 8 维算例分别对应
Fernando 2026a（arXiv:2609.33615）与 Fernando 2026b（arXiv:2609.37992）。
