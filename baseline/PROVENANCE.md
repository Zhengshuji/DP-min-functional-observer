# 迁移基线说明

- 原始仓库：`Zhengshuji/q1-test-temp`
- 基线提交：`a2b058f389d0e93cf2469f8c95294bddf940cda8`
- 原始路径：`workspace/kronecker/verification/general_solver/q1_paper2_general.py`
- 原始大小：41,591 字节 / 879 行
- 迁入副本：`legacy/legacy_solver.py`（与原始文件逐字节相同）
- 该副本同时对应 tag `migration-baseline-a2b058f3`

## 基线命令与结果

| 命令 | 结果 |
|---|---|
| `python legacy_solver.py --self-test` | exit 0，PASS（Fernando 2026b 算例、相似变换协变、多列选列、精确根分层、行模型回归） |
| `python legacy_solver.py --example` | n=8，右指数 [2,2]，可行阶 [4..8]，q_min=4，见证通过 |
| `python legacy_solver.py --example --q 3` | exit 1，`DEC(q=3) = False`，q_min=4 |
| `python legacy_solver.py --example --q 4` | exit 0，见证满足 (5a)(5b) |

原始输出见 `self-test.txt`、`example.txt`、`example_q3.txt`、`example_q4.txt`。

说明：`legacy_solver.py` 内部的模式名 `paper-ii` 是历史命名，只保留在迁移基线里，
公开 API 使用 `row-slots`。
