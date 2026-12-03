# 旧求解器（迁移基线）

本目录只保存重构前的原研究求解器，用于新旧结果对照，不进入公开 API，也不作为依赖。

- `legacy_solver.py`：与 `q1-test-temp@a2b058f3` 的
  `workspace/kronecker/verification/general_solver/q1_paper2_general.py` 逐字节相同。
- `fernando_2026b_input.json`：该求解器自带的 Fernando 2026b 八维算例输入。
- `fernando_2026b_result.json`：该求解器对应的输出结果。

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

迁移来源与 SHA 记录见 `../baseline/PROVENANCE.md`。
