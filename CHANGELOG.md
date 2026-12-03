# 更新记录

## 未发布（0.1.0）

- 首个软件版本：精确最小阶功能观测器求解器。
- 将 `q1-test-temp@a2b058f3` 的 Kronecker 原型按字节迁入 `legacy/legacy_solver.py`，
  迁移记录与基线结果说明见 `legacy/`。
- 新包结构：`core`、`kronecker/{reduction,sections,selection,solver}`、
  `verification`、`bounds`、`results`、`api`。
- 公开接口：`decide`、`optimize`、`find`、`lower_bound`、`verify`。
- 三种行数约定：`row-slots`、`row-full-rank`、`output-independent`。
- 独立验证器：直接检查原始 (5a) 与全部有限复 `λ` 的 (5b)（Smith 形），
  并检查规定行保留与模型秩约束。
- 测试：两个 8 维文献算例、三模型谱与空档、逐阶一致性、篡改拒绝、退化输入、
  旧求解器慢速对照。
- 已知缺口：行槽版位复杂度仍是候选理论结果；观测器矩阵恢复（Sylvester/极点配置）
  留到 0.2.0。
