"""文献算例：Fernando 2026b 的 8 维系统（q_min = 4）。

依次演示 OPT、DEC、FIND、BOUND、VERIFY 五个接口。
"""

from _bootstrap import ensure_package

ensure_package()

import json  # noqa: E402
from pathlib import Path  # noqa: E402

import functional_observer as fo  # noqa: E402

data = json.loads(
    (Path(__file__).parents[1] / "tests" / "data" / "fernando_2026b.json").read_text(encoding="utf-8")
)
A, C, L0 = data["A"], data["C"], data["L0"]

print("== OPT ==")
opt = fo.optimize(A, C, L0)
print("可行阶谱:", opt.feasible_orders)
print("最小阶 q_min:", opt.q_min)

print("\n== DEC ==")
for q in (3, 4):
    print(f"DEC({q}) =", fo.decide(A, C, L0, q).feasible)

print("\n== FIND ==")
found = fo.find(A, C, L0)
print("q_min =", found.q_min, "，本次阶 q =", found.q)
print("增广功能矩阵 L =")
print(found.L)
print("新增自由行 R =")
print(found.R)

print("\n== VERIFY（独立复核） ==")
report = fo.verify(A, C, found.L, L0=L0, q=found.q)
print("valid =", report.valid)
print("(5a) =", report.algebraic, "，(5b) =", report.spectral)
print("规定行保留 =", report.details["prescribed_rows_preserved"])

print("\n== BOUND ==")
print("谱下界:", fo.lower_bound(A, C, L0).lower_bound)
