"""文献算例：Fernando 2026b 的 8 维系统（q_min = 4）。"""

from _bootstrap import ensure_package

ensure_package()

import json  # noqa: E402
from pathlib import Path  # noqa: E402

import functional_observer as fo  # noqa: E402

data = json.loads(
    (Path(__file__).parents[1] / "tests" / "data" / "fernando_2026b.json").read_text(encoding="utf-8")
)

opt = fo.optimize(data["A"], data["C"], data["L0"])
print("可行阶谱:", opt.feasible_orders)
print("最小阶 q_min:", opt.q_min)
print("DEC(3):", fo.decide(data["A"], data["C"], data["L0"], 3).feasible)
print("DEC(4):", fo.decide(data["A"], data["C"], data["L0"], 4).feasible)

witness = fo.find(data["A"], data["C"], data["L0"])
print("见证行数:", witness.L.rows)
print("独立验证通过:", witness.verification.valid)
print("谱下界:", fo.lower_bound(data["A"], data["C"], data["L0"]).lower_bound)
