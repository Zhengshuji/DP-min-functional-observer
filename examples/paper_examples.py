"""Paper example: the 8-dimensional instance (q_min = 4)."""

import json
from pathlib import Path

import functional_observer as fo

data = json.loads((Path(__file__).parents[1] / "tests" / "data" / "fernando_2026b.json").read_text(encoding="utf-8"))

opt = fo.optimize(data["A"], data["C"], data["L0"])
print("feasible orders:", opt.feasible_orders)
print("q_min:", opt.q_min)
print("DEC(3):", fo.decide(data["A"], data["C"], data["L0"], 3).feasible)
print("DEC(4):", fo.decide(data["A"], data["C"], data["L0"], 4).feasible)

witness = fo.find(data["A"], data["C"], data["L0"])
print("witness rows:", witness.L.rows)
print("verified:", witness.verification.valid)
print("lower bound:", fo.lower_bound(data["A"], data["C"], data["L0"]).lower_bound)
