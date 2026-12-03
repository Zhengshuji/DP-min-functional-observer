import json
from pathlib import Path

import pytest

import functional_observer as fo

DATA = Path(__file__).parent / "data"


def cases():
    out = []
    for path in sorted(DATA.glob("*.json")):
        d = json.loads(path.read_text(encoding="utf-8"))
        if "expected_q_min" in d:
            out.append((path.stem, d))
    return out


@pytest.mark.parametrize("name,data", cases(), ids=[c[0] for c in cases()])
def test_reference_system(name, data):
    opt = fo.optimize(data["A"], data["C"], data["L0"], model=data.get("model", "row-slots"))
    assert opt.q_min == data["expected_q_min"]
    if "expected_orders" in data:
        assert list(opt.feasible_orders) == data["expected_orders"]
    res = fo.find(data["A"], data["C"], data["L0"], model=data.get("model", "row-slots"))
    assert res.verification.valid
