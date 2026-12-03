"""Slow parity checks against the vendored legacy solver (migration baseline)."""

import importlib.util
import json
from pathlib import Path

import pytest

import functional_observer as fo

ROOT = Path(__file__).parents[1]
VENDOR = ROOT / "vendor" / "q1_paper2_general.py"
DATA = Path(__file__).parent / "data"


def legacy():
    spec = importlib.util.spec_from_file_location("legacy_solver", VENDOR)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.slow
def test_legacy_parity_8dim():
    mod = legacy()
    d = json.loads((DATA / "fernando_2026b.json").read_text(encoding="utf-8"))
    A = mod.matrix_from_data(d["A"], "A")
    C = mod.matrix_from_data(d["C"], "C", A.cols)
    L0 = mod.matrix_from_data(d["L0"], "L0", A.cols)
    res = mod.solve_instance(A, C, L0, mode="paper-ii")
    opt = fo.optimize(d["A"], d["C"], d["L0"])
    assert res["q_min"] == opt.q_min == 4
    assert tuple(res["feasible_orders"]) == opt.feasible_orders


@pytest.mark.slow
def test_legacy_parity_gaps():
    mod = legacy()
    d = json.loads((DATA / "row_full_rank_gap.json").read_text(encoding="utf-8"))
    A = mod.matrix_from_data(d["A"], "A")
    C = mod.matrix_from_data(d["C"], "C", A.cols)
    L0 = mod.matrix_from_data(d["L0"], "L0", A.cols)
    res = mod.solve_instance(A, C, L0, mode="row-full-rank")
    opt = fo.optimize(d["A"], d["C"], d["L0"], model="row-full-rank")
    assert tuple(res["feasible_orders"]) == opt.feasible_orders == (0, 1, 3, 4)
