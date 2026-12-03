"""q = r0 处的完备独立判定与 DEC 的对照。"""

import json
from pathlib import Path

import pytest

import functional_observer as fo
from independent_r0 import decide_r0

DATA = Path(__file__).parent / "data"

CASES = [
    ("acceptance_3", [[0, 1, 0], [0, 0, 1], [0, 0, -1]], [[1, 0, 0]], [[0, 0, 1]]),
    ("unobservable_2", [[0, 0], [0, 0]], [[1, 0]], [[0, 1]]),
    ("dependent_2", [[0, 1], [0, 0]], [[1, 0]], [[0, 1], [0, 1]]),
]


@pytest.mark.parametrize("name,A,C,L0", CASES, ids=[c[0] for c in CASES])
def test_dec_r0_matches_independent_check(name, A, C, L0):
    r0 = len(L0)
    expected = decide_r0(A, C, L0)
    assert fo.decide(A, C, L0, r0).feasible == expected


def test_dec_r0_on_fernando_2026b():
    d = json.loads((DATA / "fernando_2026b.json").read_text(encoding="utf-8"))
    r0 = len(d["L0"])
    # 该例 q_min = 4 > r0 = 2，因此 q = r0 不可行。
    assert decide_r0(d["A"], d["C"], d["L0"]) is False
    assert fo.decide(d["A"], d["C"], d["L0"], r0).feasible is False
