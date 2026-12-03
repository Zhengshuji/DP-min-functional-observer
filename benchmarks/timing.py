"""对两个文献算例分阶段计时。

这是经验数据，只用于观察各阶段的相对开销，不作为位复杂度证明。
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import functional_observer as fo
from functional_observer.core import as_matrix
from functional_observer.kronecker import solver

ROOT = Path(__file__).resolve().parents[1]
CASES = [
    ("Fernando 2026a", "fernando_2026a.json"),
    ("Fernando 2026b", "fernando_2026b.json"),
]


def run(name: str, filename: str) -> None:
    data = json.loads((ROOT / "tests" / "data" / filename).read_text(encoding="utf-8"))
    A = as_matrix(data["A"], "A")
    C = as_matrix(data["C"], "C", A.cols)
    L0 = as_matrix(data["L0"], "L0", A.cols)

    t0 = time.perf_counter()
    analysis = solver.analyze(A, C, L0, "row-slots")
    t1 = time.perf_counter()

    order = min(analysis.orders)
    t2 = time.perf_counter()
    L = solver.recover_witness(analysis, order)
    t3 = time.perf_counter()

    t4 = time.perf_counter()
    report = fo.verify(A, C, L, L0=L0, q=order)
    t5 = time.perf_counter()

    print(f"\n{name}: n={analysis.n}, p={analysis.p}, q_min={order}, "
          f"orders={analysis.orders}")
    print(f"  约化 + 截面 + DP : {(t1 - t0) * 1000:8.1f} ms")
    print(f"  见证恢复         : {(t3 - t2) * 1000:8.1f} ms")
    print(f"  独立验证         : {(t5 - t4) * 1000:8.1f} ms")
    print(f"  验证结果         : {report.valid}")


def main() -> None:
    for name, filename in CASES:
        run(name, filename)


if __name__ == "__main__":
    main()
