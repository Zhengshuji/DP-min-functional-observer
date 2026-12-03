"""快速开始：在最小阶处构造功能观测器行块（增广功能矩阵）。"""

from _bootstrap import ensure_package

ensure_package()

import functional_observer as fo  # noqa: E402

A = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
C = [[1, 0, 0]]
L0 = [[0, 0, 1]]

print("row-slots          :", fo.optimize(A, C, L0, model="row-slots"))
print("row-full-rank      :", fo.optimize(A, C, L0, model="row-full-rank"))
print("output-independent :", fo.optimize(A, C, L0, model="output-independent"))

result = fo.find(A, C, L0, model="output-independent")
print("最小阶 q_min =", result.q_min)
print("增广功能矩阵 L =")
print(result.L)
print("独立验证通过:", fo.verify(A, C, result.L).valid)
