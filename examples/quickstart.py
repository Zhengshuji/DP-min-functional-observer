"""Quick start: minimum-order functional observer at the minimum order."""

import functional_observer as fo

A = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
C = [[1, 0, 0]]
L0 = [[0, 0, 1]]

print("row-slots           :", fo.optimize(A, C, L0, model="row-slots"))
print("row-full-rank       :", fo.optimize(A, C, L0, model="row-full-rank"))
print("output-independent  :", fo.optimize(A, C, L0, model="output-independent"))

result = fo.find(A, C, L0, model="output-independent")
print("q_min =", result.q_min)
print("L =")
print(result.L)
print("verified:", fo.verify(A, C, result.L).valid)
