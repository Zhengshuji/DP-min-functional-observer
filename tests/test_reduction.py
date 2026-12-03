import functional_observer as fo
from sympy import Matrix, eye, zeros

from functional_observer.core import rank
from functional_observer.kronecker.reduction import observability_staircase
from functional_observer.kronecker.solver import solve_full_rank


shift = Matrix([[0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
C1 = eye(4)[[3], :]


def test_observability_staircase_rank():
    observable, increments = observability_staircase(shift, C1)
    assert rank(observable) == 4
    assert sum(increments) == 4


def test_single_right_block_gap_row_full_rank():
    orders, witness = solve_full_rank(shift, C1, zeros(0, 4))
    assert orders == (0, 1, 3, 4)
    assert witness is not None


def test_single_right_block_via_api():
    opt = fo.optimize(shift.tolist(), C1.tolist(), [], model="row-full-rank")
    assert opt.feasible_orders == (0, 1, 3, 4)
    assert opt.q_min == 0
