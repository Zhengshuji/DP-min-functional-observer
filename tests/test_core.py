import pytest

from functional_observer.core import (
    as_rational,
    columns,
    compress,
    matrix_from_data,
    observability_matrix,
    rank,
    row_basis,
)
from sympy import Matrix, Rational


def test_as_rational_exact_decimal():
    assert as_rational("1/3") == Rational(1, 3)
    assert as_rational(0.1) == Rational(1, 10)
    assert as_rational("-2/5") == Rational(-2, 5)


def test_matrix_from_data_rejects_ragged():
    with pytest.raises(ValueError):
        matrix_from_data([[1, 2], [3]], "A")


def test_matrix_from_data_empty_with_width():
    M = matrix_from_data([], "L0", 3)
    assert M.rows == 0 and M.cols == 3


def test_rank_and_row_basis():
    M = Matrix([[1, 2], [2, 4]])
    assert rank(M) == 1
    assert row_basis(M).rows == 1


def test_columns_and_nullspace():
    A = Matrix([[1, 0], [0, 0]])
    N = columns(2, A.nullspace())
    assert N.cols == 1
    assert A * N == Matrix.zeros(2, 1)


def test_observability_matrix_stops_at_rank_saturation():
    A = Matrix([[1, 0], [0, 2]])
    C = Matrix([[1, 1]])
    O = observability_matrix(A, C)
    assert rank(O) == 2


def test_compress_shapes():
    A = Matrix([[0, 1], [0, 0]])
    C = Matrix([[1, 0]])
    L0 = Matrix([[0, 1]])
    data = compress(A, C, L0)
    n = 2
    assert data["N"].rows == n
    assert data["H"] == L0 * data["N"]
    assert data["HA"] == L0 * A * data["N"]
