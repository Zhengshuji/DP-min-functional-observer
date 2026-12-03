from sympy import Matrix, Poly, QQ, symbols

from functional_observer.kronecker.selection import (
    independent_representatives,
    rank_at_roots,
)

t = symbols("t")


def test_rank_at_roots_nonreal_and_real():
    f = Poly((t ** 2 + 1) * (t - 2), t, domain=QQ)
    M = Matrix([[t ** 2 + 1, 0], [0, t - 2]])
    assert rank_at_roots(M, f) == 1


def test_rank_at_roots_without_strata_uses_rank():
    f = Poly(1, t, domain=QQ)
    M = Matrix([[1, 0], [0, 1]])
    assert rank_at_roots(M, f) == 2


def test_independent_representatives_partition_matroid():
    # labels[i] is the group of ground element i; at most one per group.
    labels = [0, 0, 1, 1]
    independent = lambda idx: len({labels[i] for i in idx}) == len(idx)
    picked = independent_representatives(labels, independent)
    assert len(picked) == 2
    assert len({labels[i] for i in picked}) == 2


def test_independent_representatives_only_one_group():
    labels = [0, 0]
    independent = lambda idx: len({labels[i] for i in idx}) == len(idx)
    picked = independent_representatives(labels, independent)
    assert len(picked) == 1
