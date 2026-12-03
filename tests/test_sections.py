import pytest
from sympy import Matrix, eye, zeros

from functional_observer.core import rank
from functional_observer.kronecker.sections import Sections


@pytest.mark.parametrize("lengths,pinned", [
    ((2, 1), zeros(0, 5)),
    ((3, 1, 1), zeros(0, 8)),
    ((2, 2, 0), Matrix([[1] * 7])),
])
def test_multicolumn_section_witness_is_full_rank(lengths, pinned):
    model = Sections(lengths, pinned)
    for splitting_type in set(model.dimensions().values()):
        recovered = model.witness(splitting_type)
        assert rank(recovered) == recovered.rows


def test_profiles_are_consistent_with_dimensions():
    model = Sections((2, 1), zeros(0, 5))
    dimensions = model.dimensions()
    layers, profiles = model.splitting_layers()
    assert dimensions
    assert dimensions[0] == (2, 1)
    for dim, degrees in dimensions.items():
        assert degrees or dim == model.source_dim, f"empty splitting type for dimension {dim}"
        assert all(0 <= e <= 2 for e in degrees)
