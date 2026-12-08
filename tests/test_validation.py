from inspect import getmembers, isfunction
from math import inf

import numpy as np
import pytest
from _utils import get_module_functions

from mplusa.maxplus import base as maxplus_base
from mplusa.maxplus import matrices as maxplus_matrices
from mplusa.minplus import base as minplus_base
from mplusa.minplus import matrices as minplus_matrices

INVALID_MATRIX = np.array([
    [inf, 0, 1],
    [1 + 1j, -inf, 3],
    [1, 2, 3],
])

TEST_CASES = [
    {  # Test minplus base against -inf
        'funcs': get_module_functions(minplus_base),
        'args': [1, -inf],
    },
    {  # Test minplus base against complex numbers
        'funcs': get_module_functions(minplus_base),
        'args': [1, 1 + 1j],
    },
    {  # Test maxplus base against inf
        'funcs': get_module_functions(maxplus_base),
        'args': [1, inf],
    },
    {  # Test maxplus base against complex numbers
        'funcs': get_module_functions(maxplus_base),
        'args': [1, 1 + 1j]
    },
    {  # Test basic minplus functions for binary operations on matrices against -inf and complex numbers
        'funcs': [
            minplus_matrices.add_matrices,
            minplus_matrices.mult_matrices,
            minplus_matrices.mult_arrays,
        ],
        'args': [INVALID_MATRIX, INVALID_MATRIX]
    },
    {  # Test basic maxplus functions for binary operations on matrices against inf and complex numbers
        'funcs': [
            maxplus_matrices.add_matrices,
            maxplus_matrices.mult_matrices,
            maxplus_matrices.mult_arrays,
        ],
        'args': [INVALID_MATRIX, INVALID_MATRIX]
    },
    {  # Test minplus power matrix against -inf and complex numbers
        'funcs': [minplus_matrices.power_matrix],
        'args': [INVALID_MATRIX, 1],
    },
    {  # Test maxplus power matrix against inf and complex numbers
        'funcs': [maxplus_matrices.power_matrix],
        'args': [INVALID_MATRIX, 1],
    },
    {  # Test minplus modulo matrices against -inf, complex numbers, and negative numbers
        'funcs': [minplus_matrices.modulo_matrices],
        'args': [INVALID_MATRIX, np.array([[-1], [1], [1]])]
    },
    {  # Test maxplus modulo matrices against inf, complex numbers, and negative numbers
        'funcs': [maxplus_matrices.modulo_matrices],
        'args': [INVALID_MATRIX, np.array([[1], [1], [1]])]
    },
    {  # Test minplus unary operations against -inf and complex numbers
        'funcs': [
            minplus_matrices.kleene_star,
            minplus_matrices.kleene_star_series,
            minplus_matrices.kleene_plus,
            minplus_matrices.kleene_plus_series,
            minplus_matrices.tdet,
            minplus_matrices.is_matrix_singular,
            minplus_matrices.matrix_rank_tropical,
            minplus_matrices.power_algorithm,
            minplus_matrices.karp_algorithm,
            minplus_matrices.kleene_star_algorithm,
            minplus_matrices.modified_kleene_star_algorithm,
        ],
        'args': [INVALID_MATRIX],
    },
    {  # Test maxplus unary operations against inf and complex numbers
        'funcs': [
            maxplus_matrices.kleene_star,
            maxplus_matrices.kleene_star_series,
            maxplus_matrices.kleene_plus,
            maxplus_matrices.kleene_plus_series,
            maxplus_matrices.tdet,
            maxplus_matrices.is_matrix_singular,
            maxplus_matrices.matrix_rank_tropical,
            maxplus_matrices.power_algorithm,
            maxplus_matrices.karp_algorithm,
            maxplus_matrices.kleene_star_algorithm,
            maxplus_matrices.modified_kleene_star_algorithm,
        ],
        'args': [INVALID_MATRIX],
    }
]

@pytest.mark.parametrize('test_case', TEST_CASES)
def test_validation(test_case):
    for func in test_case['funcs']:
        with pytest.raises(ValueError):
            func(*test_case['args'])
