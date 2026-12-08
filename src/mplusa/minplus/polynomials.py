import string

import numpy as np

from .. import utils
from .base import add, mult, power
from .convention import ZERO, ZERO_COMPARISON
from .domain import validate_domain


class MultivariatePolynomial:
    """
    An implementation of a tropical polynomial with multiple variables.
    """

    def __init__(self, coefficients : np.ndarray) -> None:
        validate_domain(coefficients)
        self.coefficients = coefficients
        self.dimensions = len(self.coefficients.shape) + 1
        self._symbols = string.ascii_lowercase

    def __call__(self, *variables : float) -> float:
        if len(variables) != self.dimensions - 1:
            raise ValueError('The amount of variables and coefficients differs.')
        result = [ZERO]
        for indices, coefficient in np.ndenumerate(self.coefficients):
            powers : list[float] = []
            for variable_index, i in enumerate(indices):
                powers.append(power(variables[variable_index], i))
            result.append(mult(coefficient, *powers))
        result = add(*result)
        return float(result)

    def __str__(self) -> str:
        result = ''
        for indices, coefficient in np.ndenumerate(self.coefficients):
            if coefficient.is_integer():
                result += '(' + str(int(coefficient))
            elif ZERO_COMPARISON(coefficient):
                result += '(' + str(coefficient)
            else:
                result += '(∞'
            for variable_index, i in enumerate(indices):
                if i > 1:
                    result += ' * ' + self._symbols[variable_index] + '^' + str(i)
                elif i == 1:
                    result += ' * ' + self._symbols[variable_index]
            result += ') + '
        return result[:-3]

    def get_linear_hyperplanes(self) -> list[list[float|int]]:
        """
        Returns a list of coefficients of a linear equation for every hyperplane building the polynomial.
        """
        result = []
        for indices, coefficient in np.ndenumerate(self.coefficients):
            if coefficient == ZERO:
                continue
            hyperplane = [float(coefficient)]
            hyperplane.extend(indices)
            hyperplane.append(1)  # The coefficient of the last dimension (e.g. Z in 3D)
            result.append(
                [int(x) if x.is_integer() else float(x) for x in hyperplane]
            )
        return result


class Polynomial(MultivariatePolynomial):
    """
    An implementation of a tropical polynomial with a single variable.
    """

    def __init__(self, *coefficients : float) -> None:
        validate_domain(coefficients)
        super().__init__(np.array(coefficients))

    def get_line_intersections(self) -> list[list[float|int]]:
        """
        Returns a list of intersection points for the lines building the polynomial.
        """
        result = []
        lines = self.get_linear_hyperplanes()  # Hyperplanes are lines in this case
        for line in lines:  # Change the form of the equation to a + bx from a + bx + cy
            _ = line.pop()
        lines = filter(lambda x: len(x) == 2, utils.powerset(lines))
        for line_1, line_2 in lines:
            point = [(line_2[0] - line_1[0]) / (line_1[1] - line_2[1])]
            point.append(line_1[0] + line_1[1] * point[0])
            result.append(tuple(point))
        result = list(filter(lambda point: round(point[1], 8) == round(self(point[0]), 8), result))  # Filter out the points not belonging to the polynomial
        return result

    def get_roots(self) -> tuple[list[float|int], list[int]]:
        """
        Returns lists of roots of the polynomial and of their respective ranks (the amount of monomials attaining the value).
        """
        result = {}
        points = self.get_line_intersections()
        for point in points:
            if point[0] not in result:
                result[point[0]] = 1
            else:
                result[point[0]] += 1
        return list(result.keys()), list(result.values())
