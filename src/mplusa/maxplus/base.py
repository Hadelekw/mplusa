from .convention import ADD, IDENTITY, MULT, POW, ZERO
from .domain import validate_domain


def add(*args : float) -> float:
    """
    Tropical addition; performs validation and calulcates the extreme value.
    """
    validate_domain(args)
    return ADD(args)


def mult(*args : float) -> float:
    """
    Tropical multiplication; performs validation and calculates the sum.
    """
    validate_domain(args)
    return MULT(args) if ZERO not in args else ZERO


def power(*args : float) -> float:
    """
    Tropical exponentiation; performs validation and calculates the product.
    """
    validate_domain(args)
    return POW(args) if ZERO not in args else ZERO


def modulo(a : float, t : int) -> float:
    """
    Tropical modulo; performs validation and calculates the difference between
    the argument a and the largest multiply of t lesser than the minuend.
    """
    validate_domain([a, t])
    if a < 0 or t < 0:
        raise ValueError('The modulo operator is only defined for positive numbers.')
    if a in [ZERO, IDENTITY] or t in [ZERO, IDENTITY]:
        return a
    return a - (a // t) * t
