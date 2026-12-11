"""Certify the two portraits by exact integer and rational arithmetic."""
from collections import Counter
from fractions import Fraction
from math import gcd

INFINITY = (1, 0)
NUMERATOR = (390, 2033, -3203, 390)
DENOMINATOR = (780, -1170, -1170, 780)
FIBERS = {
    (1, 2): (INFINITY, (0, 1), (1, 1)),
    INFINITY: ((1, 2), (2, 1), (-1, 1)),
    (0, 1): ((-13, 2), (2, 15), (15, 13)),
    (1, 1): ((-2, 13), (13, 15), (15, 2)),
    (15, 13): ((-1, 5), (5, 6), (6, 1)),
    (-2, 13): ((-5, 1), (1, 6), (6, 5)),
}


def trim(poly):
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def multiply(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i+j] += a*b
    return result


def difference(left, right):
    size = max(len(left), len(right))
    return [(left[i] if i < len(left) else 0)
            - (right[i] if i < len(right) else 0) for i in range(size)]


def polynomial_gcd(left, right):
    left = trim(list(map(Fraction, left)))
    right = trim(list(map(Fraction, right)))
    while right:
        while left and len(left) >= len(right):
            shift = len(left) - len(right)
            factor = left[-1] / right[-1]
            for j, coefficient in enumerate(right):
                left[shift+j] -= factor*coefficient
            trim(left)
        left, right = right, left
    return tuple(value / left[-1] for value in left)


def derivative(poly):
    return [i*coefficient for i, coefficient in enumerate(poly) if i]


def geometric_checks(numerator, denominator):
    p, q = list(reversed(numerator)), list(reversed(denominator))
    assert numerator[0] and denominator[0]
    assert polynomial_gcd(p, q) == (1,)
    fixed = difference(p, [0] + q)
    critical = difference(multiply(derivative(p), q), multiply(p, derivative(q)))
    assert polynomial_gcd(fixed, critical) == (1,)
    print(f'degree=3 gcd(P,Q)=1 gcd(P-xQ,P\'Q-PQ\')=1 '
          f'f(infinity)={Fraction(numerator[0], denominator[0])}')


def value(poly, point):
    x, y = point
    return sum(coefficient*x**(3-j)*y**j for j, coefficient in enumerate(poly))


def image(numerator, denominator, point):
    a, b = value(numerator, point), value(denominator, point)
    factor = gcd(a, b)
    assert factor
    if b < 0 or (b == 0 and a < 0):
        factor = -factor
    return a // factor, b // factor


def label(point):
    a, b = point
    return str(Fraction(a, b)) if b else 'infinity'


def verify_fibers():
    edges = {}
    for target, sources in FIBERS.items():
        a, b = target
        coefficients = [b*p-a*q for p, q in zip(NUMERATOR, DENOMINATOR)]
        factorization = [1]
        for source in sources:
            x, y = source
            assert gcd(x, y) == 1 and (y > 0 or source == INFINITY)
            assert image(NUMERATOR, DENOMINATOR, source) == target
            assert source not in edges
            edges[source] = target
            factorization = multiply(factorization, [y, -x])
        pivot = next(j for j, coefficient in enumerate(factorization) if coefficient)
        scale = Fraction(coefficients[pivot], factorization[pivot])
        assert scale and coefficients == [scale*v for v in factorization]
        print(f'{", ".join(map(label, sources))} -> {label(target)}; '
              f'homogeneous fiber scale={scale}')
    assert len(edges) == 18 and set(edges.values()) <= edges.keys()
    depths = Counter()
    cycle = {INFINITY, (1, 2)}
    assert edges[INFINITY] == (1, 2) and edges[(1, 2)] == INFINITY
    for point in edges:
        distance = 0
        while point not in cycle:
            assert distance < len(edges)
            distance += 1
            point = edges[point]
        depths[distance] += 1
    assert depths == {0: 2, 1: 4, 2: 6, 3: 6}
    print(f'distinct forward-invariant points={len(edges)}; depths={sorted(depths.items())}')


def verify_prior_example():
    p, q = (8, 52, 34, -220), (1, 26, 140, 220)
    geometric_checks(p, q)
    points = {(-22, 5), (-11, 1), (-11, 4), (-10, 1), (-10, 3), (-8, 1),
              (-7, 2), (-5, 1), (-4, 1), (-3, 1), (-2, 1), (-1, 1), (0, 1)}
    assert len(points) == 13 and {image(p, q, x) for x in points} <= points
    cycle = [(-2, 1), (-4, 1), (-3, 1), (-10, 1), (-8, 1), (-5, 1)]
    assert [image(p, q, x) for x in cycle] == cycle[1:] + cycle[:1]
    print(f'Hutz example: distinct forward-invariant points={len(points)}')


if __name__ == '__main__':
    print('Exact arithmetic; seed=none; candidate input sizes=18 and 13 points')
    geometric_checks(NUMERATOR, DENOMINATOR)
    verify_fibers()
    verify_prior_example()
