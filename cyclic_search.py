"""Exact bounded reverse-orbit search for cubics with a cyclic deck group."""
import argparse
from math import gcd
from time import monotonic

INF = (1, 0)
ZERO = (0, 1)
ONE = (1, 1)


def normalize(a, b):
    factor = gcd(a, b)
    if b < 0 or (b == 0 and a < 0):
        factor = -factor
    return a // factor, b // factor


def deck(x):
    return normalize(x[1], x[1] - x[0])


def quotient(x):
    a, b = x
    return normalize(a**3 - 3*a*b*b + b**3, a*b*(a-b))


def points(height):
    yield INF
    for b in range(1, height + 1):
        for a in range(-height, height + 1):
            if gcd(a, b) == 1:
                yield a, b


def interpolation(xs, ys):
    """Return an integer matrix for the unique M taking xs to ys."""
    def basis(first, second, third):
        a, c = first
        b, d = second
        e, f = third
        k = e*d - f*b
        l = a*f - c*e
        return a*k, b*l, c*k, d*l

    a, b, c, d = basis(*xs)
    e, f, g, h = basis(*ys)
    matrix = (e*d-f*c, -e*b+f*a, g*d-h*c, -g*b+h*a)
    common = gcd(*matrix)
    if next(x for x in matrix if x) < 0:
        common = -common
    return tuple(x // common for x in matrix)


def reverse(matrix, seeds, fibers):
    a, b, c, d = matrix
    seen = set(seeds)
    pending = list(seen)
    while pending:
        x, y = pending.pop()
        q = normalize(d*x-b*y, a*y-c*x)
        for p in fibers.get(q, ()):
            if p not in seen:
                seen.add(p)
                pending.append(p)
    return seen


def search(height, anchor_height):
    fibers = {}
    for x in points(height):
        q = quotient(x)
        if q not in fibers:
            y = deck(x)
            fibers[q] = (x, y, deck(y))
    anchors = {x: quotient(x) for x in points(anchor_height)}
    finite = [(x, q) for x, q in anchors.items() if q != INF]
    quotient_anchors = {}
    for x, q in finite:
        quotient_anchors.setdefault(q, x)

    start = monotonic()
    count = 0
    best = 0
    counts = {}
    cache = set()
    print(f'height={height} anchor_height={anchor_height} seed=none '
          f'fibers={len(fibers)} anchor_points={len(anchors)}', flush=True)

    def test(kind, v, w, targets, seeds):
        nonlocal count, best
        if len(set(targets)) != 3:
            return False
        matrix = interpolation((INF, v, w), targets)
        if matrix in cache:
            return False
        cache.add(matrix)
        count += 1
        counts[kind] = counts.get(kind, 0) + 1
        found = reverse(matrix, seeds, fibers)
        if len(found) > best:
            best = len(found)
            print(f'{count=} {kind=} {best=} {matrix=} {seeds=} '
                  f'points={sorted(found)}', flush=True)
        return best >= 15

    for i, (v, qv) in enumerate(finite):
        for qw in quotient_anchors:
            if qw == qv:
                continue
            if any((
                test('fixed two branches', qv, qw, (INF, ZERO, ONE), (INF,)),
                test('fixed tail', qv, qw, (INF, ZERO, v), (INF,)),
                test('2-cycle tail-0', qv, qw, (v, INF, ZERO), (INF, v)),
                test('2-cycle tail-1', qv, qw, (v, INF, ONE), (INF, v)),
            )):
                print(f'{count=} {counts=} elapsed={monotonic()-start:.2f}s')
                return True
        for w, qw in finite:
            if qw != qv and test('3-cycle', qv, qw, (v, w, INF), (INF, v, w)):
                print(f'{count=} {counts=} elapsed={monotonic()-start:.2f}s')
                return True
        if i % 100 == 0:
            cache.clear()
    print(f'{count=} {counts=} elapsed={monotonic()-start:.2f}s max={best}')
    return False


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--height', type=int, default=160)
    parser.add_argument('--anchor-height', type=int, default=30)
    args = parser.parse_args()
    search(args.height, args.anchor_height)
