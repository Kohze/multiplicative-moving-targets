"""Exact controls for multiplicative.tex with rational shifts of both signs."""
from collections import defaultdict
from fractions import Fraction as R
from functools import lru_cache
from itertools import product, combinations, combinations_with_replacement
from math import gcd, prod, ceil, floor, comb

if not __debug__:
    raise RuntimeError("Run without -O. These checks rely on assertions.")


@lru_cache(None)
def primes(n):
    n = abs(n)
    out = set()
    k = 2
    while k * k <= n:
        if n % k == 0:
            out.add(k)
            while n % k == 0:
                n //= k
        k += 1
    if n > 1:
        out.add(n)
    return frozenset(out)


def kappa(ps):
    return prod((R(p - 1, p) for p in ps), start=R(1))


def allowed(n, ps):
    return all(n % p for p in ps)


def sweep(q, s, A, B, theta, phi, X, Y):
    """Joint factorial moments by endpoint integration on the unit interval.
    X,Y are full lengths before density normalization."""
    events = defaultdict(lambda: [0, 0])
    events[R(0)]
    events[R(1)]
    for j, (n, P, T, L) in enumerate(((q, A, theta, X), (s, B, phi, Y))):
        for p in range(ceil(min(0, n) - T - L / 2), floor(max(0, n) - T + L / 2) + 1):
            if not allowed(p, P):
                continue
            u, v = sorted(((p + T - L / 2) / n, (p + T + L / 2) / n))
            lo = max(R(0), u)
            hi = min(R(1), v)
            if lo < hi:
                events[lo][j] += 1
                events[hi][j] -= 1
    out = defaultdict(R)
    left = i = h = 0
    for t, (di, dh) in sorted(events.items()):
        for r, l in product(range(4), repeat=2):
            out[r, l] += (t - left) * comb(i, r) * comb(h, l)
        i += di
        h += dh
        left = t
    assert (i, h, left) == (0, 0, 1)
    return out


def offsets(X):
    for r in range(3):
        for U in combinations(range(1, ceil(X)), r):
            yield (0,) + U


def displacement(b, a, d, A, B, theta, phi, X, Y):
    """Compute the same 9 mixed moments from offset lists and local lifts."""
    out = defaultdict(R)
    for U, V in product(offsets(X), offsets(Y)):
        r, t = len(U), len(V)
        bound = (abs(a) * X + b * Y) / 2
        center = b * phi - a * theta
        for z in range(ceil(center - bound), floor(center + bound) + 1):
            p = pow(a, -1, b) * z % b
            h = (a * p - z) // b
            left = (p + theta + U[-1] - X / 2) / b
            right = (p + theta + X / 2) / b
            lo, hi = sorted(((h + phi + V[-1] - Y / 2) / a, (h + phi + Y / 2) / a))
            width = min(right, hi) - max(left, lo)
            if width <= 0:
                continue
            # The integration variable here is d times the uniform input.
            weight = R(1)
            for ell in A | B:
                good = sum(
                    (ell not in A or all((p + b * j + u) % ell for u in U))
                    and (ell not in B or all((h + a * j + v) % ell for v in V))
                    for j in range(ell)
                )
                weight *= R(good, ell)
            lifts = sum(
                all(allowed(p + b * j + u, A) for u in U)
                and all(allowed(h + a * j + v, B) for v in V)
                for j in range(d)
            )
            assert weight == R(lifts, d)
            out[r, t] += width * weight
    return out


def grids():
    count = 0
    for b, a, d in (
        (1, 1, 1),
        (1, -1, 6),
        (2, -1, 9),
        (3, 2, 4),
        (4, -3, 42),
        (5, 2, 5),
        (7, -4, 30),
        (6, 5, 7),
    ):
        for P in {primes(b * a * d), frozenset(), primes(15)}:
            A = P & primes(b * d)
            B = P & primes(a * d)
            for theta, phi in (
                (R(0), R(0)),
                (R(-4, 7), R(8, 3)),
                (R(10**25 + 1, 19), R(-17, 5)),
            ):
                for X, Y in ((R(1, 7), R(5, 6)), (R(7, 3), R(3)), (R(19, 5), R(23, 6))):
                    direct = sweep(b * d, a * d, A, B, theta, phi, X, Y)
                    calc = displacement(b, a, d, A, B, theta, phi, X, Y)
                    x, y = kappa(A) * X, kappa(B) * Y
                    assert direct[1, 0] == x and direct[0, 1] == y
                    assert direct[2, 0] <= x * x / 2 and direct[0, 2] <= y * y / 2
                    assert direct[1, 1] <= x * y + 4 ** len(primes(a * b)) * min(
                        x / b, y / abs(a)
                    )
                    for r, t in product(range(1, 4), repeat=2):
                        assert direct[r, t] == calc[r, t]
                        count += 1
    return count


def decreasing():
    """Exhaust all nonincreasing staircases on a 4 by 4 grid.
    Signed finite differences integrate both two-row joint counts and
    the tensor product of comparison measures on these downsets."""
    grid = 4
    shapes = [
        tuple(reversed(h)) for h in combinations_with_replacement(range(grid + 1), grid)
    ]
    checks = 0
    for b, a, d in ((1, -1, 6), (3, -2, 3), (4, 1, 5), (5, 3, 6)):
        A = primes(b * d)
        B = primes(a * d)
        rows = []
        upper = {}
        for theta, phi in ((R(0), R(0)), (R(2, 3), R(-27, 4))):
            joint = defaultdict(R)
            for i, j in product(range(1, grid + 1), repeat=2):
                x, y = R(i, grid), R(j, grid)
                joint[i, j] = sweep(
                    b * d, a * d, A, B, theta, phi, x / kappa(A), y / kappa(B)
                )[1, 1]
                upper[i, j] = x * y + 4 ** len(primes(a * b)) * min(x / b, y / abs(a))
                assert joint[i, j] <= upper[i, j]
            rows.append(joint)

        def integrate(M, N):
            small = {
                (i, j): M.get((i, j), 0)
                - M.get((i - 1, j), 0)
                - M.get((i, j - 1), 0)
                + M.get((i - 1, j - 1), 0)
                for i, j in upper
            }
            assert min(small.values()) >= 0
            return [
                sum(small[i, j] * N.get((U[i - 1], V[j - 1]), 0) for i, j in upper)
                for U, V in product(shapes, repeat=2)
            ]

        exact = integrate(*rows)
        bound = integrate(upper, upper)
        assert all(0 <= x <= y for x, y in zip(exact, bound))
        checks += len(bound)
    return checks


if __name__ == "__main__":
    print("Mixed factorial moments compared exactly", grids())
    print("Two-row staircase comparisons", decreasing())
