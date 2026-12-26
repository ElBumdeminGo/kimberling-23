"""Exact segment decoder for Kimberling problem 23. Python 3.10+, no dependencies.

A seed uses the polynomial X**d + h[d-1] X**(d-1) + ... + h[0].
Inputs to Segment.step are ranks, not signed carries. A frozen segment is
a rational output. See paper.md for the theorem and the proof.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from typing import Iterator

Vector = tuple[int, ...]
Row = tuple[F, ...]
Point = tuple[F, Row]


def dot(h: Vector, y: Row) -> F:
    return sum((c * r for c, r in zip(h, y, strict=True)), F(0))


def _mix(p: Point, q: Point, s: F) -> Point:
    return (p[0] + s * (q[0] - p[0]),
            tuple(x + s * (y - x) for x, y in zip(p[1], q[1], strict=True)))


def _clip(p: Point, q: Point) -> tuple[Point, Point] | None:
    """Intersect a segment with all half spaces 0 <= y[i] <= t."""
    left, right = F(0), F(1)
    for x, y in zip(p[1], q[1], strict=True):
        for lo, hi in ((x, y), (p[0] - x, q[0] - y)):
            if lo < 0 and hi < 0:
                return None
            if lo < 0:
                left = max(left, lo / (lo - hi))
            elif hi < 0:
                right = min(right, lo / (lo - hi))
            if left > right:
                return None
    return _mix(p, q, left), _mix(p, q, right)


def _check_vectors(h: Vector, u: Vector) -> None:
    if not h or len(h) != len(u) or any(type(z) is not int for z in (*h, *u)):
        raise ValueError("h and u must be nonempty integer tuples of equal length")
    if u[0] < 1 or any(y < 2*x for x, y in zip(u, u[1:])):
        raise ValueError("u must be positive and at least double at each step")


@dataclass(frozen=True)
class Segment:
    h: Vector
    left: Point
    right: Point

    @classmethod
    def seed(cls, h: Vector, u: Vector, v: Vector, a: F, b: F) -> Segment:
        _check_vectors(h, u)
        if len(h) != len(v) or any(type(z) is not int for z in v):
            raise ValueError("v must be an integer vector of the same length")
        a, b = F(a), F(b)
        if not 0 < a < b < 1:
            raise ValueError("need 0 < a < b < 1")

        def point(t: F) -> Point:
            return t, tuple(k - t*m for m, k in zip(u, v, strict=True))

        clipped = _clip(point(a), point(b))
        if clipped is None:
            return cls.frozen(h, a)
        return cls(h, *clipped)

    @classmethod
    def frozen(cls, h: Vector, t: F) -> Segment:
        point = (t, (F(0),) * len(h))
        return cls(h, point, point)

    @property
    def bounds(self) -> tuple[F, F]:
        return self.left[0], self.right[0]

    @property
    def width(self) -> F:
        return self.right[0] - self.left[0]

    @property
    def alphabet_size(self) -> int:
        return 2 * (1 + sum(map(abs, self.h))) + 1

    def choices(self) -> range:
        """All possible next signed carries, in ascending order."""
        if not self.width:
            return range(0)
        a, y = self.left
        b, z = self.right
        s, t = dot(self.h, y), dot(self.h, z)
        # The difference of the new last coordinates is independent of w.
        if t - s < 2 * (y[-1] - z[-1]):
            return range(0)
        # The projection of a convex strip onto the carry axis is an interval.
        return range(ceil(min(s, t)), floor(max(s + a, t + b)) + 1)

    def step(self, rank: int) -> tuple[Segment, int | None]:
        """Decode one unrestricted symbol and also return the carry used."""
        if type(rank) is not int or not 0 <= rank < self.alphabet_size:
            raise ValueError("rank outside the input alphabet")
        choices = self.choices()
        count = choices.stop - choices.start
        if count <= 0:
            return Segment.frozen(self.h, self.left[0]), None
        w = choices.start + rank % count

        def shift(p: Point) -> Point:
            t, y = p
            return t, y[1:] + (w - dot(self.h, y),)

        clipped = _clip(shift(self.left), shift(self.right))
        if clipped is None:
            raise ArithmeticError("projected carry did not intersect the segment")
        return Segment(self.h, *clipped), w


def seeds() -> Iterator[tuple[Vector, Vector]]:
    """Fair enumeration of (h,u) for the diagonal construction, by height."""
    height = 1
    while True:
        for d in range(1, height.bit_length() + 1):
            for u in product(range(1, height + 1), repeat=d):
                if any(y < 2*x for x, y in zip(u, u[1:])):
                    continue
                for h in product(range(-height, height + 1), repeat=d):
                    if max(u[-1], *map(abs, h)) == height:
                        yield h, u
        height += 1


def escape(a: F, b: F, h: Vector, u: Vector) -> tuple[F, F, int | None]:
    """An open gap inside (a,b) avoiding this doubling seed, or the full
    interval if doubling fails before the required scale is reached."""
    _check_vectors(h, u)
    a, b = F(a), F(b)
    if not 0 < a < b < 1:
        raise ValueError("need 0 < a < b < 1")
    while u[-1] * (b - a) < 2:
        m = -sum(c * n for c, n in zip(h, u, strict=True))
        if m < 2*u[-1]:
            return a, b, None
        u = u[1:] + (m,)
    m = u[-1]
    k = floor(m*a) + 1
    return F(k, m), (k + 1 - b) / m, m


def diagonal(a: F = F(1, 3), b: F = F(2, 3)) -> Iterator[tuple[F, F, F]]:
    """Nested intervals for a non-special reciprocal. Yields (lo, hi, p/q).

    The s-th approximation has error < q**(-s) for s = 2, 3, ...
    Denominators grow very rapidly. Only run a few stages for illustration.
    """
    for s, (h, u) in enumerate(seeds(), start=2):
        lo, hi, _ = escape(a, b, h, u)
        center = (lo + hi) / 2
        delta = min((hi - lo) / 4, F(1, 2 * center.denominator**s))
        a, b = center + delta/2, center + delta
        yield a, b, center


if __name__ == "__main__":
    from itertools import islice

    # Choose the upper or lower child according to a nonperiodic binary word.
    state = Segment.seed((-4,), (1,), (1,), F(2, 3), F(5, 6))
    print("Step | carry | interval for t = 1/r")
    for j in range(10):
        state, carry = state.step(j.bit_count() % 2)
        print(f"{j+1:>4} | {str(carry):>5} | {state.left[0]} .. {state.right[0]}")
    print("First four stages of the non-special example")
    for s, (a, b, c) in enumerate(islice(diagonal(), 4), 2):
        print(f"s={s}, q has {c.denominator.bit_length()} bits, "
              f"width < 2^-{(1/(b-a)).numerator.bit_length() - (1/(b-a)).denominator.bit_length() - 1}")
