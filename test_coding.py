"""Independent cross-checks using unbounded integers and rational intervals."""
import unittest
from fractions import Fraction as F
from itertools import islice
from math import ceil, floor, isqrt
from random import Random

from coding import Segment, diagonal, escape, seeds


def direct(a, b, u, v):
    # Closed hull of n/(m+1) < t <= n/m, one pair (m,n) at a time.
    for m, n in zip(u, v, strict=True):
        a, b = max(a, F(n, m+1)), min(b, F(n, m))
    return (a, b) if a <= b else None


def predict(h, values):
    return -sum(c*x for c, x in zip(h, values[-len(h):], strict=True))


class TestCoding(unittest.TestCase):
    def test_randomized_independent_intervals(self):
        rng = Random(230034)
        steps = 0
        for _ in range(500):
            d = rng.randrange(1, 5)
            h = tuple(rng.randrange(-5, 5) for _ in range(d-1)) + (-rng.randrange(2, 9),)
            u = [rng.randrange(1, 11)]
            for _ in range(1, d):
                u.append(u[-1]*rng.randrange(2, 6))
            a, b = F(1, 4), F(9, 10)
            t = F(rng.randrange(30, 90), 100)
            v = [ceil(t*m) for m in u]
            state = Segment.seed(h, tuple(u), tuple(v), a, b)
            for i in range(12):
                bounds = direct(a, b, u, v)
                if bounds is None:
                    self.assertEqual(state.bounds, (a, a))
                    break
                self.assertEqual(state.bounds, bounds)
                self.assertLessEqual(state.width, F(1, 2**(d+i-1)))
                if not state.width:
                    break
                steps += 1
                m = predict(h, u)
                n = predict(h, v)
                L = 1 + sum(map(abs, h))
                candidates = {}
                if m >= 2*u[-1]:
                    for w in range(-L, L+1):
                        child = direct(*bounds, [m], [n+w])
                        if child is not None:
                            candidates[w] = child
                self.assertEqual(list(state.choices()), list(candidates))
                for j, (w, expected) in enumerate(candidates.items()):
                    child, actual = state.step(j)
                    self.assertEqual((child.bounds, actual), (expected, w))
                    # The midpoint of a nontrivial interval obeys strict floors.
                    if child.width:
                        mid = sum(child.bounds) / 2
                        self.assertEqual(floor((n+w)/mid), m)
                state, w = state.step(rng.randrange(state.alphabet_size))
                if not candidates:
                    self.assertIsNone(w)
                    self.assertEqual(state.bounds, (bounds[0], bounds[0]))
                    break
                u.append(m)
                v.append(n+w)
        self.assertGreater(steps, 1000)

    def test_sqrt_two_pell_path(self):
        # (3+2 sqrt(2))**j = n + (m/2) sqrt(2).
        state = Segment.seed((1, -6), (4, 24), (3, 17), F(2, 3), F(3, 4))
        m, n = 24, 17
        for _ in range(200):
            options = state.choices()
            self.assertIn(0, options)
            state, w = state.step(-options.start)
            self.assertEqual(w, 0)
            m, n = 3*m + 4*n, 2*m + 3*n
            self.assertEqual(isqrt(2*n*n), m)
            a, b = state.bounds
            self.assertLess(2*a*a, 1)
            self.assertLess(1, 2*b*b)

    def test_multiple_dominant_roots(self):
        # u_n = 10*5**n + Re((3+4i)**n), H=(X-5)(X**2-6X+25).
        # A rational t is used only for checking the closed coding boxes.
        self.follow_closed_path((-125, 55, -11), (11, 53, 243), F(4, 5))

    def test_repeated_dominant_root(self):
        # u_n = (n+1)*3**n, H=(X-3)**2.
        self.follow_closed_path((9, -6), (1, 6), F(2, 3))

    def follow_closed_path(self, h, u, t):
        v = tuple(ceil(m*t) for m in u)
        state = Segment.seed(h, u, v, F(1, 3), F(9, 10))
        for _ in range(80):
            a, b = state.bounds
            self.assertTrue(a <= t <= b)
            self.assertLess(a, b)
            m = predict(h, u)
            n = ceil(m*t)
            w = n - predict(h, v)
            self.assertIn(w, state.choices())
            state, _ = state.step(w - state.choices().start)
            u, v = (*u[1:], m), (*v[1:], n)

    def test_algebraic_base_tail_identity(self):
        state = Segment.seed((-4,), (1,), (1,), F(2, 3), F(5, 6))
        partial = F(1)
        for j in range(1, 161):
            state, w = state.step((j-1).bit_count() % 2)
            self.assertIsNotNone(w)
            partial += F(w, 4**j)
            a, b = state.bounds
            self.assertLessEqual(b, partial)
            self.assertLessEqual(partial - a, F(1, 4**j))

    def test_endpoints_and_failed_growth(self):
        # 1/(1+1) = 1/2 is an excluded endpoint for the actual floor.
        state = Segment.seed((-3,), (1,), (1,), F(1, 3), F(1, 2))
        self.assertEqual(state.bounds, (F(1, 2), F(1, 2)))
        self.assertNotEqual(floor(1/state.left[0]), 1)
        self.assertEqual(state.step(0)[0].bounds, state.bounds)
        state = Segment.seed((-1,), (1,), (1,), F(1, 3), F(2, 3))
        self.assertEqual(state.step(1)[0].bounds, (F(1, 2), F(1, 2)))
        with self.assertRaises(ValueError):
            state.step(state.alphabet_size)
        with self.assertRaises(ValueError):
            Segment.seed((1, 2), (2, 3), (2, 3), F(1, 3), F(2, 3))

    def test_first_clip_in_paper(self):
        state = Segment.seed((-4,), (1,), (1,), F(2, 3), F(5, 6))
        self.assertEqual(list(state.choices()), [-1, 0])
        self.assertEqual(state.step(0)[0].bounds, (F(2, 3), F(3, 4)))
        self.assertEqual(state.step(1)[0].bounds, (F(4, 5), F(5, 6)))

    def test_integer_polynomial_test(self):
        # Construct P=A+HB directly, including nonzero carries. To hit
        # the kernel exactly, adjust A's constant term using v[0]=1.
        rng = Random(2323)
        h = (6, -5, 1)  # H=(X-2)(X-3)
        u = [1, 5]
        for _ in range(50):
            u.append(5*u[-1] - 6*u[-2])
        t = F(10**40-1, 10**40)
        # Use a rational point in the interior of all compatible boxes.
        for denominator in range(17, 2000):
            if all(m % denominator not in (0, denominator-1) for m in u):
                t = F(denominator-1, denominator)
                break
        k = [ceil(t*m) for m in u]
        self.assertTrue(all(0 < n/t - m < 1 for m, n in zip(u, k)))
        w = [k[i+2] - 5*k[i+1] + 6*k[i] for i in range(50)]
        self.assertTrue(any(w))
        for _ in range(500):
            b = [rng.randint(-9, 9) for _ in w]
            a1 = rng.randint(-9, 9)
            a0 = -sum(x*y for x, y in zip(b, w)) - a1*k[1]
            p = [a0, a1] + [0]*50
            for i, x in enumerate(b):
                for j, y in enumerate(h):
                    p[i+j] += x*y
            self.assertEqual(sum(x*y for x, y in zip(p, k)), 0)
            self.assertEqual(sum(x*y for x, y in zip(p, u)), a0 + 5*a1)
            self.assertLessEqual(abs(2*(a0 + 5*a1) + sum(p)), sum(map(abs, p)))
        # G=X-2 at lambda=3. The omitted tail equals -G(E)e / 3**50.
        approx = k[1]-2*k[0]+sum(F(x, 3**(i+1)) for i, x in enumerate(w))
        self.assertLessEqual(abs(approx-3*t), F(3, 3**50))

    def test_escape_is_disjoint(self):
        for h, u in islice(seeds(), 600):
            a, b = F(120, 257), F(121, 257)
            lo, hi, m = escape(a, b, h, u)
            if m is None:
                continue
            self.assertTrue(a < lo < hi < b)
            k = floor(lo*m)
            self.assertEqual(k, lo*m)
            self.assertLess(hi*(m+1), k+1)
            self.assertEqual((1-b)/m, hi-lo)

    def test_diagonal_liouville_bounds(self):
        a, b = F(1, 3), F(2, 3)
        for s, (lo, hi, center) in enumerate(islice(diagonal(), 6), start=2):
            self.assertTrue(a < center < lo < hi < b)
            self.assertLess(hi-center, F(1, center.denominator**s))
            a, b = lo, hi


if __name__ == "__main__":
    unittest.main()
