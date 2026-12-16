"""Exact regression checks plus one independent floating-point family sweep."""

import json
import unittest
from collections import Counter
from pathlib import Path

import numpy as np
import sympy as sp

if __package__:
    from . import verify as v
else:
    import verify as v


class Identities(unittest.TestCase):
    def test_schur_reduction(self):
        # Each eliminated triangle contributes the inverse of this block, tensored
        # with I4. Its off-diagonal blocks supply R + R^T for that triangle.
        z = v.LAMBDA
        delta = (1 - z) * (3 - z)
        arm = sp.Matrix([[2 - z, -1], [-1, 2 - z]])
        self.assertEqual(sp.expand(arm.det() - delta), 0)
        self.assertEqual(arm.adjugate(), sp.Matrix([[2 - z, 1], [1, 2 - z]]))
        h = z * (3 - z) * (5 - z)
        self.assertEqual(sp.expand((4 - z) * delta - 4 * (2 - z) - (4 - h)), 0)

        # K restricted to the three traceless coordinates. Fix the first
        # axis and use a second unit vector with arbitrary dot product t.
        k, x, y, t = sp.symbols("k x y t")
        n = sp.Matrix([0, 0, 1])
        m = sp.Matrix([sp.sqrt(1 - t**2), 0, t])
        s = x + y
        d = 4 * x * y * (1 - t**2)
        K = 4 * (s * sp.eye(3) - x * n * n.T - y * m * m.T)
        self.assertEqual(
            sp.expand(
                (k * sp.eye(3) - K).det() - (k - 4 * s) * (k * k - 4 * s * k + 4 * d)
            ),
            0,
        )

    def test_inverse_moments(self):
        s, d = v.S, v.D
        sums = v.newton_sums(v.predicted_polynomial(s, d), 6)
        self.assertEqual(sums[1], 48)
        self.assertEqual(sums[3], 720 + 24 * s)
        self.assertTrue(all(d not in sums[j].free_symbols for j in range(1, 6)))
        self.assertEqual(sums[6], 68336 + 13056 * s + 96 * s**2 - 24 * d)

    def test_blind_predictions(self):
        # a,b,f denote the real half traces of A,B,BA. Cayley-Hamilton
        # expresses all longer word traces below as polynomials in them.
        a, b, f = sp.symbols("a b f")
        x, y, z = 1 - a * a, 1 - b * b, 1 - f * f
        r = 1 - (2 * a * f - b) ** 2
        _, d = v.invariants({"A": x, "B": y, "BA": z, "BAA": r})
        self.assertEqual(
            sp.expand(d - 4 * (1 - a * a - b * b - f * f + 2 * a * b * f)), 0
        )
        self.assertEqual(
            sp.expand(1 - (2 * b * f - a) ** 2 - r - (y - x) * (3 - 4 * z)), 0
        )
        self.assertEqual(
            sp.expand(1 - (4 * f**3 - 3 * f) ** 2 - z * (3 - 4 * z) ** 2), 0
        )

    def test_family_and_finite_candidates(self):
        # t is the axis dot product. The interior excludes half-turns.
        x = sp.Symbol("x")
        y = sp.Rational(3, 2) - x
        t2 = 1 - 1 / (2 * x * y)
        self.assertEqual(sp.cancel(4 * x * y * (1 - t2)), 2)
        self.assertEqual(
            sp.expand(x * y - sp.Rational(1, 2) - (x - sp.Rational(1, 2)) * (1 - x)), 0
        )
        # Element orders in the finite polyhedral groups are among 1 to 5.
        possible = {
            sp.simplify(sp.sin(sp.pi * j / q) ** 2)
            for q in range(1, 6)
            for j in range(q)
        }
        eligible = [u for u in possible if sp.Rational(1, 2) < u < 1]
        candidates = [
            (a, b) for a in eligible for b in eligible if a + b == sp.Rational(3, 2)
        ]
        self.assertEqual(candidates, [(sp.Rational(3, 4),) * 2])


class ExactExamples(unittest.TestCase):
    def test_order_and_closure(self):
        # SO(3) trace + 1 = squared SU(2) trace. Rotation traces -1,0,1
        # correspond to orders 2,3,4 respectively in these finite groups.
        for name, expected in [
            ("dihedral", {3: 1, -1: 5, 1: 2}),
            ("tetrahedral", {3: 1, -1: 3, 0: 8}),
        ]:
            group = v.finite_closure(v.EXAMPLES[name])
            self.assertEqual(Counter(g.trace() for g in group), expected)
            self.assertTrue(all(a * b in group for a in group for b in group))
        with self.assertRaises(ValueError):
            v.finite_closure(v.EXAMPLES["dense"], limit=12)

    def test_equal_weight_and_held_out_words(self):
        target = v.predicted_polynomial(sp.Rational(3, 2), 2)
        for pair in v.EXAMPLES.values():
            for q in pair:
                r = v.transport(q)
                self.assertEqual(r.T * r, v.I4)
                self.assertEqual(r.det(), 1)
            p = v.losses(pair)
            x, y, z, r = (p[w] for w in v.WORDS[:4])
            self.assertEqual(v.invariants(p), (sp.Rational(3, 2), 2))
            self.assertEqual(p["BBA"], r + (y - x) * (3 - 4 * z))
            self.assertEqual(p["BABABA"], z * (3 - 4 * z) ** 2)
            mat = v.network(pair)
            self.assertEqual(mat.charpoly(v.LAMBDA).as_expr(), target.as_expr())
            self.assertEqual((mat**6).trace(), 88088)

    def test_three_word_counterexample(self):
        a, b = v.EXAMPLES["tetrahedral"]
        first, second = (a, b), (a, a)
        p, q = v.losses(first), v.losses(second)
        for w in ("A", "B", "BA"):
            self.assertEqual(p[w], q[w])
        self.assertEqual((p["BAA"], q["BAA"]), (1, 0))
        self.assertEqual((v.network(first).rank(), v.network(second).rank()), (19, 18))

    def test_independent_edge_weights(self):
        identity = (1, 0, 0, 0)
        for weights in (v.DOUBLED, (2, 3, 5, 7, 11, 13)):
            reference = (v.network((identity, identity), weights) ** 3).trace()
            a, b = sp.prod(weights[:3]), sp.prod(weights[3:])
            for pair in v.EXAMPLES.values():
                p = v.losses(pair)
                mat = v.network(pair, weights)
                self.assertEqual(mat.trace(), 8 * sum(weights))
                self.assertEqual(
                    (mat**3).trace() - reference, 24 * (a * p["A"] + b * p["B"])
                )

    def test_orientation_ambiguity_survives_reweighting(self):
        # For marked loops, inverting B can change the mixed return without
        # changing a single eigenvalue, even with six distinct edge weights.
        for key in ("tetrahedral", "dense"):
            a, b = v.EXAMPLES[key]
            inverse = (b[0], *(-k for k in b[1:]))
            pair, reversed_pair = (a, b), (a, inverse)
            self.assertNotEqual(v.losses(pair)["BA"], v.losses(reversed_pair)["BA"])
            for weights in (v.UNIT, v.DOUBLED, (2, 3, 5, 7, 11, 13)):
                original = v.network(pair, weights).charpoly(v.LAMBDA)
                flipped = v.network(reversed_pair, weights).charpoly(v.LAMBDA)
                self.assertEqual(original.all_coeffs(), flipped.all_coeffs())

    def test_general_branch_identity(self):
        x, y, t = sp.symbols("x y t", positive=True)
        u = sp.sqrt((1 - x) * (1 - y))
        q = sp.sqrt(x * y) * t
        d = 4 * x * y * (1 - t**2)
        self.assertEqual(sp.expand(q**2 - (x * y - d / 4)), 0)
        first, second = 1 - (u - q) ** 2, 1 - (u + q) ** 2
        self.assertEqual(sp.expand(first - second - 4 * u * q), 0)
        self.assertEqual(sp.expand((x + y) ** 2 - d - (x - y) ** 2 - 4 * q**2), 0)

    def test_root_ordering_and_saved_results(self):
        z = v.LAMBDA
        repeated = sp.Poly((z - 1) ** 3 * (z - 3) ** 2, z)
        self.assertEqual(v.ordered_interval(repeated, 3), (1, 1))
        self.assertEqual(v.ordered_interval(repeated, 4), (3, 3))
        saved = json.loads(
            Path(__file__).with_name("results.json").read_text(encoding="utf8")
        )
        self.assertEqual(json.loads(v.render()), saved)
        for name, pair in v.EXAMPLES.items():
            weighted = np.array(v.network(pair, v.DOUBLED), float)
            value = saved["networks"][name]["left_doubled"]["lambda_13_rounded"]
            self.assertAlmostEqual(
                np.linalg.eigvalsh(weighted)[12], float(value), delta=5.1e-11
            )


def spatial_turn(loss, axis):
    """Rodrigues rotation for exp(+i alpha n.sigma), extended by the scalar."""
    x, y, z = axis
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    rotation = np.eye(4)
    rotation[1:, 1:] += (
        2 * loss * (cross @ cross) - 2 * np.sqrt(loss * (1 - loss)) * cross
    )
    return rotation


class NumericSweep(unittest.TestCase):
    def test_both_axis_signs(self):
        target = np.linalg.eigvalsh(
            np.array(v.network(v.EXAMPLES["tetrahedral"]), float)
        )
        identity = np.eye(4)
        for x in np.linspace(0.5, 1, 101):
            y = 1.5 - x
            for sign in (-1, 1):
                t = sign * np.sqrt(max(0, 1 - 1 / (2 * x * y)))
                a = spatial_turn(x, [0, 0, 1])
                b = spatial_turn(y, [np.sqrt(1 - t * t), 0, t])
                # Direct diagonal and off-diagonal blocks, without incidence matrices.
                mat = np.kron(np.diag([4, 2, 2, 2, 2]), identity)
                for i, j, r in (
                    (0, 1, identity),
                    (1, 2, identity),
                    (2, 0, a),
                    (0, 3, identity),
                    (3, 4, identity),
                    (4, 0, b),
                ):
                    u, w = slice(4 * i, 4 * i + 4), slice(4 * j, 4 * j + 4)
                    mat[w, u] = -r
                    mat[u, w] = -r.T
                np.testing.assert_allclose(
                    np.linalg.eigvalsh(mat), target, rtol=0, atol=1e-12
                )


if __name__ == "__main__":
    unittest.main()
