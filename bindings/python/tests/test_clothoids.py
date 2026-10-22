"""Tests of the Python module (the numerics are tested in C++)."""

import copy
import math
import unittest

import clothoids as cl


class TestModule(unittest.TestCase):
    def test_version(self):
        self.assertRegex(cl.__version__, r"^[0-9]+\.[0-9]+\.[0-9]+$")


class TestFresnel(unittest.TestCase):
    def test_fresnel(self):
        C, S = cl.fresnel_cs(1.0)
        self.assertAlmostEqual(C, 0.7798934003768228, places=14)
        self.assertAlmostEqual(S, 0.4382591473903548, places=14)

    def test_moments(self):
        C, S = cl.generalized_fresnel_moments(3, 0.4, 1.2, 0.3)
        self.assertEqual(len(C), 3)
        c0, s0 = cl.generalized_fresnel_cs(0.4, 1.2, 0.3)
        self.assertAlmostEqual(C[0], c0, places=14)
        self.assertAlmostEqual(S[0], s0, places=14)
        with self.assertRaises(ValueError):
            cl.generalized_fresnel_moments(6, 0, 0, 0)


class TestCurve(unittest.TestCase):
    def test_circle(self):
        c = cl.ClothoidCurve(1, 0, math.pi / 2, 1, 0, math.pi)
        x, y = c.eval(c.length)
        self.assertAlmostEqual(x, -1, places=13)
        self.assertAlmostEqual(y, 0, places=13)
        self.assertAlmostEqual(c.theta_end, 1.5 * math.pi)
        xs, ys = c.eval([0.0, math.pi / 2])
        self.assertAlmostEqual(xs[1], 0, places=13)
        self.assertAlmostEqual(ys[1], 1, places=13)
        st = c.state(0.3)
        self.assertAlmostEqual(st.kappa, 1)

    def test_value_semantics(self):
        c = cl.ClothoidCurve(0, 0, 0, 0.1, 0.2, 2)
        d = copy.copy(c)
        d.reverse()
        self.assertNotEqual(c, d)
        self.assertEqual(c, cl.ClothoidCurve(0, 0, 0, 0.1, 0.2, 2))
        self.assertIn("ClothoidCurve(", repr(c))

    def test_g1(self):
        r = cl.build_G1(0, 0, 0.3, 2, 1, -0.4)
        self.assertTrue(r.ok)
        self.assertEqual(r.status, cl.Status.ok)
        x, y = r.curve.eval(r.curve.length)
        self.assertAlmostEqual(x, 2, places=10)
        self.assertAlmostEqual(y, 1, places=10)
        d = cl.build_G1_D(0, 0, 0.3, 2, 1, -0.4)
        self.assertTrue(d.ok)
        self.assertIsInstance(d.derivatives.length.d_theta0, float)
        self.assertEqual(cl.build_G1(1, 1, 0, 1, 1, 0).status, cl.Status.invalid_input)


class TestG2(unittest.TestCase):
    def test_three_arc(self):
        p0 = cl.CurveState(0, 0, 0.5, 0.2)
        p1 = cl.CurveState(6, 2, -1.0, -0.3)
        sol = cl.solve_G2_3arc(p0, p1)
        self.assertTrue(sol.ok)
        self.assertEqual(len(sol.segments), 3)
        e = sol.segments[2].state_end()
        self.assertAlmostEqual(e.x, 6, places=9)
        self.assertAlmostEqual(e.kappa, -0.3, places=9)
        lst = cl.ClothoidList()
        lst.push_back(sol)
        self.assertAlmostEqual(lst.length, sol.length, places=12)

    def test_two_arc_and_clc(self):
        p0 = cl.CurveState(-1, 0, 0.3, 0.7)
        p1 = cl.CurveState(1, 0, -0.3, 0.7)
        self.assertIsInstance(cl.solve_G2_2arc(p0, p1).ok, bool)
        self.assertEqual(
            cl.solve_G2_CLC(cl.CurveState(0, 0, 0, 0), p1).status,
            cl.Status.invalid_input,
        )


class TestSpline(unittest.TestCase):
    x = [0.0, 1.0, 2.0, 3.0, 4.0]
    y = [0.0, 1.0, 0.5, 2.0, 1.0]

    def test_angles(self):
        r = cl.spline_angles_G2(self.x, self.y, 0.3, -0.2)
        self.assertTrue(r.ok)
        self.assertEqual(r.theta[0], 0.3)
        self.assertEqual(r.theta[-1], -0.2)
        r = cl.spline_angles_G2_optimal(self.x, self.y, cl.SplineTarget.min_kappa2)
        self.assertTrue(r.ok)
        self.assertEqual(len(cl.guess_spline_angles(self.x, self.y)), 5)
        with self.assertRaises(ValueError):
            cl.spline_angles_G2([0, 1], [0], 0, 0)

    def test_list(self):
        lst = cl.ClothoidList()
        self.assertEqual(lst.build_G2(self.x, self.y, 0.3, -0.2), cl.Status.ok)
        self.assertEqual(len(lst), 4)
        for a, b in zip(lst.segments[:-1], lst.segments[1:]):
            self.assertAlmostEqual(a.kappa_end, b.kappa_begin, places=9)
        s = [lst.length * k / 50 for k in range(51)]
        xs, ys = lst.eval(s)
        self.assertAlmostEqual(xs[-1], 4, places=9)
        self.assertAlmostEqual(ys[-1], 1, places=9)
        idx, ls = lst.locate(lst.abscissae[2] + 0.01)
        self.assertEqual(idx, 2)
        self.assertAlmostEqual(ls, 0.01)
        with self.assertRaises(IndexError):
            lst[10]
        c = copy.copy(lst)
        self.assertEqual(len(c), len(lst))
        self.assertEqual(c.eval(1.5), lst.eval(1.5))
        c.scale(2)
        self.assertNotEqual(c.length, lst.length)
        options = cl.SplineOptions()
        options.max_iterations = 1
        self.assertNotEqual(
            lst.build_G2_optimal(self.x, self.y, cl.SplineTarget.min_jerk2, options),
            cl.Status.ok,
        )

    def test_cyclic(self):
        x = [0, 2, 4, 4, 2, 0]
        y = [0, 3, 2, 0, -1, 0]
        lst = cl.ClothoidList()
        self.assertEqual(lst.build_G2_cyclic(x, y), cl.Status.ok)
        self.assertTrue(lst.is_closed)
        a = lst.eval(1.0)
        b = lst.eval(1.0 + lst.length)
        self.assertAlmostEqual(a[0], b[0], places=12)
        self.assertEqual(lst.build_G2_cyclic(self.x, self.y), cl.Status.invalid_input)


if __name__ == "__main__":
    unittest.main()
