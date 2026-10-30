"""Tests of the Python module (the numerics are tested in C++)."""

import copy
import math
import pathlib
import tempfile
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
        dd = cl.build_G1_DD(0, 0, 0.3, 2, 1, -0.4)
        self.assertTrue(dd.ok)
        self.assertEqual(dd.derivatives.length.d_theta0, d.derivatives.length.d_theta0)
        # mixed derivative of the length, against a central difference of the first derivative
        h = 1e-5
        p = cl.build_G1_D(0, 0, 0.3, 2, 1, -0.4 + h).derivatives.length.d_theta0
        m = cl.build_G1_D(0, 0, 0.3, 2, 1, -0.4 - h).derivatives.length.d_theta0
        self.assertAlmostEqual(dd.second_derivatives.length.d_theta0_theta1, (p - m) / (2 * h), places=6)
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


class TestClosestPoint(unittest.TestCase):
    def test_curve(self):
        c = cl.ClothoidCurve(0, 0, 0, 0.1, 0.02, 10)
        r = c.closest_point_ISO(4, 3)
        self.assertTrue(r.ok)
        self.assertTrue(r.orthogonal)
        self.assertEqual(r.segment, 0)
        x, y = c.eval_ISO(r.s, r.t)
        self.assertAlmostEqual(x, 4, places=10)
        self.assertAlmostEqual(y, 3, places=10)
        # t is the signed distance from the offset curve
        o = c.closest_point_ISO(4, 3, offset=0.5)
        self.assertAlmostEqual(o.s, r.s, places=12)
        self.assertAlmostEqual(o.t, r.t - 0.5, places=12)
        sae = c.closest_point_SAE(4, 3, -0.5)
        self.assertEqual(sae.s, o.s)
        self.assertEqual(sae.t, -o.t)
        self.assertEqual(c.eval_SAE(1.0, 0.3), c.eval_ISO(1.0, -0.3))
        behind = c.closest_point_ISO(-2, 1)
        self.assertEqual(behind.s, 0)
        self.assertFalse(behind.orthogonal)
        self.assertIn("ClosestPoint(", repr(r))
        b = c.bounding_box()
        self.assertFalse(b.empty)
        self.assertLessEqual(b.x_min, 0)
        self.assertEqual(b.distance(b.x_min, b.y_min), 0)

    def test_list(self):
        L = cl.ClothoidList()
        self.assertFalse(L.has_index)
        with self.assertRaises(ValueError):
            L.closest_point_ISO(0, 0)
        self.assertEqual(L.build_G2_cyclic([0, 2, 4, 4, 2, 0], [0, 3, 2, 0, -1, 0]), cl.Status.ok)
        self.assertTrue(L.has_index)
        r = L.closest_point_ISO(1, 1)
        self.assertEqual(r.segment, L.find_segment(r.s))
        self.assertAlmostEqual(abs(r.t), r.distance, places=12)
        n = L.num_segments
        w = L.closest_point_in_range_ISO(1, 1, n - 1, 0)  # wraps around the closed list
        self.assertIn(w.segment, (n - 1, 0))
        self.assertGreaterEqual(w.distance, r.distance)
        s = L.closest_point_in_s_range_SAE(1, 1, r.s - 0.1, r.s + 0.1)
        self.assertAlmostEqual(s.s, r.s, places=12)
        self.assertAlmostEqual(s.t, -r.t, places=12)
        box = L.bounding_box()
        self.assertLessEqual(box.x_min, 0)
        self.assertGreaterEqual(box.x_max, 4)
        with self.assertRaises(IndexError):
            L.closest_point_in_range_ISO(1, 1, 0, n)
        L.make_open()
        with self.assertRaises(ValueError):
            L.closest_point_in_range_ISO(1, 1, n - 1, 0)
        with self.assertRaises(ValueError):
            L.closest_point_in_s_range_ISO(1, 1, 3, 1)


class TestIntersections(unittest.TestCase):
    def test_curves(self):
        line = cl.ClothoidCurve(-2, 0, 0, 0, 0, 4)
        circle = cl.ClothoidCurve(1, 0, math.pi / 2, 1, 0, 2 * math.pi)
        xs = line.intersect_ISO(circle)
        self.assertEqual(len(xs), 3)  # the circle passes (1, 0) at both ends
        self.assertAlmostEqual(xs[0].s1, 1, places=12)
        self.assertAlmostEqual(xs[0].point[0], -1, places=12)
        self.assertFalse(xs[0].overlap)
        self.assertEqual(len(line.intersect_ISO(circle, 0.5)), 2)  # the line y = 0.5
        self.assertEqual(len(line.intersect_SAE(circle, -0.5)), 2)
        self.assertTrue(line.collision_ISO(circle))
        self.assertFalse(line.collision_ISO(cl.ClothoidCurve(-2, 1, 0, 0, 0, 4)))

    def test_lists(self):
        a = cl.ClothoidList()
        a.build_G2([0, 1, 2, 3, 4], [0, 1, 0.5, 2, 1], 0.3, -0.2)
        shared = a.intersect_ISO(a)
        self.assertEqual(len(shared), 1)
        self.assertTrue(shared[0].overlap)
        self.assertAlmostEqual(shared[0].s1_end, a.length, places=10)
        # more intersections than the first buffer of the module
        spiral = cl.ClothoidCurve(0, 0, 0, 0.1, 0.3, 24)
        b = cl.ClothoidList()
        b.push_back(spiral)
        many = b.intersect_ISO(cl.ClothoidCurve(-1, 1, 0.2, 0, 0, 3))
        self.assertGreater(len(many), 16)
        self.assertEqual(many, sorted(many, key=lambda x: x.s1))
        self.assertTrue(b.collision_SAE(cl.ClothoidCurve(-1, 1, 0.2, 0, 0, 3)))
        self.assertIn("Intersection(", repr(many[0]))


class TestFiles(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        self.path = pathlib.Path(self.dir.name)
        self.list = cl.ClothoidList()
        self.assertEqual(self.list.build_G2([0, 1, 2, 3], [0, 1, 0, 1], 0.0, 0.0), cl.Status.ok)

    def test_save_and_load(self):
        f = self.path / "list.txt"
        self.assertEqual(self.list.save(f), cl.Status.ok)
        back = cl.ClothoidList()
        r = back.load(str(f))  # a str or a path
        self.assertTrue(r.ok)
        self.assertEqual(back.num_segments, self.list.num_segments)
        self.assertAlmostEqual(back.length, self.list.length, places=12)

    def test_table(self):
        f = self.path / "table.txt"
        self.assertEqual(self.list.export_table(f), cl.Status.ok)
        back = cl.ClothoidList()
        self.assertTrue(back.import_table(f).ok)
        self.assertEqual(back.length, self.list.length)

    def test_errors(self):
        back = cl.ClothoidList()
        r = back.load(self.path / "missing.txt")
        self.assertEqual(r.status, cl.Status.io_error)
        self.assertEqual(self.list.save(self.path / "no" / "such" / "dir.txt"), cl.Status.io_error)
        f = self.path / "bad.txt"
        f.write_text("0 0 0 0\n1 0 0 x\n")
        r = back.load(f)
        self.assertEqual((r.status, r.line), (cl.Status.invalid_input, 2))
        self.assertEqual(back.num_segments, 0)
        r = back.load(f, tolerance=1.0)
        self.assertFalse(r.ok)


if __name__ == "__main__":
    unittest.main()
