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
        c = cl.ClothoidCurve((1, 0, math.pi / 2, 1), 0, math.pi)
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
        c = cl.ClothoidCurve((0, 0, 0, 0.1), 0.2, 2)
        d = copy.copy(c)
        d.reverse()
        self.assertNotEqual(c, d)
        self.assertEqual(c, cl.ClothoidCurve((0, 0, 0, 0.1), 0.2, 2))
        self.assertIn("ClothoidCurve(", repr(c))

    def test_g1(self):
        r = cl.build_G1((0, 0, 0.3), (2, 1, -0.4))
        self.assertTrue(r.ok)
        self.assertEqual(r.status, cl.Status.ok)
        x, y = r.curve.eval(r.curve.length)
        self.assertAlmostEqual(x, 2, places=10)
        self.assertAlmostEqual(y, 1, places=10)
        d = cl.build_G1_D((0, 0, 0.3), (2, 1, -0.4))
        self.assertTrue(d.ok)
        self.assertIsInstance(d.derivatives.length.d_theta0, float)
        dd = cl.build_G1_DD((0, 0, 0.3), (2, 1, -0.4))
        self.assertTrue(dd.ok)
        self.assertEqual(dd.derivatives.length.d_theta0, d.derivatives.length.d_theta0)
        # mixed derivative of the length, against a central difference of the first derivative
        h = 1e-5
        p = cl.build_G1_D((0, 0, 0.3), (2, 1, -0.4 + h)).derivatives.length.d_theta0
        m = cl.build_G1_D((0, 0, 0.3), (2, 1, -0.4 - h)).derivatives.length.d_theta0
        self.assertAlmostEqual(dd.second_derivatives.length.d_theta0_theta1, (p - m) / (2 * h), places=6)
        # derivative of the final curvature with respect to y1, against a central difference
        def kappa1(y1):
            c = cl.build_G1((0, 0, 0.3), (2, y1, -0.4)).curve
            return c.kappa_end
        h = 1e-6
        pd = d.point_derivatives.kappa1
        self.assertAlmostEqual(pd.d_y1, (kappa1(1 + h) - kappa1(1 - h)) / (2 * h), places=6)
        self.assertEqual(pd.d_y0, -pd.d_y1)
        self.assertEqual(dd.point_derivatives.kappa1.d_y1, pd.d_y1)
        self.assertEqual(cl.build_G1((1, 1, 0), (1, 1, 0)).status, cl.Status.invalid_input)


class TestG2(unittest.TestCase):
    def test_three_arc(self):
        p0 = cl.CurveState(0, 0, 0.5, 0.2)
        p1 = cl.CurveState(6, 2, -1.0, -0.3)
        sol = cl.build_G2_3clothoids(p0, p1)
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
        self.assertIsInstance(cl.build_G2_2clothoids(p0, p1).ok, bool)
        self.assertEqual(
            cl.build_G2_CLC(cl.CurveState(0, 0, 0, 0), p1).status,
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

    def test_warm_start(self):
        r = cl.spline_angles_G2(self.x, self.y, 0.3, -0.2)
        w = cl.spline_angles_G2(self.x, self.y, 0.3, -0.2, guess=r.theta)
        self.assertTrue(w.ok)
        self.assertEqual(w.iterations, 1)
        for a, b in zip(w.theta, r.theta):
            self.assertAlmostEqual(a, b, places=12)
        with self.assertRaises(ValueError):
            cl.spline_angles_G2(self.x, self.y, 0.3, -0.2, guess=[0.0])
        cx = [0.0, 2.0, 4.0, 4.0, 2.0, 0.0]
        cy = [0.0, 3.0, 2.0, 0.0, -1.0, 0.0]
        c = cl.spline_angles_G2_cyclic(cx, cy)
        self.assertEqual(cl.spline_angles_G2_cyclic(cx, cy, guess=c.theta).iterations, 1)
        o = cl.spline_angles_G2_optimal(self.x, self.y, cl.SplineTarget.min_kappa2)
        self.assertTrue(cl.spline_angles_G2_optimal(self.x, self.y, cl.SplineTarget.min_kappa2, guess=o.theta).ok)

    def test_adjoint(self):
        # J = total length: dJ/dL = 1 on every segment, against a central difference in y[2]
        def total_length(y):
            th = cl.spline_angles_G2(self.x, y, 0.3, -0.2).theta
            return sum(cl.build_G1((self.x[j], y[j], th[j]), (self.x[j + 1], y[j + 1], th[j + 1])).curve.length
                       for j in range(len(y) - 1))
        th = cl.spline_angles_G2(self.x, self.y, 0.3, -0.2).theta
        g = [cl.SegmentGradient(d_length=1) for _ in range(len(self.x) - 1)]
        a = cl.spline_adjoint_G2(self.x, self.y, th, g)
        self.assertTrue(a.ok)
        h = 1e-6
        yp = list(self.y)
        ym = list(self.y)
        yp[2] += h
        ym[2] -= h
        self.assertAlmostEqual(a.d_y[2], (total_length(yp) - total_length(ym)) / (2 * h), places=6)
        guess = cl.guess_spline_angles(self.x, self.y)
        self.assertEqual(cl.spline_adjoint_G2(self.x, self.y, guess, g).status, cl.Status.not_converged)

    def test_adjoint_cyclic(self):
        cx = [0.0, 2.0, 4.0, 4.0, 2.0, 0.0]
        cy = [0.0, 3.0, 2.0, 0.0, -1.0, 0.0]

        def total_length(x):
            th = cl.spline_angles_G2_cyclic(x, cy).theta
            return sum(cl.build_G1((x[j], cy[j], th[j]), (x[j + 1], cy[j + 1], th[j + 1])).curve.length
                       for j in range(len(x) - 1))
        th = cl.spline_angles_G2_cyclic(cx, cy).theta
        g = [cl.SegmentGradient(d_length=1) for _ in range(len(cx) - 1)]
        a = cl.spline_adjoint_G2_cyclic(cx, cy, th, g)
        self.assertTrue(a.ok)
        self.assertEqual(a.d_x[0], a.d_x[-1])
        h = 1e-6
        xp = list(cx)
        xm = list(cx)
        xp[2] += h
        xm[2] -= h
        self.assertAlmostEqual(a.d_x[2], (total_length(xp) - total_length(xm)) / (2 * h), places=6)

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
        c = cl.ClothoidCurve((0, 0, 0, 0.1), 0.02, 10)
        r = c.closest_point(4, 3)
        self.assertTrue(r.ok)
        self.assertTrue(r.orthogonal)
        self.assertEqual(r.segment, 0)
        x, y = c.eval(r.s, r.t)
        self.assertAlmostEqual(x, 4, places=10)
        self.assertAlmostEqual(y, 3, places=10)
        # t is the signed distance from the offset curve
        o = c.closest_point(4, 3, offset=0.5)
        self.assertAlmostEqual(o.s, r.s, places=12)
        self.assertAlmostEqual(o.t, r.t - 0.5, places=12)
        sae = c.closest_point_SAE(4, 3, -0.5)
        self.assertEqual(sae.s, o.s)
        self.assertEqual(sae.t, -o.t)
        self.assertEqual(c.eval_SAE(1.0, 0.3), c.eval(1.0, -0.3))
        behind = c.closest_point(-2, 1)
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
            L.closest_point(0, 0)
        self.assertEqual(L.build_G2_cyclic([0, 2, 4, 4, 2, 0], [0, 3, 2, 0, -1, 0]), cl.Status.ok)
        self.assertTrue(L.has_index)
        r = L.closest_point(1, 1)
        self.assertEqual(r.segment, L.find_segment(r.s))
        self.assertAlmostEqual(abs(r.t), r.distance, places=12)
        n = L.num_segments
        w = L.closest_point_in_range(1, 1, n - 1, 0)  # wraps around the closed list
        self.assertIn(w.segment, (n - 1, 0))
        self.assertGreaterEqual(w.distance, r.distance)
        s = L.closest_point_in_s_range_SAE(1, 1, r.s - 0.1, r.s + 0.1)
        self.assertAlmostEqual(s.s, r.s, places=12)
        self.assertAlmostEqual(s.t, -r.t, places=12)
        box = L.bounding_box()
        self.assertLessEqual(box.x_min, 0)
        self.assertGreaterEqual(box.x_max, 4)
        with self.assertRaises(IndexError):
            L.closest_point_in_range(1, 1, 0, n)
        L.make_open()
        with self.assertRaises(ValueError):
            L.closest_point_in_range(1, 1, n - 1, 0)
        with self.assertRaises(ValueError):
            L.closest_point_in_s_range(1, 1, 3, 1)


class TestIntersections(unittest.TestCase):
    def test_curves(self):
        line = cl.ClothoidCurve((-2, 0, 0, 0), 0, 4)
        circle = cl.ClothoidCurve((1, 0, math.pi / 2, 1), 0, 2 * math.pi)
        xs = line.intersect(circle)
        self.assertEqual(len(xs), 3)  # the circle passes (1, 0) at both ends
        self.assertAlmostEqual(xs[0].s1, 1, places=12)
        self.assertAlmostEqual(xs[0].point[0], -1, places=12)
        self.assertFalse(xs[0].overlap)
        self.assertEqual(len(line.intersect(circle, 0.5)), 2)  # the line y = 0.5
        self.assertEqual(len(line.intersect_SAE(circle, -0.5)), 2)
        self.assertTrue(line.collision(circle))
        self.assertFalse(line.collision(cl.ClothoidCurve((-2, 1, 0, 0), 0, 4)))

    def test_lists(self):
        a = cl.ClothoidList()
        a.build_G2([0, 1, 2, 3, 4], [0, 1, 0.5, 2, 1], 0.3, -0.2)
        shared = a.intersect(a)
        self.assertEqual(len(shared), 1)
        self.assertTrue(shared[0].overlap)
        self.assertAlmostEqual(shared[0].s1_end, a.length, places=10)
        # more intersections than the first buffer of the module
        spiral = cl.ClothoidCurve((0, 0, 0, 0.1), 0.3, 24)
        b = cl.ClothoidList()
        b.push_back(spiral)
        many = b.intersect(cl.ClothoidCurve((-1, 1, 0.2, 0), 0, 3))
        self.assertGreater(len(many), 16)
        self.assertEqual(many, sorted(many, key=lambda x: x.s1))
        self.assertTrue(b.collision_SAE(cl.ClothoidCurve((-1, 1, 0.2, 0), 0, 3)))
        self.assertIn("Intersection(", repr(many[0]))

    def test_collision_hint(self):
        xs = [0.4 * i for i in range(31)]
        path = cl.ClothoidList()
        path.build_G2(xs, [math.sin(x) for x in xs], 0.0, 0.0)
        hint = cl.CollisionHint()
        self.assertIsNone(hint.segment1)
        self.assertEqual(repr(hint), "CollisionHint(segment1=None, segment2=None)")
        for k in range(10):
            moved = cl.ClothoidList()
            moved.push_back(path)
            moved.rotate(0.2 + 0.01 * k, 4 + 0.1 * k, 0)
            hit = path.collision(moved, 0.1, 0.1, hint=hint)
            self.assertEqual(hit, path.collision(moved, 0.1, 0.1))
            self.assertTrue(hit)
            # the hint names a pair of segments that meet
            s1, s2 = hint.segment1, hint.segment2
            self.assertTrue(path[s1].collision(moved[s2], 0.1, 0.1))
            self.assertEqual(path.collision_SAE(moved, -0.1, -0.1, hint), hit)
        # with an arc the second segment is 0
        arc_hint = cl.CollisionHint()
        self.assertTrue(path.collision(moved[s2], 0.1, 0.1, hint=arc_hint))
        self.assertEqual(arc_hint.segment2, 0)
        # no collision leaves the hint as it was, and a stale hint is ignored
        far = cl.ClothoidList()
        far.push_back(path)
        far.translate(0, 10)
        self.assertFalse(path.collision(far, hint=hint))
        self.assertEqual((hint.segment1, hint.segment2), (s1, s2))
        hint.segment1 = 1000
        self.assertTrue(path.collision(moved, 0.1, 0.1, hint=hint))
        self.assertLess(hint.segment1, path.num_segments)
        hint.segment1 = None
        self.assertIsNone(hint.segment1)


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


class TestArcs(unittest.TestCase):
    def test_segments_and_arcs(self):
        s = cl.build_segment((1, 2), (4, 6))
        self.assertTrue(s.ok)
        self.assertEqual(s.curve.length, 5)
        self.assertEqual(s.curve.kappa_begin, 0)
        a = cl.build_arc_G1((1, 0, math.pi / 2), (0, 1))
        self.assertTrue(a.ok)
        self.assertAlmostEqual(a.curve.kappa_begin, 1, places=14)
        self.assertAlmostEqual(a.curve.length, math.pi / 2, places=14)
        a = cl.build_arc_3P((1, 0), (0, 1), (-1, 0))
        self.assertAlmostEqual(a.curve.length, math.pi, places=14)
        self.assertEqual(cl.build_arc_3P((0, 0), (3, 3), (1, 1)).status, cl.Status.invalid_input)
        self.assertEqual(cl.build_segment((0, 0), (0, 0)).status, cl.Status.invalid_input)

    def test_biarcs(self):
        b = cl.build_biarc((1, 0, math.pi / 2), (-1, 0, -math.pi / 2))
        self.assertTrue(b.ok)
        self.assertEqual(len(b.segments), 2)
        self.assertAlmostEqual(b.length, math.pi, places=14)
        self.assertAlmostEqual(b.state_middle.y, 1, places=14)
        b = cl.build_biarc_3P((0, 0), (1, 1), (2, 0))
        self.assertAlmostEqual(b.state_middle.x, 1, places=14)
        lst = cl.ClothoidList()
        lst.push_back(b)
        lst.push_back_biarc((3, 1, math.pi / 2))
        self.assertEqual(lst.num_segments, 4)
        self.assertAlmostEqual(lst.eval(lst.length)[0], 3, places=13)
        lst.push_back_biarc((0, 0, 0), (1, 1, 0))
        self.assertEqual(lst.num_segments, 6)
        self.assertEqual(lst.build_biarc_G1([0, 2, 2, 0, 0], [0, 0, 1, 1, 0]), cl.Status.ok)
        self.assertEqual(lst.num_segments, 8)
        self.assertEqual(lst.build_biarc_G1([0, 1, 2], [0, 1, 0], [0, 0, 0]), cl.Status.ok)
        self.assertEqual(lst.num_segments, 4)
        self.assertEqual(lst.build_biarc_G1([0, 1, 1], [0, 0, 0]), cl.Status.invalid_input)


class TestReedsShepp(unittest.TestCase):
    def test_reeds_shepp(self):
        p = cl.build_reeds_shepp((0, 0, 0), (-5, 0, 0), 1)
        self.assertTrue(p.ok)
        self.assertAlmostEqual(p.length, 5, places=14)
        self.assertEqual(len(p.segments), p.count)
        self.assertEqual(len(p.word), p.count)
        self.assertTrue(any(r and s.length > 0 for r, s in zip(p.reverse, p.segments)))
        q = cl.build_reeds_shepp((1, 1, 0), (3, 3, math.pi / 2), 0.5)
        self.assertAlmostEqual(q.length, math.pi, places=14)
        a = cl.reeds_shepp_length((0, 0, 0), (-1, 2, 1), 1.5)
        e = cl.reeds_shepp_length((0, 0, 0), (-1, 2, 1), 1.5, cl.ReedsSheppMethod.exhaustive)
        self.assertAlmostEqual(a, e, places=12)
        self.assertTrue(math.isnan(cl.reeds_shepp_length((0, 0, 0), (1, 1, 0), 0)))
        lst = cl.ClothoidList()
        lst.push_back(q)
        self.assertEqual(lst.num_segments, q.count)

    def test_reeds_shepp_to_point(self):
        p = cl.build_reeds_shepp_to_point((0, 0, 0), (3, 1), 1)
        self.assertTrue(p.ok)
        L = cl.reeds_shepp_length_to_point((0, 0, 0), (3, 1), 1)
        self.assertAlmostEqual(p.length, L, places=13)
        last = p.segments[-1]
        heading = last.theta_end + (math.pi if p.reverse[-1] else 0)
        self.assertAlmostEqual(cl.reeds_shepp_length((0, 0, 0), (3, 1, heading), 1), L, places=12)
        self.assertLessEqual(L, min(cl.reeds_shepp_length((0, 0, 0), (3, 1, t / 10), 1) for t in range(-31, 32)) + 1e-12)


class TestPolyline(unittest.TestCase):
    def test_polyline(self):
        p = cl.ClothoidList()
        self.assertEqual(p.build_polyline([0, 1, 2, 3], [0, 0, 1, 1]), cl.Status.ok)
        self.assertEqual(p.num_segments, 3)
        self.assertAlmostEqual(p.length, 2 + math.sqrt(2), places=14)
        self.assertEqual(p.push_back_segment((3, 4)), cl.Status.ok)
        self.assertEqual(p.num_segments, 4)
        self.assertEqual(p.build_polyline([0, 1, 1], [0, 0, 0]), cl.Status.invalid_input)
        c = cl.ClothoidCurve((2, 0, math.pi / 2, 0.5), 0, 4 * math.pi)
        self.assertEqual(p.build_polyline(c, 0.01), cl.Status.ok)
        self.assertEqual(p.num_segments, 32)
        lst = cl.ClothoidList()
        lst.push_back(c)
        q = cl.ClothoidList()
        self.assertEqual(q.build_polyline(lst, 0.01), cl.Status.ok)
        self.assertEqual(q.num_segments, 32)


class TestDubins(unittest.TestCase):
    def test_dubins(self):
        p = cl.build_dubins((0, 0, 0), (0, 2, math.pi), 1)
        self.assertTrue(p.ok)
        self.assertEqual(p.type, cl.DubinsType.LSL)
        self.assertAlmostEqual(p.length, math.pi, places=14)
        self.assertEqual(len(p.segments), 3)
        h = 1e-6
        a = cl.build_dubins((0, 0, 0.3 + h), (4, 1, -0.5), 1.5).length
        b = cl.build_dubins((0, 0, 0.3 - h), (4, 1, -0.5), 1.5).length
        q = cl.build_dubins((0, 0, 0.3), (4, 1, -0.5), 1.5)
        self.assertAlmostEqual(q.derivatives.length.d_theta0, (a - b) / (2 * h), places=6)
        lst = cl.ClothoidList()
        lst.push_back(q)
        self.assertEqual(lst.num_segments, 3)
        self.assertAlmostEqual(lst.length, q.length, places=14)
        self.assertEqual(cl.build_dubins((0, 0, 0), (1, 1, 0), 0).status, cl.Status.invalid_input)

    def test_dubins_3p(self):
        r = cl.build_dubins_3p((0, 0, 0), (2, 1), (4, 0, -1), 1)
        self.assertTrue(r.ok)
        self.assertEqual(len(r.paths), 2)
        self.assertGreater(r.evaluations, 0)
        s = cl.build_dubins_3p((0, 0, 0), (2, 1), (4, 0, -1), 1, method=cl.Dubins3pMethod.sample)
        self.assertLessEqual(r.length, s.length + 1e-12)
        self.assertAlmostEqual(r.paths[1].segments[0].theta_begin, r.theta_middle, places=15)
        lst = cl.ClothoidList()
        lst.push_back(r)
        self.assertEqual(lst.num_segments, 6)
        self.assertEqual(
            cl.build_dubins_3p((0, 0, 0), (2, 1), (4, 0, -1), 1, tolerance=0).status, cl.Status.invalid_input
        )


class TestOffsetsAndParts(unittest.TestCase):
    def setUp(self):
        self.list = cl.ClothoidList()
        self.assertEqual(self.list.build_G2([0, 1, 2, 3, 4], [0, 1, 0.5, 2, 1], 0.3, -0.2), cl.Status.ok)

    def test_offset_curve(self):
        c = cl.ClothoidCurve((2, 0, math.pi / 2, 0.5), 0, math.pi)  # half circle of radius 2
        self.assertAlmostEqual(c.offset_length(1), math.pi / 2, places=14)
        self.assertAlmostEqual(c.length_SAE(1), 3 * math.pi / 2, places=14)
        st = c.state(1.0, 1)
        self.assertAlmostEqual(st.kappa, 1, places=14)  # radius 1
        self.assertEqual((st.x, st.y), c.eval(1.0, 1))
        b = c.bounding_box(1)
        self.assertAlmostEqual(b.x_max, 1, places=14)
        self.assertAlmostEqual(b.y_max, 1, places=14)
        self.assertEqual(self.list.offset_length(0), self.list.length)
        self.assertGreater(self.list.length_SAE(0.2), 0)
        self.assertLessEqual(self.list.bounding_box(0.3).x_min, self.list.bounding_box().x_min)
        self.assertEqual(self.list.state_SAE(1.5, 0.2), self.list.state(1.5, -0.2))

    def test_sample(self):
        c = cl.ClothoidCurve((0, 0, 0, 0), 1, 3)
        s = c.sample(0.1, math.inf)
        self.assertEqual((s[0], s[-1]), (0, 3))
        self.assertTrue(all(c.theta(b) - c.theta(a) <= 0.1 + 1e-12 for a, b in zip(s, s[1:])))
        self.assertEqual(c.sample_SAE(0.1, 0.5, 0.3), c.sample(0.1, 0.5, -0.3))
        s = self.list.sample(0.05, 0.2, 0.1)
        self.assertTrue(set(self.list.abscissae) <= set(s))
        with self.assertRaises(ValueError):
            c.sample(0, 1)
        with self.assertRaises(ValueError):
            cl.ClothoidList().sample(0.1, 0.1)

    def test_trim(self):
        part = cl.ClothoidList()
        self.assertEqual(self.list.trim(1.3, 3.7, part), cl.Status.ok)
        self.assertAlmostEqual(part.length, 2.4, places=13)
        x, y = part.eval(0.5)
        x1, y1 = self.list.eval(1.8)
        self.assertAlmostEqual(x, x1, places=12)
        self.assertAlmostEqual(y, y1, places=12)
        L = copy.copy(self.list)
        self.assertEqual(L.trim(1.3, 3.7), cl.Status.ok)
        self.assertEqual(L.segments, part.segments)
        self.assertEqual(L.trim(3, 2), cl.Status.invalid_input)
        closed = cl.ClothoidList()
        self.assertEqual(closed.build_G2_cyclic([0, 2, 2, 0, 0], [0, 0, 2, 2, 0]), cl.Status.ok)
        self.assertEqual(closed.trim(closed.length - 1, 1), cl.Status.ok)  # across the closing point
        self.assertAlmostEqual(closed.length, 2, places=13)
        self.assertFalse(closed.is_closed)

    def test_append_and_origin(self):
        L = cl.ClothoidList()
        self.assertEqual(L.push_back_G1((0, 0, 0), (1, 1, math.pi / 2)), cl.Status.ok)
        self.assertEqual(L.push_back(self.list), cl.Status.ok)
        self.assertEqual(L.num_segments, 1 + self.list.num_segments)
        L.change_origin(5, 6)
        self.assertEqual((L.segment(0).x_begin, L.segment(0).y_begin), (5, 6))
        c = cl.ClothoidCurve((1, 2, 0, 0), 0, 1)
        c.change_origin(3, 4)
        self.assertEqual((c.x_begin, c.y_begin), (3, 4))

    def test_from_breakpoints(self):
        L = cl.ClothoidList()
        self.assertEqual(L.build_from_curvature((0, 0, 0), [0, 1, 3], [0, 1, -1]), cl.Status.ok)
        self.assertEqual(L.num_segments, 2)
        self.assertAlmostEqual(L.state_end().theta, 0.5, places=14)
        self.assertEqual(L.build_from_curvature((0, 0, 0), [0, 1, 1], [0, 1, -1]), cl.Status.invalid_input)
        G = self.list
        segs = G.segments
        end = G.state_end()
        x = [c.x_begin for c in segs] + [end.x]
        y = [c.y_begin for c in segs] + [end.y]
        th = [c.theta_begin for c in segs] + [end.theta]
        k = [c.kappa_begin for c in segs] + [end.kappa]
        R = cl.ClothoidList()
        self.assertEqual(R.build_from_nodes(x, y, G.abscissae, th, k), cl.Status.ok)
        for a, b in zip(R.segments, segs):
            self.assertAlmostEqual(a.dkappa, b.dkappa, places=12)

    def test_joints(self):
        g = self.list.joint_gap(0)
        self.assertAlmostEqual(g.kappa, 0, places=10)
        closure = self.list.joint_gap(self.list.num_segments - 1)
        self.assertAlmostEqual(closure.x, -4, places=12)
        self.assertAlmostEqual(closure.theta, 0.5, places=12)
        with self.assertRaises(IndexError):
            self.list.joint_gap(self.list.num_segments)
        self.assertEqual(self.list.wrap(-1), -1)


class TestNewApi(unittest.TestCase):
    def test_pose_and_tuples(self):
        p = cl.Pose(1, 2, 0.5)
        self.assertEqual((p.x, p.y, p.theta), (1, 2, 0.5))
        self.assertIn("Pose(", repr(p))
        # a Pose and a tuple give the same clothoid
        a = cl.build_G1(cl.Pose(0, 0, 0.3), cl.Pose(2, 1, -0.4)).curve
        b = cl.build_G1((0, 0, 0.3), (2, 1, -0.4)).curve
        self.assertEqual(a, b)
        c = cl.ClothoidCurve(cl.CurveState(0, 0, 0, 0.1), 0.2, 2)
        self.assertEqual(c, cl.ClothoidCurve((0, 0, 0, 0.1), 0.2, 2))
        with self.assertRaises(ValueError):
            cl.ClothoidCurve((0, 0, 0, 0.1), 0.2, -1)
        with self.assertRaises(TypeError):
            cl.build_G1((0, 0), (2, 1, -0.4))

    def test_end_conditions(self):
        L = cl.ClothoidList()
        x, y = [0, 1, 2, 3], [0, 1, 0, 1]
        self.assertEqual(L.build_G2(x, y, cl.EndCondition(0.1, 0.2), (-0.1, 0.0)), cl.Status.ok)
        self.assertEqual(L.num_segments, len(x) + 3)
        self.assertAlmostEqual(L.kappa(0), 0.2, places=10)
        self.assertEqual(L.build_G2(x, y, 0.1, -0.1), cl.Status.ok)  # the angles only
        self.assertEqual(L.num_segments, len(x) - 1)

    def test_joint_gaps(self):
        L = cl.ClothoidList()
        self.assertEqual(L.build_G2([0, 1, 2, 3], [0, 1, 0, 1], 0.0, 0.0), cl.Status.ok)
        g = L.max_joint_gap()
        self.assertLess(max(g.x, g.y, g.theta, g.kappa), 1e-9)
        c = L.closing_gap()
        self.assertAlmostEqual(c.x, -3, places=12)
        with self.assertRaises(ValueError):
            cl.ClothoidList().closing_gap()

    def test_reeds_shepp_pose(self):
        p = cl.build_reeds_shepp((0, 0, 0), (-6, -2.5, 0), 1 / 4.5)
        self.assertEqual(p.gear_changes(), 2)
        self.assertTrue(p.backward(p.length / 2))
        q = p.pose(p.length)
        self.assertAlmostEqual(q.x, -6, places=9)
        self.assertAlmostEqual(q.y, -2.5, places=9)
        self.assertAlmostEqual(math.remainder(q.theta, 2 * math.pi), 0, places=9)

    def test_dubins_route(self):
        L = cl.ClothoidList()
        x, y = [0, 3, 6, 6, 2], [0, 2, 0, 4, 5]
        self.assertEqual(L.build_dubins_route(x, y, 0, math.pi, 0.5), cl.Status.ok)
        self.assertEqual(L.num_segments, 3 * (len(x) - 1))
        e = L.state_end()
        self.assertAlmostEqual(e.x, 2, places=9)
        self.assertAlmostEqual(e.y, 5, places=9)
        self.assertAlmostEqual(math.remainder(e.theta - math.pi, 2 * math.pi), 0, places=9)
        d = cl.build_dubins((0, 0, 0.3), (4, 1, -0.5), 1.5)
        self.assertIsInstance(d.derivatives.length.d_theta0, float)


if __name__ == "__main__":
    unittest.main()
