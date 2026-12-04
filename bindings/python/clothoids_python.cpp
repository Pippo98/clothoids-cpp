// Python module: a thin layer over the C++ library (no code of its own).
//
// Points and vectors are returned as (x, y) tuples, sequences of abscissae give (xs, ys) lists. Failures are reported
// through the returned Status, as in C++. The C++ exceptions thrown here are the way pybind11 raises Python exceptions
// (ValueError, IndexError); the copy of a ClothoidList throws std::bad_alloc, a MemoryError, when it fails to allocate.

#include <pybind11/operators.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>

#include <array>
#include <filesystem>
#include <fstream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "clothoids/clothoids.hpp"
#include "clothoids/io.hpp"

namespace py = pybind11;
using namespace clothoids;

namespace {

  using Points = std::vector<double>;

  // All the intersections of intersect(out): a second call with the count when the first buffer is too small.
  template <class F>
  std::vector<Intersection> all_intersections(F &&intersect) {
    std::vector<Intersection> out(16);
    IntersectionResult r = intersect(std::span<Intersection>(out));
    if (r.status == Status::capacity_exceeded) {
      out.resize(r.count);
      r = intersect(std::span<Intersection>(out));
    }
    out.resize(std::min(out.size(), r.count));
    return out;
  }

  // All the abscissae of sample(out): a second call with the count when the first buffer is too small.
  template <class F>
  Points all_samples(F &&sample) {
    Points out(64);
    SampleResult r = sample(std::span<double>(out));
    if (r.status == Status::capacity_exceeded) {
      out.resize(r.count);
      r = sample(std::span<double>(out));
    }
    if (r.status == Status::invalid_input) {
      throw std::invalid_argument("max_angle and max_length must be > 0");
    }
    out.resize(r.count);
    return out;
  }

  // The file functions of io.hpp on a path; a file that cannot be opened is Status::io_error.
  template <auto Write>
  Status write_file(const ClothoidList &L, const std::filesystem::path &path) {
    std::ofstream out(path, std::ios::binary);
    if (!out) {
      return Status::io_error;
    }
    const Status st = Write(out, L);
    out.close();
    return st != Status::ok ? st : (out ? Status::ok : Status::io_error);
  }

  template <class Read>
  LoadResult read_file(ClothoidList &L, const std::filesystem::path &path, Read &&read) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
      L.clear();
      return { Status::io_error, 0 };
    }
    return read(in, L);
  }

  std::tuple<double, double> tuple(Vec2 v) {
    return { v.x, v.y };
  }

  // A point given as an (x, y) tuple or list.
  using Point = std::array<double, 2>;
  Vec2 vec(const Point &p) {
    return { p[0], p[1] };
  }

  // Evaluate f on every abscissa.
  template <class F>
  std::pair<Points, Points> sample(const Points &s, F &&f) {
    std::pair<Points, Points> r;
    r.first.reserve(s.size());
    r.second.reserve(s.size());
    for (double si : s) {
      const Vec2 p = f(si);
      r.first.push_back(p.x);
      r.second.push_back(p.y);
    }
    return r;
  }

  std::string repr(const ClothoidCurve &c) {
    std::ostringstream os;
    os.precision(10);
    os << "ClothoidCurve({ x0=" << c.x_begin() << ", y0=" << c.y_begin() << ", theta0=" << c.theta_begin()
       << ", kappa0=" << c.kappa_begin() << " }, dkappa=" << c.dkappa() << ", length=" << c.length() << ")";
    return os.str();
  }

  template <std::size_t N>
  std::pair<Points, Points> moments(double a, double b, double c) {
    const FresnelMoments<N> m = generalized_fresnel_moments<N>(a, b, c);
    return { Points(m.C.begin(), m.C.end()), Points(m.S.begin(), m.S.end()) };
  }

  // Result of the spline angle solvers.
  struct SplineAngles {
    Status status{ Status::not_converged };
    int iterations{ 0 };
    Points theta;
  };

  // Result of the spline adjoints, with the gradients with respect to the points.
  struct SplineAdjoint {
    Status status{ Status::ok };
    Points d_x;
    Points d_y;
    double d_theta_init{ 0 };
    double d_theta_end{ 0 };
  };

  // The options with SplineOptions::warm_start set when there is a guess.
  SplineOptions warm(SplineOptions opt, const std::optional<Points> &guess) {
    opt.warm_start = guess.has_value();
    return opt;
  }

  void check_sizes(const Points &x, const Points &y) {
    if (x.size() != y.size()) {
      throw std::invalid_argument("x and y must have the same size");
    }
  }

  const ClothoidList &nonempty(const ClothoidList &L) {
    if (L.empty()) {
      throw std::invalid_argument("empty list");
    }
    return L;
  }

  // Preconditions of the closest point queries on a range of a list.
  void check_segment_range(const ClothoidList &L, std::size_t first_segment, std::size_t last_segment) {
    if (first_segment >= L.num_segments() || last_segment >= L.num_segments()) {
      throw py::index_error("segment index out of range");
    }
    if (first_segment > last_segment && !L.is_closed()) {
      throw std::invalid_argument("first_segment must be <= last_segment on an open list");
    }
  }

  void check_s_range(const ClothoidList &L, double s_begin, double s_end) {
    if (s_begin > s_end && !L.is_closed()) {
      throw std::invalid_argument("s_begin must be <= s_end on an open list");
    }
  }

  template <std::size_t N>
  void bind_g2_solution(py::module_ &m, const char *name) {
    using S = G2Solution<N>;
    py::class_<S>(m, name)
        .def_readonly("status", &S::status)
        .def_readonly("iterations", &S::iterations)
        .def_property_readonly("segments",
                               [](const S &s) {
                                 return std::vector<ClothoidCurve>(s.segments.begin(), s.segments.end());
                               })
        .def_property_readonly("ok", &S::ok)
        .def_property_readonly("length", &S::length);
  }

}  // namespace

PYBIND11_MODULE(clothoids, m) {
  m.doc()               = "G2 clothoid curves, G2 Hermite interpolation and G2 clothoid splines";
  m.attr("__version__") = std::string(clothoids::version());

  // -- Basic types ----------------------------------------------------------------------------------------------------
  py::enum_<Status>(m, "Status")
      .value("ok", Status::ok)
      .value("invalid_input", Status::invalid_input)
      .value("not_converged", Status::not_converged)
      .value("singular", Status::singular)
      .value("out_of_range", Status::out_of_range)
      .value("capacity_exceeded", Status::capacity_exceeded)
      .value("out_of_memory", Status::out_of_memory)
      .value("io_error", Status::io_error);

  py::enum_<SplineTarget>(m, "SplineTarget")
      .value("min_end_dkappa", SplineTarget::min_end_dkappa)
      .value("min_end_lengths", SplineTarget::min_end_lengths)
      .value("min_length", SplineTarget::min_length)
      .value("min_kappa2", SplineTarget::min_kappa2)
      .value("min_dkappa2", SplineTarget::min_dkappa2)
      .value("min_jerk2", SplineTarget::min_jerk2);

  py::class_<CurveState>(m, "CurveState")
      .def(py::init<>())
      .def(py::init([](double x, double y, double theta, double kappa) {
             return CurveState{ x, y, theta, kappa };
           }),
           py::arg("x"),
           py::arg("y"),
           py::arg("theta"),
           py::arg("kappa"))
      .def(py::init([](const py::tuple &t) {
        if (t.size() != 4) {
          throw std::invalid_argument("a CurveState is (x, y, theta, kappa)");
        }
        return CurveState{ t[0].cast<double>(), t[1].cast<double>(), t[2].cast<double>(), t[3].cast<double>() };
      }))
      .def_readwrite("x", &CurveState::x)
      .def_readwrite("y", &CurveState::y)
      .def_readwrite("theta", &CurveState::theta)
      .def_readwrite("kappa", &CurveState::kappa)
      .def(py::self == py::self)
      .def("__repr__", [](const CurveState &p) {
        std::ostringstream os;
        os << "CurveState(x=" << p.x << ", y=" << p.y << ", theta=" << p.theta << ", kappa=" << p.kappa << ")";
        return os.str();
      });

  py::implicitly_convertible<py::tuple, CurveState>();

  py::class_<Pose>(m, "Pose", "A point and a tangent angle (the heading of a vehicle); a tuple (x, y, theta) converts.")
      .def(py::init<>())
      .def(py::init([](double x, double y, double theta) {
             return Pose{ x, y, theta };
           }),
           py::arg("x"),
           py::arg("y"),
           py::arg("theta"))
      .def(py::init([](const py::tuple &t) {
        if (t.size() != 3) {
          throw std::invalid_argument("a Pose is (x, y, theta)");
        }
        return Pose{ t[0].cast<double>(), t[1].cast<double>(), t[2].cast<double>() };
      }))
      .def_readwrite("x", &Pose::x)
      .def_readwrite("y", &Pose::y)
      .def_readwrite("theta", &Pose::theta)
      .def(py::self == py::self)
      .def("__repr__", [](const Pose &p) {
        std::ostringstream os;
        os << "Pose(x=" << p.x << ", y=" << p.y << ", theta=" << p.theta << ")";
        return os.str();
      });
  py::implicitly_convertible<py::tuple, Pose>();

  py::class_<EndCondition>(m,
                           "EndCondition",
                           "Angle and curvature at an end of a spline; a tuple (theta, kappa) converts.")
      .def(py::init<>())
      .def(py::init([](double theta, double kappa) {
             return EndCondition{ theta, kappa };
           }),
           py::arg("theta"),
           py::arg("kappa"))
      .def(py::init([](const py::tuple &t) {
        if (t.size() != 2) {
          throw std::invalid_argument("an EndCondition is (theta, kappa)");
        }
        return EndCondition{ t[0].cast<double>(), t[1].cast<double>() };
      }))
      .def_readwrite("theta", &EndCondition::theta)
      .def_readwrite("kappa", &EndCondition::kappa)
      .def(py::self == py::self)
      .def("__repr__", [](const EndCondition &e) {
        std::ostringstream os;
        os << "EndCondition(theta=" << e.theta << ", kappa=" << e.kappa << ")";
        return os.str();
      });
  py::implicitly_convertible<py::tuple, EndCondition>();

  py::class_<BoundingBox>(m, "BoundingBox")
      .def(py::init<>())
      .def(py::init([](double x_min, double y_min, double x_max, double y_max) {
             return BoundingBox{ x_min, y_min, x_max, y_max };
           }),
           py::arg("x_min"),
           py::arg("y_min"),
           py::arg("x_max"),
           py::arg("y_max"))
      .def_readonly("x_min", &BoundingBox::x_min)
      .def_readonly("y_min", &BoundingBox::y_min)
      .def_readonly("x_max", &BoundingBox::x_max)
      .def_readonly("y_max", &BoundingBox::y_max)
      .def_property_readonly("empty", &BoundingBox::empty)
      .def("distance", &BoundingBox::distance, py::arg("x"), py::arg("y"))
      .def(py::self == py::self)
      .def("__repr__", [](const BoundingBox &b) {
        std::ostringstream os;
        os << "BoundingBox(x_min=" << b.x_min << ", y_min=" << b.y_min << ", x_max=" << b.x_max << ", y_max=" << b.y_max
           << ")";
        return os.str();
      });

  py::class_<ClosestPoint>(m, "ClosestPoint")
      .def_readonly("status", &ClosestPoint::status)
      .def_property_readonly("point",
                             [](const ClosestPoint &r) {
                               return tuple(r.point);
                             })
      .def_readonly("s", &ClosestPoint::s)
      .def_readonly("t", &ClosestPoint::t)
      .def_readonly("distance", &ClosestPoint::distance)
      .def_readonly("segment", &ClosestPoint::segment)
      .def_readonly("orthogonal", &ClosestPoint::orthogonal)
      .def_property_readonly("ok", &ClosestPoint::ok)
      .def("__repr__", [](const ClosestPoint &r) {
        std::ostringstream os;
        os.precision(10);
        os << "ClosestPoint(point=(" << r.point.x << ", " << r.point.y << "), s=" << r.s << ", t=" << r.t
           << ", distance=" << r.distance << ", segment=" << r.segment
           << ", orthogonal=" << (r.orthogonal ? "True" : "False") << ")";
        return os.str();
      });

  py::class_<Intersection>(m, "Intersection")
      .def_readonly("s1", &Intersection::s1)
      .def_readonly("s2", &Intersection::s2)
      .def_property_readonly("point",
                             [](const Intersection &x) {
                               return tuple(x.point);
                             })
      .def_readonly("segment1", &Intersection::segment1)
      .def_readonly("segment2", &Intersection::segment2)
      .def_readonly("overlap", &Intersection::overlap)
      .def_readonly("s1_end", &Intersection::s1_end)
      .def_readonly("s2_end", &Intersection::s2_end)
      .def("__repr__", [](const Intersection &x) {
        std::ostringstream os;
        os.precision(10);
        os << "Intersection(s1=" << x.s1 << ", s2=" << x.s2 << ", point=(" << x.point.x << ", " << x.point.y
           << "), segment1=" << x.segment1 << ", segment2=" << x.segment2;
        if (x.overlap) {
          os << ", overlap=True, s1_end=" << x.s1_end << ", s2_end=" << x.s2_end;
        }
        os << ")";
        return os.str();
      });

  // -- Fresnel --------------------------------------------------------------------------------------------------------
  m.def(
      "fresnel_cs",
      [](double x) {
        const FresnelCS f = fresnel_cs(x);
        return std::make_tuple(f.C, f.S);
      },
      py::arg("x"),
      "(C(x), S(x)), C(x) = int_0^x cos(pi/2 t^2) dt");
  m.def(
      "generalized_fresnel_cs",
      [](double a, double b, double c) {
        const FresnelCS f = generalized_fresnel_cs(a, b, c);
        return std::make_tuple(f.C, f.S);
      },
      py::arg("a"),
      py::arg("b"),
      py::arg("c"),
      "int_0^1 cos|sin(a/2 t^2 + b t + c) dt");
  m.def(
      "generalized_fresnel_moments",
      [](int n, double a, double b, double c) {
        switch (n) {
          case 1:
            return moments<1>(a, b, c);
          case 2:
            return moments<2>(a, b, c);
          case 3:
            return moments<3>(a, b, c);
          case 4:
            return moments<4>(a, b, c);
          case 5:
            return moments<5>(a, b, c);
          default:
            throw std::invalid_argument("n must be in 1..5");
        }
      },
      py::arg("n"),
      py::arg("a"),
      py::arg("b"),
      py::arg("c"),
      "([X_0..X_{n-1}], [Y_0..Y_{n-1}]), X_k = int_0^1 t^k cos(a/2 t^2 + b t + c) dt");

  // -- ClothoidCurve --------------------------------------------------------------------------------------------------
  py::class_<ClothoidCurve>(m, "ClothoidCurve")
      .def(py::init<>())
      .def(py::init([](const CurveState &start, double dkappa, double length) {
             if (!(length >= 0)) {
               throw std::invalid_argument("the length must be >= 0");
             }
             return ClothoidCurve(start, dkappa, length);
           }),
           py::arg("start"),
           py::arg("dkappa"),
           py::arg("length"),
           "The clothoid from the state start (x, y, theta, kappa), a CurveState or a tuple.")
      .def_property_readonly("x_begin", &ClothoidCurve::x_begin)
      .def_property_readonly("y_begin", &ClothoidCurve::y_begin)
      .def_property_readonly("theta_begin", &ClothoidCurve::theta_begin)
      .def_property_readonly("kappa_begin", &ClothoidCurve::kappa_begin)
      .def_property_readonly("dkappa", &ClothoidCurve::dkappa)
      .def_property_readonly("length", py::overload_cast<>(&ClothoidCurve::length, py::const_))
      .def_property_readonly("x_end", &ClothoidCurve::x_end)
      .def_property_readonly("y_end", &ClothoidCurve::y_end)
      .def_property_readonly("theta_end", &ClothoidCurve::theta_end)
      .def_property_readonly("kappa_end", &ClothoidCurve::kappa_end)
      .def("state_begin", &ClothoidCurve::state_begin)
      .def("state_end", &ClothoidCurve::state_end)
      .def("theta", &ClothoidCurve::theta, py::arg("s"))
      .def("kappa", &ClothoidCurve::kappa, py::arg("s"))
      .def("state", py::overload_cast<double>(&ClothoidCurve::state, py::const_), py::arg("s"))
      .def(
          "eval",
          [](const ClothoidCurve &c, double s) {
            return tuple(c.eval(s));
          },
          py::arg("s"))
      .def(
          "eval",
          [](const ClothoidCurve &c, const Points &s) {
            return sample(s, [&](double t) {
              return c.eval(t);
            });
          },
          py::arg("s"))
      .def(
          "eval_D",
          [](const ClothoidCurve &c, double s) {
            return tuple(c.eval_D(s));
          },
          py::arg("s"))
      .def(
          "eval_DD",
          [](const ClothoidCurve &c, double s) {
            return tuple(c.eval_DD(s));
          },
          py::arg("s"))
      .def(
          "eval_DDD",
          [](const ClothoidCurve &c, double s) {
            return tuple(c.eval_DDD(s));
          },
          py::arg("s"))
      .def(
          "eval",
          [](const ClothoidCurve &c, double s, double offset) {
            return tuple(c.eval(s, offset));
          },
          py::arg("s"),
          py::arg("offset"))
      .def(
          "eval",
          [](const ClothoidCurve &c, const Points &s, double offset) {
            return sample(s, [&](double t) {
              return c.eval(t, offset);
            });
          },
          py::arg("s"),
          py::arg("offset"))
      .def(
          "eval_SAE",
          [](const ClothoidCurve &c, double s, double offset) {
            return tuple(c.eval_SAE(s, offset));
          },
          py::arg("s"),
          py::arg("offset"))
      .def(
          "eval_SAE",
          [](const ClothoidCurve &c, const Points &s, double offset) {
            return sample(s, [&](double t) {
              return c.eval_SAE(t, offset);
            });
          },
          py::arg("s"),
          py::arg("offset"))
      .def("closest_point", &ClothoidCurve::closest_point, py::arg("qx"), py::arg("qy"), py::arg("offset") = 0.0)
      .def("closest_point_SAE",
           &ClothoidCurve::closest_point_SAE,
           py::arg("qx"),
           py::arg("qy"),
           py::arg("offset") = 0.0)
      .def(
          "intersect",
          [](const ClothoidCurve &c, const ClothoidCurve &other, double offset, double other_offset) {
            return all_intersections([&](std::span<Intersection> out) {
              return c.intersect(other, out, offset, other_offset);
            });
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0,
          "Intersections with another arc (a list of Intersection, sorted by s1), the offsets positive on the left.")
      .def(
          "intersect_SAE",
          [](const ClothoidCurve &c, const ClothoidCurve &other, double offset, double other_offset) {
            return all_intersections([&](std::span<Intersection> out) {
              return c.intersect_SAE(other, out, offset, other_offset);
            });
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0)
      .def("collision",
           &ClothoidCurve::collision,
           py::arg("other"),
           py::arg("offset")       = 0.0,
           py::arg("other_offset") = 0.0)
      .def("collision_SAE",
           &ClothoidCurve::collision_SAE,
           py::arg("other"),
           py::arg("offset")       = 0.0,
           py::arg("other_offset") = 0.0)
      .def("bounding_box", py::overload_cast<>(&ClothoidCurve::bounding_box, py::const_))
      .def("bounding_box", py::overload_cast<double>(&ClothoidCurve::bounding_box, py::const_), py::arg("offset"))
      .def("bounding_box_SAE", &ClothoidCurve::bounding_box_SAE, py::arg("offset"))
      .def("state",
           py::overload_cast<double, double>(&ClothoidCurve::state, py::const_),
           py::arg("s"),
           py::arg("offset"))
      .def("state_SAE", &ClothoidCurve::state_SAE, py::arg("s"), py::arg("offset"))
      .def("offset_length", py::overload_cast<double>(&ClothoidCurve::length, py::const_), py::arg("offset"))
      .def("length_SAE", &ClothoidCurve::length_SAE, py::arg("offset"))
      .def(
          "sample",
          [](const ClothoidCurve &c, double max_angle, double max_length, double offset) {
            return all_samples([&](std::span<double> out) {
              return c.sample(max_angle, max_length, out, offset);
            });
          },
          py::arg("max_angle"),
          py::arg("max_length"),
          py::arg("offset") = 0.0,
          "Abscissae for drawing the curve, or its offset curve, as a polyline: the tangent turns by at most "
          "max_angle and the curve is at most max_length long between two of them (either can be math.inf).")
      .def(
          "sample_SAE",
          [](const ClothoidCurve &c, double max_angle, double max_length, double offset) {
            return all_samples([&](std::span<double> out) {
              return c.sample_SAE(max_angle, max_length, out, offset);
            });
          },
          py::arg("max_angle"),
          py::arg("max_length"),
          py::arg("offset") = 0.0)
      .def(
          "tangent",
          [](const ClothoidCurve &c, double s) {
            return tuple(c.tangent(s));
          },
          py::arg("s"))
      .def(
          "normal",
          [](const ClothoidCurve &c, double s) {
            return tuple(c.normal(s));
          },
          py::arg("s"))
      .def("integral_curvature2", &ClothoidCurve::integral_curvature2)
      .def("integral_jerk2", &ClothoidCurve::integral_jerk2)
      .def("integral_snap2", &ClothoidCurve::integral_snap2)
      .def("theta_range",
           [](const ClothoidCurve &c) {
             const Interval r = c.theta_range();
             return std::make_tuple(r.min, r.max);
           })
      .def("kappa_range",
           [](const ClothoidCurve &c) {
             const Interval r = c.kappa_range();
             return std::make_tuple(r.min, r.max);
           })
      .def("theta_total_variation", &ClothoidCurve::theta_total_variation)
      .def("kappa_total_variation", &ClothoidCurve::kappa_total_variation)
      .def("translate", &ClothoidCurve::translate, py::arg("dx"), py::arg("dy"))
      .def("rotate", &ClothoidCurve::rotate, py::arg("angle"), py::arg("cx"), py::arg("cy"))
      .def("scale", &ClothoidCurve::scale, py::arg("factor"))
      .def("reverse", &ClothoidCurve::reverse)
      .def("trim", &ClothoidCurve::trim, py::arg("s_begin"), py::arg("s_end"))
      .def("change_origin", &ClothoidCurve::change_origin, py::arg("x0"), py::arg("y0"))
      .def("change_curvilinear_origin", &ClothoidCurve::change_curvilinear_origin, py::arg("s0"), py::arg("length"))
      .def(py::self == py::self)
      .def("__copy__",
           [](const ClothoidCurve &c) {
             return c;
           })
      .def("__deepcopy__",
           [](const ClothoidCurve &c, py::dict) {
             return c;
           })
      .def("__repr__", &repr);

  // -- G1 -------------------------------------------------------------------------------------------------------------
  py::class_<G1Result>(m, "G1Result")
      .def_readonly("status", &G1Result::status)
      .def_readonly("iterations", &G1Result::iterations)
      .def_readonly("curve", &G1Result::curve)
      .def_property_readonly("ok", &G1Result::ok);
  py::class_<AngleSensitivity>(m, "AngleSensitivity")
      .def_readonly("d_theta0", &AngleSensitivity::d_theta0)
      .def_readonly("d_theta1", &AngleSensitivity::d_theta1);
  py::class_<G1Derivatives>(m, "G1Derivatives")
      .def_readonly("length", &G1Derivatives::length)
      .def_readonly("kappa0", &G1Derivatives::kappa0)
      .def_readonly("dkappa", &G1Derivatives::dkappa)
      .def_readonly("kappa1", &G1Derivatives::kappa1);
  py::class_<PointSensitivity>(m, "PointSensitivity")
      .def_readonly("d_x0", &PointSensitivity::d_x0)
      .def_readonly("d_y0", &PointSensitivity::d_y0)
      .def_readonly("d_x1", &PointSensitivity::d_x1)
      .def_readonly("d_y1", &PointSensitivity::d_y1);
  py::class_<G1PointDerivatives>(m, "G1PointDerivatives")
      .def_readonly("length", &G1PointDerivatives::length)
      .def_readonly("kappa0", &G1PointDerivatives::kappa0)
      .def_readonly("dkappa", &G1PointDerivatives::dkappa)
      .def_readonly("kappa1", &G1PointDerivatives::kappa1);
  py::class_<G1ResultD>(m, "G1ResultD")
      .def_readonly("status", &G1ResultD::status)
      .def_readonly("iterations", &G1ResultD::iterations)
      .def_readonly("curve", &G1ResultD::curve)
      .def_readonly("derivatives", &G1ResultD::derivatives)
      .def_readonly("point_derivatives", &G1ResultD::point_derivatives)
      .def_property_readonly("ok", &G1ResultD::ok);
  py::class_<AngleSensitivity2>(m, "AngleSensitivity2")
      .def_readonly("d_theta0_theta0", &AngleSensitivity2::d_theta0_theta0)
      .def_readonly("d_theta0_theta1", &AngleSensitivity2::d_theta0_theta1)
      .def_readonly("d_theta1_theta1", &AngleSensitivity2::d_theta1_theta1);
  py::class_<G1SecondDerivatives>(m, "G1SecondDerivatives")
      .def_readonly("length", &G1SecondDerivatives::length)
      .def_readonly("kappa0", &G1SecondDerivatives::kappa0)
      .def_readonly("dkappa", &G1SecondDerivatives::dkappa)
      .def_readonly("kappa1", &G1SecondDerivatives::kappa1);
  py::class_<G1ResultDD>(m, "G1ResultDD")
      .def_readonly("status", &G1ResultDD::status)
      .def_readonly("iterations", &G1ResultDD::iterations)
      .def_readonly("curve", &G1ResultDD::curve)
      .def_readonly("derivatives", &G1ResultDD::derivatives)
      .def_readonly("point_derivatives", &G1ResultDD::point_derivatives)
      .def_readonly("second_derivatives", &G1ResultDD::second_derivatives)
      .def_property_readonly("ok", &G1ResultDD::ok);

  m.def(
      "build_G1",
      [](const Pose &p0, const Pose &p1, double tolerance, int max_iterations) {
        return build_G1(p0, p1, G1Options{ tolerance, max_iterations });
      },
      py::arg("p0"),
      py::arg("p1"),
      py::arg("tolerance")      = G1Options{}.tolerance,
      py::arg("max_iterations") = G1Options{}.max_iterations);
  m.def(
      "build_G1_D",
      [](const Pose &p0, const Pose &p1, double tolerance, int max_iterations) {
        return build_G1_D(p0, p1, G1Options{ tolerance, max_iterations });
      },
      py::arg("p0"),
      py::arg("p1"),
      py::arg("tolerance")      = G1Options{}.tolerance,
      py::arg("max_iterations") = G1Options{}.max_iterations);
  m.def(
      "build_G1_DD",
      [](const Pose &p0, const Pose &p1, double tolerance, int max_iterations) {
        return build_G1_DD(p0, p1, G1Options{ tolerance, max_iterations });
      },
      py::arg("p0"),
      py::arg("p1"),
      py::arg("tolerance")      = G1Options{}.tolerance,
      py::arg("max_iterations") = G1Options{}.max_iterations);

  // -- Segments, circle arcs and biarcs -------------------------------------------------------------------------------
  py::class_<ArcResult>(m, "ArcResult")
      .def_readonly("status", &ArcResult::status)
      .def_readonly("curve", &ArcResult::curve)
      .def_property_readonly("ok", &ArcResult::ok);
  py::class_<BiarcResult>(m, "BiarcResult")
      .def_readonly("status", &BiarcResult::status)
      .def_property_readonly("segments",
                             [](const BiarcResult &b) {
                               return std::vector<ClothoidCurve>(b.segments.begin(), b.segments.end());
                             })
      .def_property_readonly("ok", &BiarcResult::ok)
      .def_property_readonly("length", &BiarcResult::length)
      .def_property_readonly("state_middle", &BiarcResult::state_middle);
  m.def(
      "build_segment",
      [](const Point &p0, const Point &p1) {
        return build_segment(vec(p0), vec(p1));
      },
      py::arg("p0"),
      py::arg("p1"),
      "The segment from the point p0 to the point p1, each (x, y).");
  m.def(
      "build_arc_G1",
      [](const Pose &p0, const Point &p1) {
        return build_arc_G1(p0, vec(p1));
      },
      py::arg("p0"),
      py::arg("p1"),
      "The circle arc from the pose p0 to the point p1.");
  m.def(
      "build_arc_3P",
      [](const Point &p0, const Point &p1, const Point &p2) {
        return build_arc_3P(vec(p0), vec(p1), vec(p2));
      },
      py::arg("p0"),
      py::arg("p1"),
      py::arg("p2"),
      "The circle arc from p0 through p1 to p2.");
  m.def(
      "build_biarc",
      [](const Pose &p0, const Pose &p1) {
        return build_biarc(p0, p1);
      },
      py::arg("p0"),
      py::arg("p1"),
      "The two circle arcs from the pose p0 to the pose p1.");
  m.def(
      "build_biarc_3P",
      [](const Point &p0, const Point &p1, const Point &p2) {
        return build_biarc_3P(vec(p0), vec(p1), vec(p2));
      },
      py::arg("p0"),
      py::arg("p1"),
      py::arg("p2"),
      "The two circle arcs from p0 to p2 meeting at p1.");

  // -- Dubins paths ---------------------------------------------------------------------------------------------------
  py::enum_<DubinsType>(m, "DubinsType")
      .value("LSL", DubinsType::LSL)
      .value("RSR", DubinsType::RSR)
      .value("LSR", DubinsType::LSR)
      .value("RSL", DubinsType::RSL)
      .value("LRL", DubinsType::LRL)
      .value("RLR", DubinsType::RLR);
  py::class_<DubinsDerivatives>(m, "DubinsDerivatives").def_readonly("length", &DubinsDerivatives::length);
  py::class_<DubinsResult>(m, "DubinsResult")
      .def_readonly("status", &DubinsResult::status)
      .def_readonly("type", &DubinsResult::type)
      .def_property_readonly("segments",
                             [](const DubinsResult &r) {
                               return std::vector<ClothoidCurve>(r.segments.begin(), r.segments.end());
                             })
      .def_readonly("derivatives", &DubinsResult::derivatives)
      .def_property_readonly("ok", &DubinsResult::ok)
      .def_property_readonly("length", &DubinsResult::length);
  m.def(
      "build_dubins",
      [](const Pose &start, const Pose &goal, double k_max) {
        return build_dubins(start, goal, k_max);
      },
      py::arg("start"),
      py::arg("goal"),
      py::arg("k_max"),
      "The shortest path from the pose start to the pose goal with curvature at most k_max.");

  py::enum_<Dubins3pMethod>(m, "Dubins3pMethod")
      .value("sample", Dubins3pMethod::sample)
      .value("pattern_search", Dubins3pMethod::pattern_search)
      .value("pattern_trichotomy", Dubins3pMethod::pattern_trichotomy)
      .value("pattern_search_bracket", Dubins3pMethod::pattern_search_bracket)
      .value("pattern_trichotomy_bracket", Dubins3pMethod::pattern_trichotomy_bracket)
      .value("ellipse", Dubins3pMethod::ellipse);
  py::class_<Dubins3pResult>(m, "Dubins3pResult")
      .def_readonly("status", &Dubins3pResult::status)
      .def_property_readonly("paths",
                             [](const Dubins3pResult &r) {
                               return std::vector<DubinsResult>(r.paths.begin(), r.paths.end());
                             })
      .def_readonly("evaluations", &Dubins3pResult::evaluations)
      .def_property_readonly("ok", &Dubins3pResult::ok)
      .def_property_readonly("length", &Dubins3pResult::length)
      .def_property_readonly("theta_middle", &Dubins3pResult::theta_middle);
  m.def(
      "build_dubins_3p",
      [](const Pose &start,
         const Point &middle,
         const Pose &goal,
         double k_max,
         Dubins3pMethod method,
         double tolerance,
         double sample_angle,
         int sample_points,
         int max_evaluations) {
        return build_dubins_3p(start,
                               vec(middle),
                               goal,
                               k_max,
                               Dubins3pOptions{ method, tolerance, sample_angle, sample_points, max_evaluations });
      },
      py::arg("start"),
      py::arg("middle"),
      py::arg("goal"),
      py::arg("k_max"),
      py::arg("method")          = Dubins3pOptions{}.method,
      py::arg("tolerance")       = Dubins3pOptions{}.tolerance,
      py::arg("sample_angle")    = Dubins3pOptions{}.sample_angle,
      py::arg("sample_points")   = Dubins3pOptions{}.sample_points,
      py::arg("max_evaluations") = Dubins3pOptions{}.max_evaluations,
      "The shortest path through the point middle with bounded curvature: two Dubins paths, the middle angle free.");

  // -- Reeds-Shepp paths ----------------------------------------------------------------------------------------------
  py::enum_<ReedsSheppMethod>(m, "ReedsSheppMethod")
      .value("accelerated", ReedsSheppMethod::accelerated)
      .value("exhaustive", ReedsSheppMethod::exhaustive);
  py::class_<ReedsSheppResult>(m, "ReedsSheppResult")
      .def_readonly("status", &ReedsSheppResult::status)
      .def_property_readonly("segments",
                             [](const ReedsSheppResult &r) {
                               return std::vector<ClothoidCurve>(r.segments.begin(), r.segments.begin() + r.count);
                             })
      .def_property_readonly("reverse",
                             [](const ReedsSheppResult &r) {
                               return std::vector<bool>(r.reverse.begin(), r.reverse.begin() + r.count);
                             })
      .def_property_readonly("word",
                             [](const ReedsSheppResult &r) {
                               return std::string(r.word.data(), r.count);
                             })
      .def_readonly("count", &ReedsSheppResult::count)
      .def_property_readonly("ok", &ReedsSheppResult::ok)
      .def_property_readonly("length", &ReedsSheppResult::length)
      .def("pose",
           &ReedsSheppResult::pose,
           py::arg("s"),
           "The vehicle after driving s: its position and heading, plus pi when it drives backward.")
      .def("backward", &ReedsSheppResult::backward, py::arg("s"))
      .def("gear_changes", &ReedsSheppResult::gear_changes);
  m.def(
      "build_reeds_shepp",
      [](const Pose &start, const Pose &goal, double k_max, ReedsSheppMethod method) {
        return build_reeds_shepp(start, goal, k_max, method);
      },
      py::arg("start"),
      py::arg("goal"),
      py::arg("k_max"),
      py::arg("method") = ReedsSheppMethod::accelerated,
      "The shortest path from the pose start to the pose goal driving forward and backward with curvature at most "
      "k_max.");
  m.def(
      "reeds_shepp_length",
      [](const Pose &start, const Pose &goal, double k_max, ReedsSheppMethod method) {
        return reeds_shepp_length(start, goal, k_max, method);
      },
      py::arg("start"),
      py::arg("goal"),
      py::arg("k_max"),
      py::arg("method") = ReedsSheppMethod::accelerated,
      "The length of the path of build_reeds_shepp; nan for invalid input.");
  m.def(
      "build_reeds_shepp_to_point",
      [](const Pose &start, const Point &point, double k_max) {
        return build_reeds_shepp_to_point(start, vec(point), k_max);
      },
      py::arg("start"),
      py::arg("point"),
      py::arg("k_max"),
      "The shortest Reeds-Shepp path from the pose start to the point (x, y), the final heading free.");
  m.def(
      "reeds_shepp_length_to_point",
      [](const Pose &start, const Point &point, double k_max) {
        return reeds_shepp_length_to_point(start, vec(point), k_max);
      },
      py::arg("start"),
      py::arg("point"),
      py::arg("k_max"),
      "The length of the path of build_reeds_shepp_to_point; nan for invalid input.");

  // -- G2 Hermite -----------------------------------------------------------------------------------------------------
  bind_g2_solution<2>(m, "G2Solution2");
  bind_g2_solution<3>(m, "G2Solution3");
  m.def(
      "build_G2_2clothoids",
      [](const CurveState &p0, const CurveState &p1, double tolerance, int max_iterations) {
        return build_G2_2clothoids(p0, p1, G2Options{ tolerance, max_iterations });
      },
      py::arg("p0"),
      py::arg("p1"),
      py::arg("tolerance")      = G2Options{}.tolerance,
      py::arg("max_iterations") = G2Options{}.max_iterations);
  m.def(
      "build_G2_CLC",
      [](const CurveState &p0, const CurveState &p1, double tolerance, int max_iterations) {
        return build_G2_CLC(p0, p1, G2Options{ tolerance, max_iterations });
      },
      py::arg("p0"),
      py::arg("p1"),
      py::arg("tolerance")      = G2Options{}.tolerance,
      py::arg("max_iterations") = G2Options{}.max_iterations);
  m.def(
      "build_G2_3clothoids",
      [](const CurveState &p0,
         const CurveState &p1,
         double tolerance,
         int max_iterations,
         double max_angle_variation,
         double max_angle_divergence) {
        return build_G2_3clothoids(
            p0,
            p1,
            G2ThreeClothoidOptions{ tolerance, max_iterations, max_angle_variation, max_angle_divergence });
      },
      py::arg("p0"),
      py::arg("p1"),
      py::arg("tolerance")            = G2ThreeClothoidOptions{}.tolerance,
      py::arg("max_iterations")       = G2ThreeClothoidOptions{}.max_iterations,
      py::arg("max_angle_variation")  = G2ThreeClothoidOptions{}.max_angle_variation,
      py::arg("max_angle_divergence") = G2ThreeClothoidOptions{}.max_angle_divergence);
  m.def(
      "build_G2_3clothoids_fixed_length",
      [](double length0,
         const CurveState &p0,
         double length1,
         const CurveState &p1,
         double tolerance,
         int max_iterations) {
        G2ThreeClothoidOptions opt;
        opt.tolerance      = tolerance;
        opt.max_iterations = max_iterations;
        return build_G2_3clothoids_fixed_length(length0, p0, length1, p1, opt);
      },
      py::arg("length0"),
      py::arg("p0"),
      py::arg("length1"),
      py::arg("p1"),
      py::arg("tolerance")      = G2ThreeClothoidOptions{}.tolerance,
      py::arg("max_iterations") = G2ThreeClothoidOptions{}.max_iterations);

  // -- Splines --------------------------------------------------------------------------------------------------------
  py::class_<SplineOptions>(m, "SplineOptions")
      .def(py::init<>())
      .def_readwrite("tolerance", &SplineOptions::tolerance)
      .def_readwrite("max_iterations", &SplineOptions::max_iterations)
      .def_readwrite("min_damping", &SplineOptions::min_damping)
      .def_readwrite("gradient_tolerance", &SplineOptions::gradient_tolerance)
      .def_readwrite("max_optimizer_iterations", &SplineOptions::max_optimizer_iterations);
  py::class_<SplineAngles>(m, "SplineAngles")
      .def_readonly("status", &SplineAngles::status)
      .def_readonly("iterations", &SplineAngles::iterations)
      .def_readonly("theta", &SplineAngles::theta)
      .def_property_readonly("ok", [](const SplineAngles &a) {
        return a.status == Status::ok;
      });

  // Run one of the spline solvers with a workspace allocated here; a guess (one angle per point) is a warm start.
  auto spline = [](const Points &x, const Points &y, const std::optional<Points> &guess, auto &&solve) {
    check_sizes(x, y);
    SplineAngles r;
    r.theta.resize(x.size());
    if (guess) {
      if (guess->size() != x.size()) {
        throw std::invalid_argument("the guess must have one angle per point");
      }
      r.theta = *guess;
    }
    std::vector<double> ws(spline_workspace_size(x.size()));
    const SplineResult res = solve(std::span<double>(r.theta), ws);
    r.status               = res.status;
    r.iterations           = res.iterations;
    return r;
  };

  m.def(
      "guess_spline_angles",
      [](const Points &x, const Points &y) {
        check_sizes(x, y);
        if (x.size() < 2) {
          throw std::invalid_argument("at least two points are needed");
        }
        Points theta(x.size());
        guess_spline_angles(x, y, theta);
        return theta;
      },
      py::arg("x"),
      py::arg("y"));
  m.def(
      "spline_angles_G2",
      [spline](const Points &x,
               const Points &y,
               double theta_init,
               double theta_end,
               const SplineOptions &opt,
               const std::optional<Points> &guess) {
        return spline(x, y, guess, [&](std::span<double> th, std::span<double> ws) {
          return spline_angles_G2(x, y, theta_init, theta_end, th, ws, warm(opt, guess));
        });
      },
      py::arg("x"),
      py::arg("y"),
      py::arg("theta_init"),
      py::arg("theta_end"),
      py::arg("options") = SplineOptions{},
      py::arg("guess")   = py::none());
  m.def(
      "spline_angles_G2_cyclic",
      [spline](const Points &x, const Points &y, const SplineOptions &opt, const std::optional<Points> &guess) {
        return spline(x, y, guess, [&](std::span<double> th, std::span<double> ws) {
          return spline_angles_G2_cyclic(x, y, th, ws, warm(opt, guess));
        });
      },
      py::arg("x"),
      py::arg("y"),
      py::arg("options") = SplineOptions{},
      py::arg("guess")   = py::none());
  m.def(
      "spline_angles_G2_optimal",
      [spline](const Points &x,
               const Points &y,
               SplineTarget target,
               const SplineOptions &opt,
               const std::optional<Points> &guess) {
        return spline(x, y, guess, [&](std::span<double> th, std::span<double> ws) {
          return spline_angles_G2_optimal(x, y, target, th, ws, warm(opt, guess));
        });
      },
      py::arg("x"),
      py::arg("y"),
      py::arg("target"),
      py::arg("options") = SplineOptions{},
      py::arg("guess")   = py::none());

  py::class_<SegmentGradient>(m, "SegmentGradient")
      .def(py::init([](double d_length, double d_kappa0, double d_dkappa, double d_kappa1) {
             return SegmentGradient{ d_length, d_kappa0, d_dkappa, d_kappa1 };
           }),
           py::arg("d_length") = 0.0,
           py::arg("d_kappa0") = 0.0,
           py::arg("d_dkappa") = 0.0,
           py::arg("d_kappa1") = 0.0)
      .def_readwrite("d_length", &SegmentGradient::d_length)
      .def_readwrite("d_kappa0", &SegmentGradient::d_kappa0)
      .def_readwrite("d_dkappa", &SegmentGradient::d_dkappa)
      .def_readwrite("d_kappa1", &SegmentGradient::d_kappa1);
  py::class_<SplineAdjoint>(m, "SplineAdjoint")
      .def_readonly("status", &SplineAdjoint::status)
      .def_readonly("d_x", &SplineAdjoint::d_x)
      .def_readonly("d_y", &SplineAdjoint::d_y)
      .def_readonly("d_theta_init", &SplineAdjoint::d_theta_init)
      .def_readonly("d_theta_end", &SplineAdjoint::d_theta_end)
      .def_property_readonly("ok", [](const SplineAdjoint &a) {
        return a.status == Status::ok;
      });
  // Run one of the spline adjoints with the outputs and a workspace allocated here.
  auto adjoint = [](const Points &x, auto &&solve) {
    SplineAdjoint r;
    r.d_x.resize(x.size());
    r.d_y.resize(x.size());
    std::vector<double> ws(spline_workspace_size(x.size()));
    const SplineAdjointResult res = solve(r.d_x, r.d_y, ws);
    r.status                      = res.status;
    r.d_theta_init                = res.d_theta_init;
    r.d_theta_end                 = res.d_theta_end;
    return r;
  };
  m.def(
      "spline_adjoint_G2",
      [adjoint](const Points &x,
                const Points &y,
                const Points &theta,
                const std::vector<SegmentGradient> &gradient,
                const SplineOptions &opt) {
        check_sizes(x, y);
        return adjoint(x, [&](std::span<double> dx, std::span<double> dy, std::span<double> ws) {
          return spline_adjoint_G2(x, y, theta, gradient, dx, dy, ws, opt);
        });
      },
      py::arg("x"),
      py::arg("y"),
      py::arg("theta"),
      py::arg("gradient"),
      py::arg("options") = SplineOptions{});
  m.def(
      "spline_adjoint_G2_cyclic",
      [adjoint](const Points &x,
                const Points &y,
                const Points &theta,
                const std::vector<SegmentGradient> &gradient,
                const SplineOptions &opt) {
        check_sizes(x, y);
        return adjoint(x, [&](std::span<double> dx, std::span<double> dy, std::span<double> ws) {
          return spline_adjoint_G2_cyclic(x, y, theta, gradient, dx, dy, ws, opt);
        });
      },
      py::arg("x"),
      py::arg("y"),
      py::arg("theta"),
      py::arg("gradient"),
      py::arg("options") = SplineOptions{});

  // -- ClothoidList ---------------------------------------------------------------------------------------------------
  py::class_<LoadResult>(m, "LoadResult")
      .def_readonly("status", &LoadResult::status)
      .def_readonly("line", &LoadResult::line)
      .def_property_readonly("ok", &LoadResult::ok);

  py::class_<JointGap>(m, "JointGap")
      .def_readonly("x", &JointGap::x)
      .def_readonly("y", &JointGap::y)
      .def_readonly("theta", &JointGap::theta)
      .def_readonly("kappa", &JointGap::kappa)
      .def("__repr__", [](const JointGap &g) {
        std::ostringstream os;
        os << "JointGap(x=" << g.x << ", y=" << g.y << ", theta=" << g.theta << ", kappa=" << g.kappa << ")";
        return os.str();
      });

  py::class_<CollisionHint>(m,
                            "CollisionHint",
                            "Where the last collision check of two lists found a collision: pass the same hint to the "
                            "checks repeated on lists that move or change little, which solve that pair of segments "
                            "first. None (-1) for no segment.")
      .def(py::init<>())
      .def_property(
          "segment1",
          [](const CollisionHint &h) -> py::object {
            return h.segment1 == CollisionHint::none ? py::none() : py::cast(h.segment1);
          },
          [](CollisionHint &h, std::optional<std::size_t> v) {
            h.segment1 = v.value_or(CollisionHint::none);
          },
          "Segment of the list checked, or None.")
      .def_property(
          "segment2",
          [](const CollisionHint &h) -> py::object {
            return h.segment2 == CollisionHint::none ? py::none() : py::cast(h.segment2);
          },
          [](CollisionHint &h, std::optional<std::size_t> v) {
            h.segment2 = v.value_or(CollisionHint::none);
          },
          "Segment of the other list (0 for an arc), or None.")
      .def("__repr__", [](const CollisionHint &h) {
        std::ostringstream os;
        auto put = [&](std::size_t k) {
          if (k == CollisionHint::none) {
            os << "None";
          } else {
            os << k;
          }
        };
        os << "CollisionHint(segment1=";
        put(h.segment1);
        os << ", segment2=";
        put(h.segment2);
        os << ")";
        return os.str();
      });

  py::class_<ClothoidList>(m, "ClothoidList")
      .def(py::init<>())
      .def("clear", &ClothoidList::clear)
      .def(
          "save",
          [](const ClothoidList &L, const std::filesystem::path &path) {
            return write_file<[](std::ostream &o, const ClothoidList &l) {
              return save(o, l);
            }>(L, path);
          },
          py::arg("path"),
          "Writes the list in the format of the original library (two lines x y theta kappa per segment).")
      .def(
          "load",
          [](ClothoidList &L, const std::filesystem::path &path, double tolerance) {
            return read_file(L, path, [&](std::istream &in, ClothoidList &l) {
              return load(in, l, LoadOptions{ tolerance });
            });
          },
          py::arg("path"),
          py::arg("tolerance") = LoadOptions{}.tolerance,
          "Reads a list written by save() or by the original library; on error the list is left empty.")
      .def(
          "export_table",
          [](const ClothoidList &L, const std::filesystem::path &path) {
            return write_file<[](std::ostream &o, const ClothoidList &l) {
              return export_table(o, l);
            }>(L, path);
          },
          py::arg("path"),
          "Writes the parameters x y theta0 kappa0 dkappa L of each segment, one per line.")
      .def(
          "import_table",
          [](ClothoidList &L, const std::filesystem::path &path) {
            return read_file(L, path, [](std::istream &in, ClothoidList &l) {
              return import_table(in, l);
            });
          },
          py::arg("path"),
          "Reads a table written by export_table(); on error the list is left empty.")
      .def(
          "push_back",
          [](ClothoidList &L, const ClothoidCurve &c) {
            return L.push_back(c);
          },
          py::arg("curve"))
      .def(
          "push_back",
          [](ClothoidList &L, double kappa0, double dkappa, double length) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return L.push_back(kappa0, dkappa, length);
          },
          py::arg("kappa0"),
          py::arg("dkappa"),
          py::arg("length"))
      .def(
          "push_back",
          [](ClothoidList &L, const ClothoidList &other) {
            return L.push_back(other);
          },
          py::arg("other"),
          "Appends the segments of another list (or of this one).")
      .def(
          "push_back",
          [](ClothoidList &L, const G2Solution<2> &s) {
            return L.push_back(s);
          },
          py::arg("solution"))
      .def(
          "push_back",
          [](ClothoidList &L, const G2Solution<3> &s) {
            return L.push_back(s);
          },
          py::arg("solution"))
      .def(
          "push_back",
          [](ClothoidList &L, const BiarcResult &b) {
            return L.push_back(b);
          },
          py::arg("biarc"))
      .def(
          "push_back",
          [](ClothoidList &L, const DubinsResult &p) {
            return L.push_back(p);
          },
          py::arg("path"))
      .def(
          "push_back",
          [](ClothoidList &L, const Dubins3pResult &p) {
            return L.push_back(p);
          },
          py::arg("path"))
      .def(
          "push_back",
          [](ClothoidList &L, const ReedsSheppResult &p) {
            return L.push_back(p);
          },
          py::arg("path"))
      .def(
          "push_back_G1",
          [](ClothoidList &L, const Pose &p1) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return L.push_back_G1(p1);
          },
          py::arg("p1"))
      .def(
          "push_back_G1",
          [](ClothoidList &L, const Pose &p0, const Pose &p1) {
            return L.push_back_G1(p0, p1);
          },
          py::arg("p0"),
          py::arg("p1"))
      .def(
          "push_back_segment",
          [](ClothoidList &L, const Point &p1) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return L.push_back_segment(vec(p1));
          },
          py::arg("p1"),
          "Appends the segment from the end of the list to the point p1.")
      .def(
          "push_back_biarc",
          [](ClothoidList &L, const Pose &p1) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return L.push_back_biarc(p1);
          },
          py::arg("p1"))
      .def(
          "push_back_biarc",
          [](ClothoidList &L, const Pose &p0, const Pose &p1) {
            return L.push_back_biarc(p0, p1);
          },
          py::arg("p0"),
          py::arg("p1"))
      .def(
          "build_from_curvature",
          [](ClothoidList &L, const Pose &start, const Points &s, const Points &kappa) {
            return L.build_from_curvature(start, s, kappa);
          },
          py::arg("start"),
          py::arg("s"),
          py::arg("kappa"),
          "List from the pose start, with the curvature linear between the breakpoints s, kappa[k] at s[k].")
      .def(
          "build_from_nodes",
          [](ClothoidList &L,
             const Points &x,
             const Points &y,
             const Points &s,
             const Points &theta,
             const Points &kappa) {
            return L.build_from_nodes(x, y, s, theta, kappa);
          },
          py::arg("x"),
          py::arg("y"),
          py::arg("s"),
          py::arg("theta"),
          py::arg("kappa"),
          "List from the states at its breakpoints, one segment from each breakpoint to the next.")
      .def(
          "build_G1",
          [](ClothoidList &L, const Points &x, const Points &y) {
            check_sizes(x, y);
            return L.build_G1(x, y);
          },
          py::arg("x"),
          py::arg("y"))
      .def(
          "build_G1",
          [](ClothoidList &L, const Points &x, const Points &y, const Points &theta) {
            check_sizes(x, y);
            return L.build_G1(x, y, theta);
          },
          py::arg("x"),
          py::arg("y"),
          py::arg("theta"))
      .def(
          "build_polyline",
          [](ClothoidList &L, const Points &x, const Points &y) {
            check_sizes(x, y);
            return L.build_polyline(x, y);
          },
          py::arg("x"),
          py::arg("y"),
          "The polyline through the points: n - 1 segments.")
      .def(
          "build_polyline",
          [](ClothoidList &L, const ClothoidList &other, double tolerance) {
            return L.build_polyline(other, tolerance);
          },
          py::arg("other"),
          py::arg("tolerance"),
          "A polyline with vertices on another list, within tolerance of it.")
      .def(
          "build_polyline",
          [](ClothoidList &L, const ClothoidCurve &curve, double tolerance) {
            return L.build_polyline(curve, tolerance);
          },
          py::arg("curve"),
          py::arg("tolerance"),
          "A polyline with vertices on a curve, within tolerance of it.")
      .def(
          "build_biarc_G1",
          [](ClothoidList &L, const Points &x, const Points &y) {
            check_sizes(x, y);
            return L.build_biarc_G1(x, y);
          },
          py::arg("x"),
          py::arg("y"),
          "Biarcs through the points, with the angles of guess_spline_angles: 2 (n - 1) circle arcs.")
      .def(
          "build_biarc_G1",
          [](ClothoidList &L, const Points &x, const Points &y, const Points &theta) {
            check_sizes(x, y);
            return L.build_biarc_G1(x, y, theta);
          },
          py::arg("x"),
          py::arg("y"),
          py::arg("theta"),
          "Biarcs through the points with the given angles: 2 (n - 1) circle arcs.")
      .def(
          "build_dubins_route",
          [](ClothoidList &L,
             const Points &x,
             const Points &y,
             double theta_init,
             double theta_end,
             double k_max,
             Dubins3pMethod method) {
            check_sizes(x, y);
            Dubins3pOptions options;
            options.method = method;
            return L.build_dubins_route(x, y, theta_init, theta_end, k_max, options);
          },
          py::arg("x"),
          py::arg("y"),
          py::arg("theta_init"),
          py::arg("theta_end"),
          py::arg("k_max"),
          py::arg("method") = Dubins3pOptions{}.method,
          "Dubins paths through the points, the angles at the inner points found by a greedy search: 3 (n - 1) "
          "segments.")
      .def(
          "build_G2",
          [](ClothoidList &L,
             const Points &x,
             const Points &y,
             double theta_init,
             double theta_end,
             const SplineOptions &opt) {
            check_sizes(x, y);
            return L.build_G2(x, y, theta_init, theta_end, opt);
          },
          py::arg("x"),
          py::arg("y"),
          py::arg("theta_init"),
          py::arg("theta_end"),
          py::arg("options") = SplineOptions{})
      .def(
          "build_G2",
          [](ClothoidList &L,
             const Points &x,
             const Points &y,
             const EndCondition &begin,
             const EndCondition &end,
             const SplineOptions &opt) {
            check_sizes(x, y);
            return L.build_G2(x, y, begin, end, opt);
          },
          py::arg("x"),
          py::arg("y"),
          py::arg("begin"),
          py::arg("end"),
          py::arg("options") = SplineOptions{},
          "G2 spline with the angle and the curvature at both ends, EndCondition or (theta, kappa): n + 3 segments.")
      .def(
          "build_G2_cyclic",
          [](ClothoidList &L, const Points &x, const Points &y, const SplineOptions &opt) {
            check_sizes(x, y);
            return L.build_G2_cyclic(x, y, opt);
          },
          py::arg("x"),
          py::arg("y"),
          py::arg("options") = SplineOptions{})
      .def(
          "build_G2_optimal",
          [](ClothoidList &L, const Points &x, const Points &y, SplineTarget target, const SplineOptions &opt) {
            check_sizes(x, y);
            return L.build_G2_optimal(x, y, target, opt);
          },
          py::arg("x"),
          py::arg("y"),
          py::arg("target"),
          py::arg("options") = SplineOptions{})
      .def_property_readonly("num_segments", &ClothoidList::num_segments)
      .def_property_readonly("length", py::overload_cast<>(&ClothoidList::length, py::const_))
      .def_property_readonly("is_closed", &ClothoidList::is_closed)
      .def("make_closed", &ClothoidList::make_closed)
      .def("make_open", &ClothoidList::make_open)
      .def(
          "segment",
          [](const ClothoidList &L, std::size_t i) {
            if (i >= L.num_segments()) {
              throw py::index_error("segment index out of range");
            }
            return L.segment(i);
          },
          py::arg("i"))
      .def_property_readonly("segments",
                             [](const ClothoidList &L) {
                               return std::vector<ClothoidCurve>(L.segments().begin(), L.segments().end());
                             })
      .def_property_readonly("abscissae",
                             [](const ClothoidList &L) {
                               return Points(L.abscissae().begin(), L.abscissae().end());
                             })
      .def("__len__", &ClothoidList::num_segments)
      .def("__getitem__",
           [](const ClothoidList &L, std::size_t i) {
             if (i >= L.num_segments()) {
               throw py::index_error("segment index out of range");
             }
             return L.segment(i);
           })
      .def(
          "find_segment",
          [](const ClothoidList &L, double s) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return L.find_segment(s);
          },
          py::arg("s"))
      .def(
          "locate",
          [](const ClothoidList &L, double s) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            const SegmentLocation l = L.locate(s);
            return std::make_tuple(l.index, l.s);
          },
          py::arg("s"))
      .def(
          "eval",
          [](const ClothoidList &L, double s) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return tuple(L.eval(s));
          },
          py::arg("s"))
      .def(
          "eval",
          [](const ClothoidList &L, const Points &s) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            std::size_t hint = 0;  // fast for sorted abscissae
            return sample(s, [&](double t) {
              const SegmentLocation l = L.locate(t, hint);
              hint                    = l.index;
              return L.segment(l.index).eval(l.s);
            });
          },
          py::arg("s"))
      .def(
          "eval",
          [](const ClothoidList &L, double s, double offset) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return tuple(L.eval(s, offset));
          },
          py::arg("s"),
          py::arg("offset"))
      .def(
          "eval",
          [](const ClothoidList &L, const Points &s, double offset) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return sample(s, [&](double t) {
              return L.eval(t, offset);
            });
          },
          py::arg("s"),
          py::arg("offset"))
      .def(
          "eval_SAE",
          [](const ClothoidList &L, double s, double offset) {
            return tuple(nonempty(L).eval_SAE(s, offset));
          },
          py::arg("s"),
          py::arg("offset"))
      .def(
          "eval_SAE",
          [](const ClothoidList &L, const Points &s, double offset) {
            return sample(s, [&](double t) {
              return nonempty(L).eval_SAE(t, offset);
            });
          },
          py::arg("s"),
          py::arg("offset"))
      .def(
          "closest_point",
          [](const ClothoidList &L, double qx, double qy, double offset) {
            return nonempty(L).closest_point(qx, qy, offset);
          },
          py::arg("qx"),
          py::arg("qy"),
          py::arg("offset") = 0.0)
      .def(
          "closest_point_SAE",
          [](const ClothoidList &L, double qx, double qy, double offset) {
            return nonempty(L).closest_point_SAE(qx, qy, offset);
          },
          py::arg("qx"),
          py::arg("qy"),
          py::arg("offset") = 0.0)
      .def(
          "intersect",
          [](const ClothoidList &L, const ClothoidList &other, double offset, double other_offset) {
            return all_intersections([&](std::span<Intersection> out) {
              return L.intersect(other, out, offset, other_offset);
            });
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0,
          "Intersections with another list or an arc (a list of Intersection, sorted by s1), the offsets positive on "
          "the left.")
      .def(
          "intersect",
          [](const ClothoidList &L, const ClothoidCurve &other, double offset, double other_offset) {
            return all_intersections([&](std::span<Intersection> out) {
              return L.intersect(other, out, offset, other_offset);
            });
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0)
      .def(
          "intersect_SAE",
          [](const ClothoidList &L, const ClothoidList &other, double offset, double other_offset) {
            return all_intersections([&](std::span<Intersection> out) {
              return L.intersect_SAE(other, out, offset, other_offset);
            });
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0)
      .def(
          "intersect_SAE",
          [](const ClothoidList &L, const ClothoidCurve &other, double offset, double other_offset) {
            return all_intersections([&](std::span<Intersection> out) {
              return L.intersect_SAE(other, out, offset, other_offset);
            });
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0)
      .def(
          "collision",
          [](const ClothoidList &L,
             const ClothoidList &other,
             double offset,
             double other_offset,
             CollisionHint *hint) {
            return hint != nullptr ? L.collision(other, *hint, offset, other_offset)
                                   : L.collision(other, offset, other_offset);
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0,
          py::arg("hint")         = nullptr)
      .def(
          "collision",
          [](const ClothoidList &L,
             const ClothoidCurve &other,
             double offset,
             double other_offset,
             CollisionHint *hint) {
            return hint != nullptr ? L.collision(other, *hint, offset, other_offset)
                                   : L.collision(other, offset, other_offset);
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0,
          py::arg("hint")         = nullptr)
      .def(
          "collision_SAE",
          [](const ClothoidList &L,
             const ClothoidList &other,
             double offset,
             double other_offset,
             CollisionHint *hint) {
            return hint != nullptr ? L.collision_SAE(other, *hint, offset, other_offset)
                                   : L.collision_SAE(other, offset, other_offset);
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0,
          py::arg("hint")         = nullptr)
      .def(
          "collision_SAE",
          [](const ClothoidList &L,
             const ClothoidCurve &other,
             double offset,
             double other_offset,
             CollisionHint *hint) {
            return hint != nullptr ? L.collision_SAE(other, *hint, offset, other_offset)
                                   : L.collision_SAE(other, offset, other_offset);
          },
          py::arg("other"),
          py::arg("offset")       = 0.0,
          py::arg("other_offset") = 0.0,
          py::arg("hint")         = nullptr)
      .def(
          "closest_point_in_range",
          [](const ClothoidList &L, double qx, double qy, std::size_t first, std::size_t last, double offset) {
            check_segment_range(L, first, last);
            return L.closest_point_in_range(qx, qy, first, last, offset);
          },
          py::arg("qx"),
          py::arg("qy"),
          py::arg("first_segment"),
          py::arg("last_segment"),
          py::arg("offset") = 0.0)
      .def(
          "closest_point_in_range_SAE",
          [](const ClothoidList &L, double qx, double qy, std::size_t first, std::size_t last, double offset) {
            check_segment_range(L, first, last);
            return L.closest_point_in_range_SAE(qx, qy, first, last, offset);
          },
          py::arg("qx"),
          py::arg("qy"),
          py::arg("first_segment"),
          py::arg("last_segment"),
          py::arg("offset") = 0.0)
      .def(
          "closest_point_in_s_range",
          [](const ClothoidList &L, double qx, double qy, double s_begin, double s_end, double offset) {
            check_s_range(nonempty(L), s_begin, s_end);
            return L.closest_point_in_s_range(qx, qy, s_begin, s_end, offset);
          },
          py::arg("qx"),
          py::arg("qy"),
          py::arg("s_begin"),
          py::arg("s_end"),
          py::arg("offset") = 0.0)
      .def(
          "closest_point_in_s_range_SAE",
          [](const ClothoidList &L, double qx, double qy, double s_begin, double s_end, double offset) {
            check_s_range(nonempty(L), s_begin, s_end);
            return L.closest_point_in_s_range_SAE(qx, qy, s_begin, s_end, offset);
          },
          py::arg("qx"),
          py::arg("qy"),
          py::arg("s_begin"),
          py::arg("s_end"),
          py::arg("offset") = 0.0)
      .def_property_readonly("has_index", &ClothoidList::has_index)
      .def("bounding_box", py::overload_cast<>(&ClothoidList::bounding_box, py::const_))
      .def("bounding_box", py::overload_cast<double>(&ClothoidList::bounding_box, py::const_), py::arg("offset"))
      .def("bounding_box_SAE", &ClothoidList::bounding_box_SAE, py::arg("offset"))
      .def("offset_length", py::overload_cast<double>(&ClothoidList::length, py::const_), py::arg("offset"))
      .def("length_SAE", &ClothoidList::length_SAE, py::arg("offset"))
      .def(
          "state",
          [](const ClothoidList &L, double s, double offset) {
            return nonempty(L).state(s, offset);
          },
          py::arg("s"),
          py::arg("offset"))
      .def(
          "state_SAE",
          [](const ClothoidList &L, double s, double offset) {
            return nonempty(L).state_SAE(s, offset);
          },
          py::arg("s"),
          py::arg("offset"))
      .def(
          "sample",
          [](const ClothoidList &L, double max_angle, double max_length, double offset) {
            nonempty(L);
            return all_samples([&](std::span<double> out) {
              return L.sample(max_angle, max_length, out, offset);
            });
          },
          py::arg("max_angle"),
          py::arg("max_length"),
          py::arg("offset") = 0.0,
          "Abscissae for drawing the list, or its offset curve, as a polyline, see ClothoidCurve.sample; the "
          "breakpoints are among them.")
      .def(
          "sample_SAE",
          [](const ClothoidList &L, double max_angle, double max_length, double offset) {
            nonempty(L);
            return all_samples([&](std::span<double> out) {
              return L.sample_SAE(max_angle, max_length, out, offset);
            });
          },
          py::arg("max_angle"),
          py::arg("max_length"),
          py::arg("offset") = 0.0)
      .def(
          "joint_gap",
          [](const ClothoidList &L, std::size_t i) {
            if (i >= L.num_segments()) {
              throw py::index_error("segment index out of range");
            }
            return L.joint_gap(i);
          },
          py::arg("i"),
          "Jumps of position, angle and curvature from the end of segment i to the start of the next one (of the "
          "first one after the last).")
      .def(
          "closing_gap",
          [](const ClothoidList &L) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return L.closing_gap();
          },
          "Jumps from the end of the list to its start.")
      .def("max_joint_gap",
           &ClothoidList::max_joint_gap,
           "The largest absolute jump of each kind at the joints (and where a closed list closes).")
      .def(
          "wrap",
          [](const ClothoidList &L, double s) {
            return nonempty(L).wrap(s);
          },
          py::arg("s"))
      .def(
          "theta",
          [](const ClothoidList &L, double s) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return L.theta(s);
          },
          py::arg("s"))
      .def(
          "kappa",
          [](const ClothoidList &L, double s) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return L.kappa(s);
          },
          py::arg("s"))
      .def(
          "state",
          [](const ClothoidList &L, double s) {
            if (L.empty()) {
              throw std::invalid_argument("empty list");
            }
            return L.state(s);
          },
          py::arg("s"))
      .def("state_begin",
           [](const ClothoidList &L) {
             if (L.empty()) {
               throw std::invalid_argument("empty list");
             }
             return L.state_begin();
           })
      .def("state_end",
           [](const ClothoidList &L) {
             if (L.empty()) {
               throw std::invalid_argument("empty list");
             }
             return L.state_end();
           })
      .def("translate", &ClothoidList::translate, py::arg("dx"), py::arg("dy"))
      .def("rotate", &ClothoidList::rotate, py::arg("angle"), py::arg("cx"), py::arg("cy"))
      .def("scale", &ClothoidList::scale, py::arg("factor"))
      .def("reverse", &ClothoidList::reverse)
      .def("change_origin", &ClothoidList::change_origin, py::arg("x0"), py::arg("y0"))
      .def(
          "trim",
          [](ClothoidList &L, double s_begin, double s_end) {
            return L.trim(s_begin, s_end);
          },
          py::arg("s_begin"),
          py::arg("s_end"),
          "Keeps the part of the list between two abscissae; on a closed list the part goes forward from s_begin, "
          "across the closing point.")
      .def(
          "trim",
          [](const ClothoidList &L, double s_begin, double s_end, ClothoidList &out) {
            return L.trim(s_begin, s_end, out);
          },
          py::arg("s_begin"),
          py::arg("s_end"),
          py::arg("out"),
          "Writes the part of the list between two abscissae into out.")
      .def("__copy__",
           [](const ClothoidList &L) {
             return L;
           })
      .def("__deepcopy__",
           [](const ClothoidList &L, py::dict) {
             return L;
           })
      .def("__repr__", [](const ClothoidList &L) {
        std::ostringstream os;
        os << "ClothoidList(num_segments=" << L.num_segments() << ", length=" << L.length()
           << (L.is_closed() ? ", closed" : "") << ")";
        return os.str();
      });
}
