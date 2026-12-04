// Runs the MEX files on an emulation of the C MEX API: each one is compiled with mexFunction renamed to its own name.

#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <memory>
#include <string>
#include <vector>

#include "mex.h"

extern "C" {
void ClothoidCurveMexWrapper(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);
void ClothoidListMexWrapper(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);
void FresnelCS(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);
}

// -- Emulation --------------------------------------------------------------------------------------------------------

struct mxArray {
  mxClassID id{ mxDOUBLE_CLASS };
  std::size_t m{ 0 };
  std::size_t n{ 0 };
  std::vector<double> data;        // double and logical scalars
  std::vector<std::uint64_t> u64;  // uint64
  std::vector<char> logicals;      // logical matrices, as mxLogical (a bool)
  std::string text;                // char
};

namespace {

  // The error raised by mexErrMsgIdAndTxt.
  struct MexError {
    std::string id;
    std::string message;
  };

  int lock_count = 0;

  mxArray *new_array(mxClassID id, std::size_t m, std::size_t n) {
    auto *a = new mxArray;
    a->id   = id;
    a->m    = m;
    a->n    = n;
    if (id == mxUINT64_CLASS) {
      a->u64.assign(m * n, 0);
    } else {
      a->data.assign(m * n, 0.0);
    }
    return a;
  }

}  // namespace

extern "C" {

void mexErrMsgIdAndTxt(const char *id, const char *fmt, ...) {
  char buf[1024];
  va_list args;
  va_start(args, fmt);
  std::vsnprintf(buf, sizeof(buf), fmt, args);
  va_end(args);
  throw MexError{ id, buf };
}
void mexLock(void) {
  ++lock_count;
}
void mexUnlock(void) {
  --lock_count;
}
void *mxMalloc(mwSize n) {
  return std::malloc(n);
}
void mxFree(void *p) {
  std::free(p);
}
int mxGetString(const mxArray *a, char *buf, mwSize buflen) {
  std::snprintf(buf, buflen, "%s", a->text.c_str());
  return a->id == mxCHAR_CLASS && a->text.size() < buflen ? 0 : 1;
}
mxClassID mxGetClassID(const mxArray *a) {
  return a->id;
}
bool mxIsChar(const mxArray *a) {
  return a->id == mxCHAR_CLASS;
}
bool mxIsDouble(const mxArray *a) {
  return a->id == mxDOUBLE_CLASS;
}
bool mxIsLogical(const mxArray *a) {
  return a->id == mxLOGICAL_CLASS;
}
bool mxIsNumeric(const mxArray *a) {
  return a->id == mxDOUBLE_CLASS || a->id == mxUINT64_CLASS;
}
bool mxIsComplex(const mxArray *) {
  return false;
}
bool mxIsSparse(const mxArray *) {
  return false;
}
std::size_t mxGetNumberOfElements(const mxArray *a) {
  return a->m * a->n;
}
std::size_t mxGetM(const mxArray *a) {
  return a->m;
}
std::size_t mxGetN(const mxArray *a) {
  return a->n;
}
double mxGetScalar(const mxArray *a) {
  return a->id == mxUINT64_CLASS ? static_cast<double>(a->u64.at(0)) : a->data.at(0);
}
void *mxGetData(const mxArray *a) {
  auto *b = const_cast<mxArray *>(a);
  if (b->id == mxUINT64_CLASS) {
    return b->u64.empty() ? nullptr : b->u64.data();
  }
  return b->data.empty() ? nullptr : b->data.data();
}
mxArray *mxCreateDoubleScalar(double v) {
  mxArray *a = new_array(mxDOUBLE_CLASS, 1, 1);
  a->data[0] = v;
  return a;
}
mxArray *mxCreateDoubleMatrix(mwSize m, mwSize n, mxComplexity) {
  return new_array(mxDOUBLE_CLASS, m, n);
}
mxArray *mxCreateLogicalScalar(mxLogical v) {
  mxArray *a = new_array(mxLOGICAL_CLASS, 1, 1);
  a->data[0] = v ? 1 : 0;
  return a;
}
mxArray *mxCreateLogicalMatrix(mwSize m, mwSize n) {
  mxArray *a = new_array(mxLOGICAL_CLASS, m, n);
  a->logicals.assign(m * n, 0);
  return a;
}
mxLogical *mxGetLogicals(const mxArray *a) {
  static_assert(sizeof(mxLogical) == sizeof(char));
  return reinterpret_cast<mxLogical *>(const_cast<char *>(a->logicals.data()));
}
mxArray *mxCreateNumericMatrix(mwSize m, mwSize n, mxClassID id, mxComplexity) {
  return new_array(id, m, n);
}
}

// -- Test helpers -----------------------------------------------------------------------------------------------------

namespace {

  using Array   = std::unique_ptr<mxArray>;
  using Gateway = void (*)(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);

  int failures = 0;

  void check(bool ok, const char *what) {
    if (!ok) {
      std::printf("FAILED: %s\n", what);
      ++failures;
    }
  }

  bool near(double a, double b, double tol) {
    return std::abs(a - b) <= tol;
  }

  // An argument of a call: a number, a row vector, a char array or an existing array (e.g. a handle).
  class Arg {
   public:
    Arg(double v)
        : m_owned(mxCreateDoubleScalar(v)),
          m_array(m_owned.get()) {}
    Arg(int v)
        : Arg(static_cast<double>(v)) {}
    Arg(std::initializer_list<double> v)
        : m_owned(mxCreateDoubleMatrix(1, v.size(), mxREAL)),
          m_array(m_owned.get()) {
      m_owned->data.assign(v);
    }
    Arg(const char *s)
        : m_owned(new_array(mxCHAR_CLASS, 1, std::strlen(s))),
          m_array(m_owned.get()) {
      m_owned->text = s;
    }
    Arg(const Array &a)
        : m_array(a.get()) {}

    [[nodiscard]] const mxArray *get() const {
      return m_array;
    }

   private:
    Array m_owned;
    const mxArray *m_array;
  };

  // Outputs of a call, or the identifier of the error it raised.
  struct Result {
    std::vector<Array> out;
    std::string error;

    [[nodiscard]] bool ok() const {
      return error.empty();
    }
    [[nodiscard]] double at(std::size_t i, std::size_t k = 0) const {
      return out.at(i)->data.at(k);
    }
  };

  Result call(Gateway gateway, int nlhs, std::initializer_list<Arg> args) {
    std::vector<const mxArray *> in;
    for (const Arg &a : args) {
      in.push_back(a.get());
    }
    std::vector<mxArray *> out(static_cast<std::size_t>(nlhs > 0 ? nlhs : 1), nullptr);
    Result r;
    try {
      gateway(nlhs, out.data(), static_cast<int>(in.size()), in.data());
    } catch (const MexError &e) {
      r.error = e.id;
    }
    for (mxArray *o : out) {
      r.out.emplace_back(o);
    }
    if (!r.ok()) {
      r.out.clear();
    }
    return r;
  }

  // The handle created by a 'new' command.
  Array take_handle(Result r) {
    check(r.ok() && r.out[0]->id == mxUINT64_CLASS, "new returns a uint64 handle");
    return std::move(r.out.at(0));
  }

  // -- Tests ----------------------------------------------------------------------------------------------------------

  void test_curve() {
    const Gateway C = ClothoidCurveMexWrapper;
    Array a         = take_handle(call(C, 1, { "new", 1.0, 2.0, 0.3, 0.1, 0.05, 4.0 }));
    Result p        = call(C, 1, { "get_pars", a });
    check(p.ok() && p.out[0]->m == 1 && p.out[0]->n == 6 && p.at(0, 4) == 0.05, "get_pars as a row");
    Result L = call(C, 1, { "length", a });
    check(L.ok() && L.at(0) == 4.0, "length");

    // G1 fit, then the end point
    Result g = call(C, 1, { "build_G1", a, 0.0, 0.0, 0.0, 1.0, 1.0, std::acos(-1.0) / 2 });
    check(g.ok() && g.at(0) > 0, "build_G1 returns the iterations");
    L        = call(C, 1, { "length", a });
    Result e = call(C, 2, { "eval", a, { 0.0, L.at(0) } });
    check(e.ok() && e.out[0]->n == 2 && near(e.at(0, 1), 1, 1e-10) && near(e.at(1, 1), 1, 1e-10), "eval");
    Result xy = call(C, 1, { "eval", a, { 0.0, L.at(0) } });
    check(xy.ok() && xy.out[0]->m == 2 && xy.out[0]->n == 2 && near(xy.at(0, 3), 1, 1e-10), "eval to one output");
    Result ev = call(C, 4, { "evaluate", a, L.at(0), { 0.0, 0.5 } });
    check(ev.ok() && ev.out[0]->n == 2 && near(ev.at(0, 1), 1 - 0.5, 1e-10) && near(ev.at(2, 0), ev.at(2, 1), 0),
          "evaluate with offsets");
    check(call(C, 0, { "build_arc_3P", a, 1.0, 0.0, 0.0, 1.0, -1.0, 0.0 }).ok() &&
              near(call(C, 1, { "length", a }).at(0), std::acos(-1.0), 1e-14),
          "build_arc_3P");
    check(call(C, 0, { "build_arc_G1", a, 0.0, 0.0, 0.0, -1.0, 0.0 }).error == "clothoids:invalid_input",
          "build_arc_G1 to a point behind is an error");
    check(call(C, 0, { "build_segment", a, 0.0, 0.0, 3.0, 4.0 }).ok() && call(C, 1, { "length", a }).at(0) == 5,
          "build_segment");
    check(call(C, 1, { "build_G1", a, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0 }).error == "clothoids:invalid_input",
          "G1 between coincident points is an error");
    Result dd = call(C, 3, { "build_G1_DD", a, 0.0, 0.0, 0.0, 1.0, 1.0, std::acos(-1.0) / 2 });
    check(dd.ok() && dd.out[1]->m == 4 && dd.out[1]->n == 2 && dd.out[2]->m == 4 && dd.out[2]->n == 3,
          "build_G1_DD returns the derivatives as 4 x 2 and 4 x 3 matrices");
    Result dp = call(C, 3, { "build_G1_D", a, 0.0, 0.0, 0.0, 1.0, 1.0, std::acos(-1.0) / 2 });
    check(dp.ok() && dp.out[1]->m == 4 && dp.out[1]->n == 2 && dp.out[2]->m == 4 && dp.out[2]->n == 4 &&
              dp.at(1, 0) == dd.at(1, 0) && dp.at(2, 0) == -dp.at(2, 8),
          "build_G1_D returns the angle and point derivatives as 4 x 2 and 4 x 4 matrices");

    // closest point on a segment
    Array line = take_handle(call(C, 1, { "new", 0.0, 0.0, 0.0, 0.0, 0.0, 4.0 }));
    Result cp  = call(C, 6, { "closest_point", line, { 2.0, -1.0 }, { 1.0, 0.0 } });
    check(cp.ok() && cp.out[0]->n == 2 && near(cp.at(0), 2, 1e-15) && near(cp.at(2), 2, 1e-15) &&
              near(cp.at(3), 1, 1e-15) && cp.at(4) == 1 && near(cp.at(5), 1, 1e-15),
          "closest_point");
    check(cp.ok() && cp.at(2, 1) == 0 && cp.at(4, 1) == -1 && near(cp.at(5, 1), 1, 1e-15),
          "closest_point at the start, not orthogonal");
    Result sae = call(C, 1, { "closest_point", line, 2.0, 1.0, 0.5, "SAE" });
    check(sae.ok() && sae.out[0]->m == 6 && near(sae.at(0, 1), -0.5, 1e-15) && near(sae.at(0, 3), -1.5, 1e-15),
          "closest_point SAE to one output");
    Result d = call(C, 1, { "distance", line, { 2.0, 5.0 }, { 1.0, 0.0 }, -0.5 });
    check(d.ok() && near(d.at(0, 0), 1.5, 1e-15) && near(d.at(0, 1), std::hypot(1.0, 0.5), 1e-15), "distance");
    check(call(C, 1, { "distance", line, 1.0, 1.0, 0.0, "XYZ" }).error == "clothoids:argument", "unknown convention");
    Result bb = call(C, 4, { "bounding_box", line });
    check(bb.ok() && bb.at(0) == 0 && bb.at(2) == 4 && bb.at(3) == 0, "bounding_box");
    check(call(C, 0, { "delete", line }).ok(), "delete the segment");

    // copies are independent objects
    Array b = take_handle(call(C, 1, { "copy", a }));
    check(call(C, 0, { "translate", b, 10.0, 0.0 }).ok(), "translate");
    check(call(C, 1, { "x_begin", a }).at(0) == 0 && call(C, 1, { "x_begin", b }).at(0) == 10, "copy");
    check(call(C, 0, { "scale", b, -1.0 }).error == "clothoids:invalid_input", "negative scale factor");

    // deleted handles
    check(call(C, 0, { "delete", a }).ok() && call(C, 0, { "delete", b }).ok(), "delete");
    check(call(C, 1, { "length", a }).error == "clothoids:argument", "deleted handle");
    check(call(C, 0, { "delete", a }).error == "clothoids:argument", "double delete");
    check(call(C, 1, { "length", 1.0 }).error == "clothoids:argument", "a double is not a handle");
  }

  void test_list() {
    const Gateway CL = ClothoidListMexWrapper;
    Array l          = take_handle(call(CL, 1, { "new" }));
    check(call(CL, 1, { "eval", l, 0.0 }).error == "clothoids:invalid_input", "eval of an empty list");
    check(call(CL, 0, { "build_G2", l, { 0, 1, 2, 3, 4 }, { 0, 1, 0.5, 2, 1 }, 0.3, -0.2 }).ok(), "build_G2");
    check(call(CL, 1, { "num_segments", l }).at(0) == 4, "num_segments");
    Result P = call(CL, 1, { "segments", l });
    check(P.ok() && P.out[0]->m == 4 && P.out[0]->n == 6 && P.at(0, 8) == 0.3, "segments");
    Result s = call(CL, 1, { "abscissae", l });
    check(s.ok() && s.out[0]->n == 5 && s.at(0, 0) == 0, "abscissae");
    Result e = call(CL, 2, { "eval", l, s.at(0, 4) });
    check(e.ok() && near(e.at(0), 4, 1e-9) && near(e.at(1), 1, 1e-9), "eval at the end");
    Result i = call(CL, 1, { "find_segment", l, { 0.0, s.at(0, 4) } });
    check(i.ok() && i.at(0, 0) == 1 && i.at(0, 1) == 4, "find_segment is 1-based");
    Result g = call(CL, 6, { "get", l, 2 });
    check(g.ok() && g.out.size() == 6 && g.at(0) == 1, "get");
    check(call(CL, 1, { "get", l, 5 }).error == "clothoids:argument", "get out of range");

    // builder failures and wrong arguments
    check(call(CL, 0, { "build_G2_optimal", l, { 0, 1, 2 }, { 0, 1, 0 }, "min_jerk2" }).ok(), "build_G2_optimal");
    check(call(CL, 0, { "build_G2_optimal", l, { 0, 1, 2 }, { 0, 1, 0 }, "nope" }).error == "clothoids:argument",
          "unknown target");
    check(call(CL, 0, { "build_G2_cyclic", l, { 0, 1, 2 }, { 0, 1, 0 } }).error == "clothoids:invalid_input",
          "cyclic spline through open points");
    check(call(CL, 0, { "build_G2", l, { 0, 1, 2 }, { 0, 1 }, 0.0, 0.0 }).error == "clothoids:argument",
          "x and y of different sizes");
    check(call(CL, 0, { "build_G2", l, { 0, 1, 2 }, { 0, 1, 0 }, 0.0 }).error == "clothoids:argument",
          "wrong number of arguments");

    // G2 Hermite interpolation
    Result h = call(CL, 1, { "build_G2_3clothoids", l, 0.0, 0.0, 0.5, 0.2, 6.0, 2.0, -1.0, -0.3 });
    check(h.ok() && h.at(0) > 0 && call(CL, 1, { "num_segments", l }).at(0) == 3, "build_G2_3clothoids");
    check(near(call(CL, 1, { "kappa_end", l }).at(0), -0.3, 1e-9), "kappa_end");

    // files: the list is unchanged by a failed load
    {
      const char *file = "clothoids_mex_emulation_list.txt";
      check(call(CL, 0, { "save", l, file }).ok(), "save");
      Array b = take_handle(call(CL, 1, { "new" }));
      check(call(CL, 0, { "load", b, file, 1e-8 }).ok() && call(CL, 1, { "num_segments", b }).at(0) == 3, "load");
      check(call(CL, 0, { "export_table", l, file }).ok(), "export_table");
      check(call(CL, 0, { "import_table", b, file }).ok(), "import_table");
      check(call(CL, 1, { "kappa_end", b }).at(0) == call(CL, 1, { "kappa_end", l }).at(0), "import_table is exact");
      check(call(CL, 0, { "load", b, file }).error == "clothoids:invalid_input" &&
                call(CL, 1, { "num_segments", b }).at(0) == 3,
            "a failed load leaves the list unchanged");
      std::remove(file);
      check(call(CL, 0, { "load", b, file }).error == "clothoids:io_error", "load of a missing file");
      check(call(CL, 0, { "save", l, 1.0 }).error == "clothoids:argument", "the file name must be a char array");
      check(call(CL, 0, { "delete", b }).ok(), "delete");
    }

    // intersections: the list and itself share a stretch; a line across it
    {
      const Gateway C = ClothoidCurveMexWrapper;
      Result P        = call(CL, 1, { "segments", l });
      Result x        = call(CL, 5, { "intersect", l, P.out[0], 0.0 });
      check(x.ok() && x.out[0]->m == 1 && x.out[2]->id == mxLOGICAL_CLASS && x.out[2]->logicals.at(0) == 1 &&
                near(x.at(3), call(CL, 1, { "length", l }).at(0), 1e-9),
            "intersect of a list and itself: one shared stretch");
      Array line  = take_handle(call(C, 1, { "new", -1.0, 1.0, 0.0, 0.0, 0.0, 8.0 }));
      Result pars = call(C, 1, { "get_pars", line });
      Result y    = call(CL, 2, { "intersect", l, pars.out[0], 0.0, 0.0, 0.0, "SAE" });
      Result z    = call(C, 2, { "intersect", line, P.out[0], 0.0 });
      check(y.ok() && z.ok() && y.out[0]->m == z.out[0]->m && y.out[0]->m > 0 && near(y.at(0), z.at(1), 1e-12),
            "intersect of a list and an arc, from both sides");
      check(call(C, 1, { "collision", line, P.out[0], 0.0 }).out[0]->data.at(0) == 1, "collision");
      check(call(C, 1, { "intersect", line, 1.0, 0.0 }).error == "clothoids:argument",
            "the other curve is a matrix of segments");
      check(call(C, 1, { "intersect", line, pars.out[0], 0.0, 0.0, 0.0, "XYZ" }).error == "clothoids:argument",
            "unknown convention");
      check(call(C, 0, { "delete", line }).ok(), "delete");
    }

    // closure
    check(call(CL, 0, { "build_G2_cyclic", l, { 0, 2, 4, 4, 2, 0 }, { 0, 3, 2, 0, -1, 0 } }).ok(), "build_G2_cyclic");
    Result closed = call(CL, 1, { "is_closed", l });
    check(closed.ok() && closed.out[0]->id == mxLOGICAL_CLASS, "is_closed is logical");
    check(call(CL, 0, { "make_closed", l }).ok(), "make_closed");
    const double length = call(CL, 1, { "length", l }).at(0);
    Result w            = call(CL, 2, { "eval", l, { 1.0, 1.0 + length } });
    check(w.ok() && near(w.at(0, 0), w.at(0, 1), 1e-12), "a closed list wraps the abscissa");

    // parts, joints and offset curves of the closed list; lists from the data at the breakpoints
    {
      Array c = take_handle(call(CL, 1, { "copy", l }));
      check(call(CL, 0, { "trim", c, length - 1, 1.0 }).ok() && near(call(CL, 1, { "length", c }).at(0), 2, 1e-12) &&
                call(CL, 1, { "is_closed", c }).at(0) == 0,
            "trim across the closing point");
      check(call(CL, 0, { "trim", c, 1.0, 0.5 }).error == "clothoids:invalid_input",
            "trim of a reversed range of an open list");
      Array bi = take_handle(call(CL, 1, { "new" }));
      check(call(CL, 0, { "build_biarc", bi, 1.0, 0.0, std::acos(0.0), -1.0, 0.0, -std::acos(0.0) }).ok() &&
                call(CL, 1, { "num_segments", bi }).at(0) == 2,
            "build_biarc");
      check(
          call(CL, 0, { "push_back_biarc", bi, 1.0, -1.0, 0.0 }).ok() && call(CL, 1, { "num_segments", bi }).at(0) == 4,
          "push_back_biarc");
      check(call(CL, 0, { "build_biarc_G1", bi, { 0.0, 1.0, 2.0 }, { 0.0, 1.0, 0.0 } }).ok() &&
                call(CL, 1, { "num_segments", bi }).at(0) == 4,
            "build_biarc_G1");
      check(call(CL, 0, { "build_biarc_3P", bi, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0 }).error == "clothoids:invalid_input",
            "build_biarc_3P with coincident points is an error");
      Result dub = call(CL, 2, { "build_dubins", bi, 0.0, 0.0, 0.0, 0.0, 2.0, std::acos(-1.0), 1.0 });
      check(dub.ok() && dub.at(0) == 0 && dub.out[1]->n == 2 && call(CL, 1, { "num_segments", bi }).at(0) == 3,
            "build_dubins");
      Result d3 = call(CL, 2, { "build_dubins_3p", bi, 0.0, 0.0, 0.0, 2.0, 1.0, 4.0, 0.0, -1.0, 1.0, "ellipse" });
      check(d3.ok() && d3.out[0]->n == 2 && d3.at(1) > 0 && call(CL, 1, { "num_segments", bi }).at(0) == 6,
            "build_dubins_3p");
      check(call(CL, 0, { "build_polyline", bi, { 0.0, 1.0, 2.0 }, { 0.0, 0.0, 1.0 } }).ok() &&
                call(CL, 1, { "num_segments", bi }).at(0) == 2 &&
                call(CL, 0, { "push_back_segment", bi, 2.0, 3.0 }).ok() &&
                call(CL, 1, { "num_segments", bi }).at(0) == 3,
            "build_polyline and push_back_segment");
      check(call(CL, 0, { "build_polyline_curve", bi, 2.0, 0.0, std::acos(0.0), 0.5, 0.0, 8 * std::acos(0.0), 0.01 })
                    .ok() &&
                call(CL, 1, { "num_segments", bi }).at(0) == 32,
            "build_polyline of a curve");
      Result rs = call(CL, 2, { "build_reeds_shepp", bi, 0.0, 0.0, 0.0, -5.0, 0.0, 0.0, 1.0 });
      check(rs.ok() && rs.out[0]->n == call(CL, 1, { "num_segments", bi }).at(0) && rs.out[1]->n == rs.out[0]->n &&
                near(call(CL, 1, { "length", bi }).at(0), 5, 1e-14),
            "build_reeds_shepp");
      Result rl = call(CL, 1, { "reeds_shepp_length", 0.0, 0.0, 0.0, { -5.0, 1.0 }, { 0.0, 2.0 }, { 0.0, 1.0 }, 1.0 });
      check(rl.ok() && rl.out[0]->n == 2 && near(rl.at(0), 5, 1e-14), "reeds_shepp_length");
      Result rp = call(CL, 2, { "build_reeds_shepp_to_point", bi, 0.0, 0.0, 0.0, 3.0, 1.0, 1.0 });
      Result lp = call(CL, 1, { "reeds_shepp_length_to_point", 0.0, 0.0, 0.0, { 3.0 }, { 1.0 }, 1.0 });
      check(rp.ok() && lp.ok() && near(call(CL, 1, { "length", bi }).at(0), lp.at(0), 1e-13),
            "build_reeds_shepp_to_point");
      check(call(CL, 0, { "delete", bi }).ok(), "delete the biarcs");
      Result gaps = call(CL, 4, { "joint_gaps", l });
      check(gaps.ok() && gaps.out[0]->m == 5 && near(gaps.at(0, 4), 0, 1e-12) && near(gaps.at(3, 4), 0, 1e-9),
            "joint_gaps");
      Result G = call(CL, 1, { "joint_gaps", l });
      check(G.ok() && G.out[0]->m == 5 && G.out[0]->n == 4, "joint_gaps as a matrix");
      Result sae = call(CL, 1, { "length", l, 0.2, "SAE" });
      Result iso = call(CL, 1, { "length", l, -0.2 });
      check(sae.ok() && sae.at(0) == iso.at(0) && sae.at(0) != length, "length of an offset curve");
      Result b = call(CL, 4, { "bounding_box", l, 0.3 });
      check(b.ok() && b.at(0) < b.at(2) && b.at(1) < b.at(3), "bounding_box of an offset curve");
      Result smp = call(CL, 1, { "sample", l, 0.1, 0.5 });
      check(smp.ok() && smp.out[0]->m == 1 && smp.at(0, 0) == 0 && near(smp.at(0, smp.out[0]->n - 1), length, 1e-12),
            "sample");
      check(call(CL, 1, { "sample", l, 0.0, 0.5 }).error == "clothoids:invalid_input", "sample with a zero bound");
      check(call(CL, 0, { "push_back_list", c, l }).ok() && call(CL, 1, { "num_segments", c }).at(0) > 5,
            "push_back of a list");
      check(call(CL, 0, { "push_back_G1", c, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0 }).ok(), "push_back_G1 from a given start");
      check(call(CL, 0, { "change_origin", c, 3.0, 4.0 }).ok() && call(CL, 1, { "x_begin", c }).at(0) == 3,
            "change_origin");
      check(call(CL, 0, { "build_from_curvature", c, 0.0, 0.0, 0.0, { 0, 1, 3 }, { 0, 1, -1 } }).ok() &&
                near(call(CL, 1, { "theta_end", c }).at(0), 0.5, 1e-14),
            "build_from_curvature");
      check(call(CL, 0, { "build_from_curvature", c, 0.0, 0.0, 0.0, { 0, 1, 3 }, { 0, 1 } }).error ==
                "clothoids:argument",
            "build_from_curvature: one curvature per abscissa");
      check(call(CL, 0, { "build_from_nodes", c, { 0, 1 }, { 0, 0 }, { 0, 1 }, { 0, 0 }, { 0, 0 } }).ok() &&
                call(CL, 1, { "length", c }).at(0) == 1,
            "build_from_nodes");
      check(call(CL, 0, { "build_from_nodes", c, { 0, 1 }, { 0, 0 }, { 1, 1 }, { 0, 0 }, { 0, 0 } }).error ==
                "clothoids:invalid_input",
            "build_from_nodes: the abscissae must increase");
      check(call(CL, 0, { "delete", c }).ok(), "delete the part");
    }

    // closest points: 1-based segments, ranges wrapping around the closed list
    Result cp = call(CL, 7, { "closest_point", l, 2.0, 1.0 });
    check(cp.ok() && cp.at(6) >= 1 && cp.at(6) <= 5 && cp.at(4) == 1, "list closest_point");
    Result range = call(CL, 7, { "closest_point_in_range", l, 2.0, 1.0, 5, 1 });
    check(range.ok() && (range.at(6) == 5 || range.at(6) == 1) && range.at(5) >= cp.at(5), "closest_point_in_range");
    Result s_range = call(CL, 1, { "closest_point_in_s_range", l, 2.0, 1.0, length - 1, length + 1, 0.1, "ISO" });
    check(s_range.ok() && s_range.out[0]->m == 7 && (s_range.at(0, 2) <= 1 || s_range.at(0, 2) >= length - 1),
          "closest_point_in_s_range wraps");
    check(call(CL, 1, { "closest_point_in_range", l, 2.0, 1.0, 6, 1 }).error == "clothoids:invalid_input",
          "segment out of range");
    check(call(CL, 0, { "make_open", l }).ok(), "make_open");
    check(call(CL, 1, { "closest_point_in_range", l, 2.0, 1.0, 5, 1 }).error == "clothoids:invalid_input",
          "a range of an open list does not wrap");
    check(call(CL, 1, { "closest_point_in_s_range", l, 2.0, 1.0, 3.0, 1.0 }).error == "clothoids:invalid_input",
          "an abscissa range of an open list does not wrap");

    // spline angles: static methods, without an object
    Result t = call(CL, 2, { "spline_angles_G2", { 0, 1, 2, 3, 4 }, { 0, 1, 0.5, 2, 1 }, 0.3, -0.2 });
    check(t.ok() && t.out[0]->n == 5 && t.at(0, 0) == 0.3 && t.at(0, 4) == -0.2 && t.at(1) > 0, "spline_angles_G2");

    check(call(CL, 0, { "delete", l }).ok(), "delete the list");
  }

  void test_fresnel() {
    Result f = call(FresnelCS, 2, { { 0.0, 1.0 } });
    check(f.ok() && near(f.at(0, 1), 0.7798934003768228, 1e-14) && near(f.at(1, 1), 0.4382591473903548, 1e-14),
          "FresnelCS(x)");
    Result m = call(FresnelCS, 2, { 3, 1.3, -0.4, { 0.7, 0.8 } });
    check(m.ok() && m.out[0]->m == 3 && m.out[0]->n == 2, "FresnelCS(nk, a, b, c)");
    check(call(FresnelCS, 2, { 6, 0.0, 0.0, 0.0 }).error == "clothoids:argument", "nk out of range");
    check(call(FresnelCS, 1, { 1.0 }).ok(), "FresnelCS with one output");
  }

  void test_dispatch() {
    check(call(ClothoidCurveMexWrapper, 1, {}).error == "clothoids:argument", "no command");
    check(call(ClothoidCurveMexWrapper, 1, { "no_such_command" }).error == "clothoids:argument", "unknown command");
    check(call(ClothoidCurveMexWrapper, 1, { 42.0 }).error == "clothoids:argument", "command not a string");
  }

}  // namespace

int main() {
  test_curve();
  test_list();
  test_fresnel();
  test_dispatch();
  check(lock_count == 0, "the MEX files are unlocked when all objects are deleted");
  if (failures == 0) {
    std::printf("all MEX file checks passed\n");
  }
  return failures == 0 ? 0 : 1;
}
