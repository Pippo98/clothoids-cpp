// Runs the MATLAB gateway on an emulation of the C MEX API.

#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "mex.h"

struct mxArray {
  bool is_char{ false };
  std::size_t m{ 0 };
  std::size_t n{ 0 };
  std::vector<double> data;
  std::string text;
};

extern "C" {

void mexErrMsgIdAndTxt(const char *, const char *fmt, ...) {
  char buf[512];
  va_list args;
  va_start(args, fmt);
  std::vsnprintf(buf, sizeof(buf), fmt, args);
  va_end(args);
  throw std::runtime_error(buf);
}
char *mxArrayToString(const mxArray *a) {
  char *s = static_cast<char *>(std::malloc(a->text.size() + 1));
  std::memcpy(s, a->text.c_str(), a->text.size() + 1);
  return s;
}
void mxFree(void *p) {
  std::free(p);
}
bool mxIsChar(const mxArray *a) {
  return a->is_char;
}
bool mxIsDouble(const mxArray *a) {
  return !a->is_char;
}
bool mxIsComplex(const mxArray *) {
  return false;
}
std::size_t mxGetNumberOfElements(const mxArray *a) {
  return a->is_char ? a->text.size() : a->data.size();
}
std::size_t mxGetM(const mxArray *a) {
  return a->m;
}
std::size_t mxGetN(const mxArray *a) {
  return a->n;
}
double mxGetScalar(const mxArray *a) {
  return a->data.at(0);
}
double *mxGetPr(const mxArray *a) {
  return a->data.empty() ? nullptr : const_cast<double *>(a->data.data());
}
mxArray *mxCreateString(const char *s) {
  auto *a    = new mxArray;
  a->is_char = true;
  a->text    = s;
  a->m       = 1;
  a->n       = a->text.size();
  return a;
}
mxArray *mxCreateDoubleScalar(double v) {
  auto *a = new mxArray;
  a->m = a->n = 1;
  a->data     = { v };
  return a;
}
mxArray *mxCreateDoubleMatrix(mwSize m, mwSize n, mxComplexity) {
  auto *a = new mxArray;
  a->m    = m;
  a->n    = n;
  a->data.assign(m * n, 0.0);
  return a;
}
}

namespace {

  int failures = 0;

  void check(bool ok, const char *what) {
    if (!ok) {
      std::printf("FAILED: %s\n", what);
      ++failures;
    }
  }

  using Array = std::unique_ptr<mxArray>;

  Array str(const char *s) {
    return Array(mxCreateString(s));
  }
  Array num(double v) {
    return Array(mxCreateDoubleScalar(v));
  }
  Array row(std::vector<double> v) {
    Array a(mxCreateDoubleMatrix(1, v.size(), mxREAL));
    a->data = std::move(v);
    return a;
  }

  // Call the gateway; returns the outputs (empty on error).
  std::vector<Array> call(std::vector<const mxArray *> args, int nlhs) {
    std::vector<mxArray *> out(static_cast<std::size_t>(nlhs), nullptr);
    try {
      mexFunction(nlhs, out.data(), static_cast<int>(args.size()), args.data());
    } catch (const std::runtime_error &e) {
      std::printf("  (error raised: %s)\n", e.what());
      for (mxArray *o : out) {
        delete o;
      }
      return {};
    }
    std::vector<Array> r;
    for (mxArray *o : out) {
      r.emplace_back(o);
    }
    return r;
  }

  bool near(double a, double b, double tol) {
    return std::abs(a - b) <= tol;
  }

}  // namespace

int main() {
  {
    auto c = str("fresnel");
    auto x = row({ 0.0, 1.0 });
    auto r = call({ c.get(), x.get() }, 2);
    check(r.size() == 2 && near(r[0]->data[1], 0.7798934003768228, 1e-14) &&
              near(r[1]->data[1], 0.4382591473903548, 1e-14),
          "fresnel");
  }
  {
    auto c  = str("g2_3arc");
    auto p0 = row({ 0, 0, 0.5, 0.2 });
    auto p1 = row({ 6, 2, -1.0, -0.3 });
    auto r  = call({ c.get(), p0.get(), p1.get() }, 3);
    check(r.size() == 3 && r[0]->m == 3 && r[0]->n == 6 && r[1]->text == "ok",
          "g2_3arc");
    // evaluate the solution at its end
    auto e     = str("eval");
    double len = r[0]->data[15] + r[0]->data[16] + r[0]->data[17];
    auto s     = row({ 0.0, len });
    auto v     = call({ e.get(), r[0].get(), s.get() }, 4);
    check(v.size() == 4 && near(v[0]->data[1], 6, 1e-9) &&
              near(v[1]->data[1], 2, 1e-9) && near(v[3]->data[1], -0.3, 1e-9),
          "eval of the 3-arc solution");
  }
  {
    auto c = str("list_G2");
    auto x = row({ 0, 1, 2, 3, 4 });
    auto y = row({ 0, 1, 0.5, 2, 1 });
    auto a = num(0.3);
    auto b = num(-0.2);
    auto r = call({ c.get(), x.get(), y.get(), a.get(), b.get() }, 2);
    check(r.size() == 2 && r[0]->m == 4 && r[1]->text == "ok", "list_G2");
    auto k0 = num(0.1);
    auto k1 = num(-0.1);
    auto r2 = call(
        { c.get(), x.get(), y.get(), a.get(), k0.get(), b.get(), k1.get() },
        2);
    check(r2.size() == 2 && r2[0]->m == 8 && r2[1]->text == "ok",
          "list_G2 with curvatures");
    auto t  = str("min_jerk2");
    auto co = str("list_G2_optimal");
    auto r3 = call({ co.get(), x.get(), y.get(), t.get() }, 2);
    check(r3.size() == 2 && r3[1]->text == "ok", "list_G2_optimal");
    auto sa = str("spline_angles");
    auto r4 = call({ sa.get(), x.get(), y.get(), a.get(), b.get() }, 3);
    check(r4.size() == 3 && r4[0]->n == 5 && r4[0]->data[0] == 0.3,
          "spline_angles");
  }
  {
    auto c = str("list_G2_cyclic");
    auto x = row({ 0, 2, 4, 4, 2, 0 });
    auto y = row({ 0, 3, 2, 0, -1, 0 });
    auto r = call({ c.get(), x.get(), y.get() }, 2);
    check(r.size() == 2 && r[0]->m == 5 && r[1]->text == "ok",
          "list_G2_cyclic");
    auto e   = str("eval");
    double L = 0;
    for (std::size_t i = 0; i < 5; ++i) {
      L += r[0]->data[i + 25];
    }
    auto s      = row({ 1.0, 1.0 + L });
    auto off    = num(0);
    auto closed = num(1);
    auto v = call({ e.get(), r[0].get(), s.get(), off.get(), closed.get() }, 2);
    check(v.size() == 2 && near(v[0]->data[0], v[0]->data[1], 1e-12),
          "closed eval");
  }
  {
    // errors are reported through mexErrMsgIdAndTxt
    auto c = str("no_such_command");
    check(call({ c.get() }, 1).empty(), "unknown command");
    auto g = str("generalized_fresnel");
    auto n = num(6);
    auto z = num(0);
    check(call({ g.get(), n.get(), z.get(), z.get(), z.get() }, 2).empty(),
          "nk out of range");
    auto l = str("list_G2");
    auto x = row({ 0, 1, 2 });
    auto y = row({ 0, 1 });
    check(call({ l.get(), x.get(), y.get(), z.get(), z.get() }, 2).empty(),
          "size mismatch");
  }
  if (failures == 0) {
    std::printf("all MEX gateway checks passed\n");
  }
  return failures == 0 ? 0 : 1;
}
