// MEX function FresnelCS: Fresnel integrals and moments of the generalized Fresnel integrals (see FresnelCS.m).
//
//   [C, S] = FresnelCS(x)
//   [X, Y] = FresnelCS(nk, a, b, c)

#include <cstddef>
#include <cstdio>
#include <span>

#include "clothoids/fresnel.hpp"
#include "mex_utils.hpp"

namespace {

  // Moments k = 0..N-1 at the points of a, b, c (the same number of elements, or scalars) in the columns of X and of Y
  // (Y may be null).
  template <std::size_t N>
  void moments(std::span<const double> a,
               std::span<const double> b,
               std::span<const double> c,
               std::size_t n,
               double *X,
               double *Y) {
    for (std::size_t j = 0; j < n; ++j) {
      const auto m = clothoids::generalized_fresnel_moments<N>(a.size() == 1 ? a[0] : a[j],
                                                               b.size() == 1 ? b[0] : b[j],
                                                               c.size() == 1 ? c[0] : c[j]);
      for (std::size_t k = 0; k < N; ++k) {
        X[j * N + k] = m.C[k];
        if (Y != nullptr) {
          Y[j * N + k] = m.S[k];
        }
      }
    }
  }

  void fresnel(int nlhs, mxArray *plhs[], const mxArray *prhs[]) {
    const std::span<const double> x = get_array(prhs[0], "x");
    double *C                       = nullptr;
    double *S                       = nullptr;
    plhs[0]                         = new_matrix_like(prhs[0], C);
    if (nlhs > 1) {
      plhs[1] = new_matrix_like(prhs[0], S);
    }
    for (std::size_t i = 0; i < x.size(); ++i) {
      const clothoids::FresnelCS f = clothoids::fresnel_cs(x[i]);
      C[i]                         = f.C;
      if (S != nullptr) {
        S[i] = f.S;
      }
    }
  }

  void generalized_fresnel(int nlhs, mxArray *plhs[], const mxArray *prhs[]) {
    const std::size_t nk            = get_integer(prhs[0], "nk", 1);
    const std::span<const double> a = get_array(prhs[1], "a");
    const std::span<const double> b = get_array(prhs[2], "b");
    const std::span<const double> c = get_array(prhs[3], "c");
    if (nk > clothoids::max_fresnel_moments) {
      raise("argument", "nk = %zu must be at most %zu", nk, clothoids::max_fresnel_moments);
    }
    std::size_t n = 1;
    for (std::size_t size : { a.size(), b.size(), c.size() }) {
      if (size != 1 && n != 1 && size != n) {
        raise("argument", "a, b and c must have the same number of elements, or be scalars");
      }
      n = size != 1 ? size : n;
    }
    double *X = nullptr;
    double *Y = nullptr;
    plhs[0]   = new_matrix(nk, n, X);
    if (nlhs > 1) {
      plhs[1] = new_matrix(nk, n, Y);
    }
    switch (nk) {
      case 1:
        moments<1>(a, b, c, n, X, Y);
        break;
      case 2:
        moments<2>(a, b, c, n, X, Y);
        break;
      case 3:
        moments<3>(a, b, c, n, X, Y);
        break;
      case 4:
        moments<4>(a, b, c, n, X, Y);
        break;
      default:
        moments<5>(a, b, c, n, X, Y);
        break;
    }
  }

}  // namespace

extern "C" void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  std::snprintf(current_command, sizeof(current_command), "FresnelCS");
  current_usage = "[C, S] = FresnelCS(x) or [X, Y] = FresnelCS(nk, a, b, c)";
  check_call(nlhs, nrhs, 2, 1, 4);
  if (nrhs == 1) {
    fresnel(nlhs, plhs, prhs);
  } else if (nrhs == 4) {
    generalized_fresnel(nlhs, plhs, prhs);
  } else {
    raise_usage("wrong number of arguments");
  }
}
