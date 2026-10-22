#include "linear_algebra.hpp"

#include <cmath>

namespace clothoids::detail {

  // -- Solve2x2 -------------------------------------------------------------------------------------------------------

  bool Solve2x2::factorize(const real_type A[2][2]) noexcept {
    // Full pivoting.
    real_type Amax = std::abs(A[0][0]);
    int ij         = 0;
    if (real_type t = std::abs(A[0][1]); t > Amax) {
      ij   = 1;
      Amax = t;
    }
    if (real_type t = std::abs(A[1][0]); t > Amax) {
      ij   = 2;
      Amax = t;
    }
    if (real_type t = std::abs(A[1][1]); t > Amax) {
      ij   = 3;
      Amax = t;
    }
    if (!(Amax > 0)) {
      return false;
    }
    if ((ij & 1) == 1) {
      m_j[0] = 1;
      m_j[1] = 0;
    } else {
      m_j[0] = 0;
      m_j[1] = 1;
    }
    if ((ij & 2) == 2) {
      m_i[0] = 1;
      m_i[1] = 0;
    } else {
      m_i[0] = 0;
      m_i[1] = 1;
    }
    m_LU[0][0] = A[m_i[0]][m_j[0]];
    m_LU[0][1] = A[m_i[0]][m_j[1]];
    m_LU[1][0] = A[m_i[1]][m_j[0]];
    m_LU[1][1] = A[m_i[1]][m_j[1]];

    m_LU[1][0] /= m_LU[0][0];
    m_LU[1][1] -= m_LU[1][0] * m_LU[0][1];
    m_singular = std::abs(m_LU[1][1]) < m_epsi;
    return true;
  }

  bool Solve2x2::solve(const real_type b[2], real_type x[2]) const noexcept {
    if (m_singular) {
      // x = L^+ P b
      const real_type l10 = m_LU[1][0];
      real_type tmp       = (b[m_i[0]] + l10 * b[m_i[1]]) /
                            ((1 + l10 * l10) * (m_LU[0][0] * m_LU[0][0] + m_LU[0][1] * m_LU[0][1]));
      x[m_j[0]]           = tmp * m_LU[0][0];
      x[m_j[1]]           = tmp * m_LU[0][1];
      // consistency check
      tmp = m_LU[0][0] * x[m_j[0]] + m_LU[0][1] * x[m_j[1]];
      return std::hypot(b[m_i[0]] - tmp, b[m_i[1]] + tmp * l10) < std::hypot(b[0], b[1]) * m_epsi;
    }
    x[m_j[0]] = b[m_i[0]];
    x[m_j[1]] = b[m_i[1]] - m_LU[1][0] * x[m_j[0]];
    x[m_j[1]] /= m_LU[1][1];
    x[m_j[0]] = (x[m_j[0]] - m_LU[0][1] * x[m_j[1]]) / m_LU[0][0];
    return std::isfinite(x[0]) && std::isfinite(x[1]);
  }

  // -- TridiagonalLU --------------------------------------------------------------------------------------------------

  TridiagonalLU make_tridiagonal(std::span<real_type> buffer, std::size_t n) noexcept {
    CLOTHOIDS_ASSERT(buffer.size() >= tridiagonal_storage(n));
    TridiagonalLU t;
    if (n == 0) {
      return t;
    }
    t.d     = buffer.subspan(0, n);
    t.dl    = buffer.subspan(n, n - 1);
    t.du    = buffer.subspan(2 * n, n - 1);
    t.du2   = buffer.subspan(3 * n, n > 1 ? n - 2 : 0);
    t.pivot = buffer.subspan(4 * n, n - 1);
    return t;
  }

  bool TridiagonalLU::factorize() noexcept {
    const std::size_t n = d.size();
    if (n == 0) {
      return true;
    }
    for (std::size_t i = 0; i + 2 < n; ++i) {
      du2[i] = 0;
    }
    for (std::size_t i = 0; i + 1 < n; ++i) {
      if (std::abs(d[i]) >= std::abs(dl[i])) {
        // no row interchange
        pivot[i] = 0;
        if (d[i] != 0) {
          const real_type fact = dl[i] / d[i];
          dl[i]                = fact;
          d[i + 1] -= fact * du[i];
        }
      } else {
        // interchange rows i and i+1
        pivot[i]             = 1;
        const real_type fact = d[i] / dl[i];
        d[i]                 = dl[i];
        dl[i]                = fact;
        const real_type temp = du[i];
        du[i]                = d[i + 1];
        d[i + 1]             = temp - fact * d[i + 1];
        if (i + 2 < n) {
          du2[i]    = du[i + 1];
          du[i + 1] = -fact * du[i + 1];
        }
      }
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (!(std::abs(d[i]) > 0) || !std::isfinite(d[i])) {
        return false;
      }
    }
    return true;
  }

  void TridiagonalLU::solve(std::span<real_type> b) const noexcept {
    const std::size_t n = d.size();
    if (n == 0) {
      return;
    }
    // L x = b
    for (std::size_t i = 0; i + 1 < n; ++i) {
      if (pivot[i] == 0) {
        b[i + 1] -= dl[i] * b[i];
      } else {
        const real_type temp = b[i];
        b[i]                 = b[i + 1];
        b[i + 1]             = temp - dl[i] * b[i];
      }
    }
    // U x = b
    b[n - 1] /= d[n - 1];
    if (n > 1) {
      b[n - 2] = (b[n - 2] - du[n - 2] * b[n - 1]) / d[n - 2];
    }
    for (std::size_t k = n; k-- > 2;) {
      const std::size_t i = k - 2;
      b[i]                = (b[i] - du[i] * b[i + 1] - du2[i] * b[i + 2]) / d[i];
    }
  }

  void TridiagonalLU::solve_transposed(std::span<real_type> b) const noexcept {
    const std::size_t n = d.size();
    if (n == 0) {
      return;
    }
    // U^T x = b
    b[0] /= d[0];
    if (n > 1) {
      b[1] = (b[1] - du[0] * b[0]) / d[1];
    }
    for (std::size_t i = 2; i < n; ++i) {
      b[i] = (b[i] - du[i - 1] * b[i - 1] - du2[i - 2] * b[i - 2]) / d[i];
    }
    // L^T x = b
    for (std::size_t k = n - 1; k-- > 0;) {
      if (pivot[k] == 0) {
        b[k] -= dl[k] * b[k + 1];
      } else {
        const real_type temp = b[k + 1];
        b[k + 1]             = b[k] - dl[k] * temp;
        b[k]                 = temp;
      }
    }
  }

}  // namespace clothoids::detail
