// Small dense and banded linear solvers used by the solvers of the library
// (private header). Nothing here allocates.
#pragma once

#include <cstddef>
#include <span>

#include "clothoids/config.hpp"

namespace clothoids::detail {

  // 2x2 linear system solved by LU with full pivoting. A (nearly) singular
  // matrix is handled with the minimum norm least squares solution.
  class Solve2x2 {
   public:
    // Returns false if A is the zero matrix.
    bool factorize(const real_type A[2][2]) noexcept;
    // Returns false if the solution is not finite or, for a singular matrix,
    // if b is not in the range of A.
    bool solve(const real_type b[2], real_type x[2]) const noexcept;

   private:
    int m_i[2]{ 0, 1 };
    int m_j[2]{ 0, 1 };
    real_type m_LU[2][2]{};
    real_type m_epsi{ 1e-10 };
    bool m_singular{ false };
  };

  // LU factorization with partial pivoting of a tridiagonal matrix (the
  // algorithm of LAPACK dgttrf/dgttrs). With n unknowns the matrix is given
  // by the sub-diagonal dl[0..n-2], the diagonal d[0..n-1] and the
  // super-diagonal du[0..n-2]; the factorization overwrites them and uses
  // du2[0..n-3] and pivot[0..n-2] (1 when rows i and i+1 were swapped).
  struct TridiagonalLU {
    std::span<real_type> dl;
    std::span<real_type> d;
    std::span<real_type> du;
    std::span<real_type> du2;
    std::span<real_type> pivot;

    // Returns false if the matrix is singular.
    bool factorize() noexcept;
    // Solve A x = b in place.
    void solve(std::span<real_type> b) const noexcept;
    // Solve A^T x = b in place.
    void solve_transposed(std::span<real_type> b) const noexcept;
  };

  // Number of reals used by a TridiagonalLU of n unknowns.
  [[nodiscard]] constexpr std::size_t tridiagonal_storage(
      std::size_t n) noexcept {
    return n == 0 ? 0 : 5 * n;
  }

  // Lay out a TridiagonalLU of n unknowns at the beginning of `buffer`
  // (tridiagonal_storage(n) reals).
  [[nodiscard]] TridiagonalLU make_tridiagonal(std::span<real_type> buffer,
                                               std::size_t n) noexcept;

}  // namespace clothoids::detail
