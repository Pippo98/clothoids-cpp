// G2 clothoid splines through a set of points with the different end conditions.

#include <clothoids/clothoids.hpp>
#include <cstdio>
#include <vector>

namespace {

  void print(const char *name, const clothoids::ClothoidList &L, clothoids::Status st) {
    if (st != clothoids::Status::ok) {
      std::printf("%-24s failed: %s\n", name, clothoids::to_string(st).data());
      return;
    }
    double jerk = 0;
    for (const auto &c : L.segments()) {
      jerk += c.integral_jerk2();
    }
    std::printf("%-24s segments %2zu  length %8.4f  int jerk^2 %9.4f  kappa(0) %8.4f\n",
                name,
                L.num_segments(),
                L.length(),
                jerk,
                L.kappa_begin());
  }

}  // namespace

int main() {
  const std::vector<double> x{ 0, 1, 2, 3, 4, 5 };
  const std::vector<double> y{ 0, 1, 0, -1, 0, 1 };

  clothoids::ClothoidList L;
  print("G1 (angles guessed)", L, L.build_G1(x, y));
  print("G2, end angles", L, L.build_G2(x, y, 0.0, 0.8));
  print("G2, end angles and kappa",
        L,
        L.build_G2(x, y, { .theta = 0.0, .kappa = 0.0 }, { .theta = 0.8, .kappa = 0.0 }));
  using clothoids::SplineTarget;
  for (SplineTarget t : { SplineTarget::min_end_dkappa,
                          SplineTarget::min_end_lengths,
                          SplineTarget::min_length,
                          SplineTarget::min_kappa2,
                          SplineTarget::min_dkappa2,
                          SplineTarget::min_jerk2 }) {
    print(clothoids::to_string(t).data(), L, L.build_G2_optimal(x, y, t));
  }

  // closed curve: the last point repeats the first one
  const std::vector<double> cx{ 0, 2, 4, 4, 2, 0 };
  const std::vector<double> cy{ 0, 3, 2, 0, -1, 0 };
  print("G2 cyclic", L, L.build_G2_cyclic(cx, cy));
  std::printf("closed: s and s + length give the same point: (%.6f, %.6f) (%.6f, %.6f)\n",
              L.X(1.0),
              L.Y(1.0),
              L.X(1.0 + L.length()),
              L.Y(1.0 + L.length()));
  return 0;
}
