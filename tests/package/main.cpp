#include <clothoids/clothoids.hpp>
#include <cstdio>

int main() {
  const double x[] = { 0, 1, 2, 3 };
  const double y[] = { 0, 1, 0, 1 };
  clothoids::ClothoidList path;
  const clothoids::Status st = path.build_G2(x, y, 0.0, 0.0);
  std::printf("%s: %zu segments, length %.6f\n",
              clothoids::to_string(st).data(),
              path.num_segments(),
              path.length());
  return st == clothoids::Status::ok && path.num_segments() == 3 ? 0 : 1;
}
