// The deprecated interface of the original library: the same results as the new interface, the conventions of the
// original (return codes, out parameters, exceptions), and its golden data where the original is right.

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "clothoids/clothoids.hpp"
#include "clothoids/compat.hpp"
#include "data/reference_data.hpp"

namespace G2lib = clothoids::compat;

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

  const double xs[] = { 0, 1, 2, 3, 4 };
  const double ys[] = { 0, 1, 0.5, 2, 1 };

}  // namespace

TEST_CASE("compat: Fresnel integrals", "[compat]") {
  double C = 0, S = 0;
  G2lib::FresnelCS(0.7, C, S);
  const clothoids::FresnelCS f = clothoids::fresnel_cs(0.7);
  CHECK(C == f.C);
  CHECK(S == f.S);
  double Ck[3], Sk[3];
  G2lib::FresnelCS(3, 0.7, Ck, Sk);
  CHECK(Ck[0] == f.C);
  G2lib::GeneralizedFresnelCS(3, 0.4, -0.2, 0.1, Ck, Sk);
  double c1 = 0, s1 = 0;
  G2lib::GeneralizedFresnelCS(0.4, -0.2, 0.1, c1, s1);
  CHECK_THAT(Ck[0], WithinAbs(c1, 1e-15));
  CHECK_THAT(Sk[0], WithinAbs(s1, 1e-15));
  CHECK_THROWS_AS(G2lib::FresnelCS(9, 0.7, Ck, Sk), std::runtime_error);
}

TEST_CASE("compat: ClothoidCurve as in the original", "[compat]") {
  G2lib::ClothoidCurve C{ "C" };
  CHECK(std::string(C.name()) == "C");
  CHECK(C.type() == G2lib::CurveType::CLOTHOID);
  CHECK(std::string(C.type_name()) == "CLOTHOID");
  C.build(1, 2, 0.3, 0.1, 0.05, 4);
  const clothoids::ClothoidCurve n({ 1, 2, 0.3, 0.1 }, 0.05, 4);
  double x = 0, y = 0;
  C.eval(1.5, x, y);
  CHECK(x == n.eval(1.5).x);
  CHECK(y == n.eval(1.5).y);
  C.eval_ISO(1.5, 0.2, x, y);
  CHECK(x == n.eval(1.5, 0.2).x);
  CHECK(C.X_SAE(1.5, -0.2) == n.eval(1.5, 0.2).x);
  CHECK(C.length() == 4);
  CHECK(C.kappa(2) == n.kappa(2));
  // derivatives of the tangent against finite differences
  constexpr double h = 1e-5;
  CHECK_THAT(C.tx_D(1), WithinAbs((C.tx(1 + h) - C.tx(1 - h)) / (2 * h), 1e-8));
  CHECK_THAT(C.ty_DD(1), WithinAbs((C.ty_D(1 + h) - C.ty_D(1 - h)) / (2 * h), 1e-8));
  CHECK_THAT(C.tx_DDD(1), WithinAbs((C.tx_DD(1 + h) - C.tx_DD(1 - h)) / (2 * h), 1e-7));
  CHECK_THAT(C.nx_ISO(1), WithinAbs(-C.ty(1), 0));
  double tx = 0, ty = 0;
  C.tg_D(1, tx, ty);
  double dx = 0, dy = 0;
  C.eval_DD(1, dx, dy);
  CHECK_THAT(tx, WithinAbs(dx, 1e-14));
  CHECK_THAT(ty, WithinAbs(dy, 1e-14));
  // closest point: 1 for an orthogonal projection, -1 otherwise; t from the offset curve
  double qx = 0, qy = 0, s = 0, t = 0, dst = 0;
  CHECK(C.closest_point_ISO(2.5, 3.5, qx, qy, s, t, dst) == 1);
  CHECK_THAT(dst, WithinAbs(std::abs(t), 1e-12));
  CHECK(C.closest_point_ISO(-5, 2, qx, qy, s, t, dst) == -1);  // behind the start
  CHECK(s == 0);
  CHECK(C.closest_point_SAE(2.5, 3.5, 0.3, qx, qy, s, t, dst) == 1);
  double t_iso = 0;
  C.closest_point_ISO(2.5, 3.5, -0.3, qx, qy, s, t_iso, dst);
  CHECK(t == -t_iso);
  // the parameters
  double kmin = 0, kmax = 0;
  CHECK_THAT(C.curvature_min_max(kmin, kmax), WithinAbs(0.2, 1e-15));
  CHECK(kmin == 0.1);
  CHECK_THAT(C.delta_theta(), WithinAbs(0.1 * 4 + 0.05 * 8, 1e-15));
  CHECK_THROWS_AS(C.build(0, 0, 0, 0, 0, -1), std::runtime_error);
  std::vector<double> samples;
  C.optimized_sample_ISO(0, 10, 0.1, samples);
  CHECK(samples.size() >= 11);
  CHECK(samples.back() == 4);
  double X = 0, Y = 0, S = 0;
  CHECK_THAT(C.closest_point_by_sample(0.01, 2.5, 3.5, X, Y, S), WithinAbs(C.distance(2.5, 3.5), 1e-4));
}

TEST_CASE("compat: G1 Hermite against the golden data of the original", "[compat]") {
  G2lib::ClothoidCurve C{ "G1" };
  for (const reference::G1Row &row : reference::g1) {
    if (row.ok == 0) {
      CHECK_THROWS_AS(C.build_G1(row.x0, row.y0, row.theta0, row.x1, row.y1, row.theta1), std::runtime_error);
      continue;
    }
    G2lib::G2derivative G;
    CHECK(C.build_G1_D(row.x0, row.y0, row.theta0, row.x1, row.y1, row.theta1, G) > 0);
    CHECK_THAT(C.length(), WithinRel(row.length, 1e-10));
    CHECK_THAT(G.L__L, WithinAbs(row.L_L, 1e-8 * (1 + std::abs(row.L_L))));
    CHECK_THAT(G.L__R, WithinAbs(row.L_R, 1e-8 * (1 + std::abs(row.L_R))));
    CHECK_THAT(G.k__L, WithinAbs(row.k_L, 1e-8 * (1 + std::abs(row.k_L))));
    CHECK_THAT(G.dk__R, WithinAbs(row.dk_R, 1e-8 * (1 + std::abs(row.dk_R))));
    CHECK_THAT(G.A, WithinAbs(C.dkappa() * C.length() * C.length(), 1e-12));
    CHECK_THAT(G.B, WithinAbs(C.kappa_begin() * C.length(), 1e-12));
  }
  for (const reference::G1DDRow &row : reference::g1_dd) {
    if (row.ok == 0) {
      continue;
    }
    G2lib::G2derivative G;
    C.build_G1_DD(row.x0, row.y0, row.theta0, row.x1, row.y1, row.theta1, G);
    CHECK_THAT(G.L__LR, WithinAbs(row.L_LR, 1e-6 * (1 + std::abs(row.L_LR))));
    CHECK_THAT(G.k__RR, WithinAbs(row.k_RR, 1e-6 * (1 + std::abs(row.k_RR))));
    CHECK_THAT(G.dk__LL, WithinAbs(row.dk_LL, 1e-6 * (1 + std::abs(row.dk_LL))));
  }
  // the derivatives of A and B by the product rule, against finite differences
  constexpr double h = 1e-6;
  G2lib::G2derivative G, Gp, Gm;
  C.build_G1_DD(0, 0, 0.3, 2, 1, -0.4, G);
  C.build_G1_DD(0, 0, 0.3 + h, 2, 1, -0.4, Gp);
  C.build_G1_DD(0, 0, 0.3 - h, 2, 1, -0.4, Gm);
  CHECK_THAT(G.A__L, WithinAbs((Gp.A - Gm.A) / (2 * h), 1e-6));
  CHECK_THAT(G.B__L, WithinAbs((Gp.B - Gm.B) / (2 * h), 1e-6));
  CHECK_THAT(G.A__LL, WithinAbs((Gp.A__L - Gm.A__L) / (2 * h), 1e-5));
  CHECK_THAT(G.B__LR, WithinAbs((Gp.B__R - Gm.B__R) / (2 * h), 1e-5));
}

TEST_CASE("compat: ClothoidList as in the original", "[compat]") {
  G2lib::ClothoidList L{ "L" };
  REQUIRE(L.build_G2(5, xs, ys, 0.3, -0.2));
  clothoids::ClothoidList n;
  REQUIRE(ok(n.build_G2(xs, ys, 0.3, -0.2)));
  CHECK(L.num_segments() == 4);
  CHECK(L.length() == n.length());
  CHECK(L.type() == G2lib::CurveType::CLOTHOID_LIST);
  CHECK(L.get(2).length() == n.segment(2).length());
  double s = 2.5;
  CHECK(L.find_at_s(s) == static_cast<int>(n.find_segment(2.5)));
  double S[5], T[5], K[5];
  L.get_STK(S, T, K);
  CHECK(S[4] == n.length());
  CHECK(T[0] == 0.3);
  double X[5], Y[5];
  L.get_XY(X, Y);
  CHECK_THAT(X[4], WithinAbs(4, 1e-12));
  double dk[3];
  L.get_delta_kappa(dk);
  CHECK_THAT(dk[1], WithinAbs(0, 1e-9));
  // closest point: the segment, negative when the projection is not orthogonal
  double qx = 0, qy = 0, ss = 0, t = 0, dst = 0;
  const int seg = L.closest_point_ISO(1.9, 0.9, qx, qy, ss, t, dst);
  CHECK(seg == static_cast<int>(n.closest_point(1.9, 0.9).segment));
  CHECK(L.closest_point_ISO(-3, -3, qx, qy, ss, t, dst) == -1);
  int icurve = -1;
  CHECK(L.closest_point_in_range_ISO(1.9, 0.9, 1, 2, qx, qy, ss, t, dst, icurve) == 1);
  CHECK((icurve == 1 || icurve == 2));
  double sf = 0, tf = 0;
  CHECK(L.findST1(1.9, 0.9, sf, tf) >= 0);
  CHECK_THAT(sf, WithinAbs(n.closest_point(1.9, 0.9).s, 1e-9));
  // appending, building from breakpoints, trimming
  G2lib::ClothoidList M{ "M" };
  M.push_back(0, 0, 0, 0, 0, 1);
  M.push_back(0.5, 0, 1);
  M.push_back_G1(3, 1, 0);
  CHECK(M.num_segments() == 3);
  CHECK_THROWS_AS(G2lib::ClothoidList{ "E" }.push_back(1, 0, 1), std::runtime_error);
  G2lib::ClothoidList P{ "P" };
  const double sk[] = { 0, 1, 3 }, kk[] = { 0, 1, -1 };
  CHECK(P.build(0, 0, 0, 3, sk, kk));
  const double flat[] = { 1, 1 };  // not increasing
  CHECK(!P.build(0, 0, 0, 2, flat, kk));
  G2lib::ClothoidList part{ "part" };
  L.trim(0.5, 2, part);
  CHECK_THAT(part.length(), WithinAbs(1.5, 1e-12));
  // closed lists
  G2lib::ClothoidList Z{ "Z" };
  REQUIRE(Z.build_G2_cyclic(6, reference::hexa_x, reference::hexa_y));
  CHECK(Z.is_closed());
  CHECK(Z.closure_check());
  // files
  std::stringstream file;
  L.save(file);
  G2lib::ClothoidList R{ "R" };
  R.load(file);
  CHECK(R.num_segments() == 4);
  // as the original: without a header the reading stops at the first line that is not a state, with a header the
  // count must match, and a curvature off by more than epsi throws
  std::stringstream six("CLOTHOID_LIST\n2\n0 0 0 0 0 1\n1 0 0 0 1 1\n");
  R.load(six);
  CHECK(R.num_segments() == 0);
  std::stringstream header("CLOTHOID_LIST\n1\n0 0 0 0\n1 0 0 0\n");
  R.load(header, 1e-8, true);
  CHECK(R.num_segments() == 1);
  std::stringstream short_count("CLOTHOID_LIST\n2\n0 0 0 0\n1 0 0 0\n");
  CHECK_THROWS_AS(R.load(short_count, 1e-8, true), std::runtime_error);
  std::stringstream rough("0 0 0 0\n1 0 0 0.5\n");
  CHECK_THROWS_AS(R.load(rough), std::runtime_error);
}

TEST_CASE("compat: intersections through BaseCurve pointers", "[compat]") {
  G2lib::ClothoidList L{ "L" };
  REQUIRE(L.build_G2(5, xs, ys, 0.3, -0.2));
  G2lib::ClothoidCurve line{ 0, 1, 0, 0, 0, 5, "line" };
  const G2lib::BaseCurve *a = &L;
  const G2lib::BaseCurve *b = &line;
  G2lib::IntersectList ab, ba;
  G2lib::intersect(a, b, ab);
  G2lib::intersect(b, a, ba);
  REQUIRE(!ab.empty());
  REQUIRE(ab.size() == ba.size());
  for (std::size_t i = 0; i < ab.size(); ++i) {  // the clothoid first: the pairs swapped, sorted on it
    CHECK_THAT(ba[i].first, WithinAbs(ab[i].second, 1e-12));
    CHECK_THAT(ba[i].second, WithinAbs(ab[i].first, 1e-12));
  }
  CHECK(G2lib::collision(a, b));
  CHECK(line.collision(&L));
  G2lib::ClothoidCurve far{ 0, 10, 0, 0, 0, 5, "far" };
  CHECK(!G2lib::collision(a, &far));
  // the global functions with offsets follow lib_use_ISO and lib_use_SAE
  G2lib::IntersectList iso, sae;
  G2lib::intersect_ISO(a, 0.2, b, 0, iso);
  G2lib::lib_use_SAE();
  G2lib::intersect(a, -0.2, b, 0, sae);
  G2lib::lib_use_ISO();
  CHECK(iso == sae);
  // appended, not replaced
  G2lib::IntersectList twice;
  L.intersect(&line, twice);
  L.intersect(&line, twice);
  CHECK(twice.size() == 2 * ab.size());
}

TEST_CASE("compat: G2 Hermite solvers and splines", "[compat]") {
  G2lib::G2solve3arc g3;
  REQUIRE(g3.build(0, 0, 0.5, 0.2, 6, 2, -1, -0.3) >= 0);
  const clothoids::G2Solution<3> n = clothoids::build_G2_3clothoids({ 0, 0, 0.5, 0.2 }, { 6, 2, -1, -0.3 });
  CHECK(g3.total_length() == n.length());
  CHECK(g3.SM().length() == n.segments[1].length());
  double x = 0, y = 0;
  g3.eval(g3.total_length(), x, y);
  CHECK_THAT(x, WithinAbs(6, 1e-9));
  G2lib::ClothoidList L(g3, "g3");
  CHECK(L.num_segments() == 3);
  G2lib::G2solve2arc g2;
  CHECK(g2.build(0, 0, 0.5, 0.2, 6, 2, -1, -0.3) == -1);  // no two-clothoid solution here
  G2lib::G2solveCLC clc;
  CHECK(clc.build(0, 0, 0, 0.2, 6, 2, 0.5, 0.2) >= 0);
  CHECK(clc.SM().kappa_begin() == 0);

  G2lib::ClothoidSplineG2 sp;
  double theta[5], expected[5];
  REQUIRE(sp.build_P1(5, xs, ys, theta, 0.3, -0.2));
  std::vector<double> ws(clothoids::spline_workspace_size(5));
  REQUIRE(clothoids::spline_angles_G2(xs, ys, 0.3, -0.2, expected, ws).ok());
  CHECK(theta[2] == expected[2]);
  REQUIRE(sp.build_PN(5, xs, ys, theta, G2lib::TargetType::P7));
  REQUIRE(clothoids::spline_angles_G2_optimal(xs, ys, clothoids::SplineTarget::min_kappa2, expected, ws).ok());
  CHECK(theta[0] == expected[0]);
  CHECK(sp.numConstraints() == 3);
  double f_opt = 0, f_other = 0;
  REQUIRE(sp.objective(theta, f_opt));  // P7: the optimal angles give the smallest integral of kappa^2
  double moved[5];
  std::copy(theta, theta + 5, moved);
  moved[0] += 0.05;
  REQUIRE(sp.objective(moved, f_other));
  CHECK(f_opt < f_other);
  CHECK(std::string(G2lib::to_string(sp.get_target())) == "P7");
  double g[5], lo[5], hi[5];
  sp.guess(g, lo, hi);
  CHECK(lo[2] < g[2]);
  CHECK(g[2] < hi[2]);
}
