#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include "clothoids/clothoid_list.hpp"
#include "clothoids/io.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using clothoids::ClothoidCurve;
using clothoids::ClothoidList;
using clothoids::Status;

namespace {

  ClothoidList spline() {
    const std::vector<double> x{ 0, 1, 2, 3, 4, 5 };
    const std::vector<double> y{ 0, 1, 0.5, 2, 1, -1 };
    ClothoidList L;
    REQUIRE(L.build_G2(x, y, 0.3, -0.2) == Status::ok);
    return L;
  }

  // Largest error on the parameters of the segments, relative to max(1, |value|).
  double difference(const clothoids::ClothoidListBase &a, const clothoids::ClothoidListBase &b) {
    REQUIRE(a.num_segments() == b.num_segments());
    double e = 0;
    for (std::size_t i = 0; i < a.num_segments(); ++i) {
      const ClothoidCurve &p = a.segment(i);
      const ClothoidCurve &q = b.segment(i);
      for (const auto &[u, v] : { std::pair{ p.x_begin(), q.x_begin() },
                                  std::pair{ p.y_begin(), q.y_begin() },
                                  std::pair{ p.theta_begin(), q.theta_begin() },
                                  std::pair{ p.kappa_begin(), q.kappa_begin() },
                                  std::pair{ p.dkappa(), q.dkappa() },
                                  std::pair{ p.length(), q.length() } }) {
        e = std::max(e, test::scaled_error(u, v));
      }
    }
    return e;
  }

  clothoids::LoadResult load(const std::string &text, clothoids::ClothoidListBase &L, double tolerance = 1e-8) {
    std::istringstream in(text);
    return clothoids::load(in, L, clothoids::LoadOptions{ tolerance });
  }

  clothoids::LoadResult import_table(const std::string &text, clothoids::ClothoidListBase &L) {
    std::istringstream in(text);
    return clothoids::import_table(in, L);
  }

}  // namespace

TEST_CASE("save and load give back the list", "[io]") {
  const ClothoidList L = spline();
  std::ostringstream out;
  REQUIRE(clothoids::save(out, L) == Status::ok);
  const std::string text = out.str();
  CHECK(text.starts_with("# x y theta kappa\n# segment n.1\n"));
  CHECK(text.ends_with("# EOF\n"));

  ClothoidList back;
  const clothoids::LoadResult r = load(text, back);
  REQUIRE(r.ok());
  CHECK(r.line == 0);
  // the segments are rebuilt through G1 from their ends
  CHECK(difference(L, back) < 1e-12);
  CHECK_FALSE(back.is_closed());
}

TEST_CASE("export and import of the table are exact", "[io]") {
  ClothoidList L = spline();
  REQUIRE(ok(L.push_back(
      ClothoidCurve({ 5, -1, 1e-300, -0.1 }, 1.0 / 3, 1e-9))));  // not continuous: the table does not need it
  std::ostringstream out;
  REQUIRE(clothoids::export_table(out, L) == Status::ok);
  CHECK(out.str().starts_with("x\ty\ttheta0\tkappa0\tdkappa\tL\n"));
  ClothoidList back;
  REQUIRE(import_table(out.str(), back).ok());
  CHECK(difference(L, back) == 0);
  CHECK(back.length() == L.length());
}

TEST_CASE("a list saved by the original library is loaded", "[io]") {
  ClothoidList L;
  const clothoids::LoadResult r = load(reference::original_saved_list, L);
  REQUIRE(r.ok());
  REQUIRE(L.num_segments() == std::size(reference::original_saved_list_segments));
  for (std::size_t i = 0; i < L.num_segments(); ++i) {
    const reference::CurveParams &p = reference::original_saved_list_segments[i];
    const ClothoidCurve &c          = L.segment(i);
    CHECK(test::scaled_error(c.x_begin(), p.x0) < 1e-12);
    CHECK(test::scaled_error(c.y_begin(), p.y0) < 1e-12);
    CHECK(test::scaled_error(c.theta_begin(), p.theta0) < 1e-12);
    CHECK(test::scaled_error(c.kappa_begin(), p.kappa0) < 1e-9);
    CHECK(test::scaled_error(c.dkappa(), p.dkappa) < 1e-9);
    CHECK(test::scaled_error(c.length(), p.length) < 1e-12);
  }
}

TEST_CASE("the original library loads the lists saved here", "[io]") {
  // measured by tools/reference_generator, which loads with the original a list saved by save()
  CHECK(reference::original_load_of_saved_list_error < 1e-12);
}

TEST_CASE("load reads the variants of the format", "[io]") {
  ClothoidList L;
  SECTION("header with the number of segments, blank lines and comments") {
    const std::string text =
        "# comment\n\nCLOTHOID_LIST\n  2\n"
        "0 0 0 0\n1 0 0 0\n"
        "# second\n1 0 0 0\n   \n2 0 0 0\n";
    REQUIRE(load(text, L).ok());
    CHECK(L.num_segments() == 2);
    CHECK(L.length() == 2);
  }
  SECTION("Windows line ends, tabs and no final line end") {
    REQUIRE(load("0\t0\t0\t1\r\n1\t1\t1.5707963267948966\t1", L).ok());
    CHECK(L.num_segments() == 1);
    CHECK(std::abs(L.length() - std::acos(-1.0) / 2) < 1e-12);  // a quarter of the unit circle
  }
  SECTION("an empty file is an empty list") {
    REQUIRE(load("# x y theta kappa\n# EOF\n", L).ok());
    CHECK(L.num_segments() == 0);
  }
}

TEST_CASE("load reports the errors with their line", "[io]") {
  ClothoidList L;
  auto check = [&](const std::string &text, Status status, std::size_t line) {
    INFO(text);
    const clothoids::LoadResult r = load(text, L);
    CHECK(r.status == status);
    CHECK(r.line == line);
    CHECK(L.num_segments() == 0);                                           // left empty
  };
  check("0 0 0 0\n1 0 0 x\n", Status::invalid_input, 2);                    // not a number
  check("0 0 0 0\n1 0 0 0 5\n", Status::invalid_input, 2);                  // too many numbers
  check("0 0 0\n1 0 0 0\n", Status::invalid_input, 1);                      // too few
  check("0 0 0 0\n1 0 0 0\n2 0 0 0\n", Status::invalid_input, 3);           // a segment with one line
  check("0 0 0 0\n1 0 0 0.5\n", Status::out_of_range, 1);                   // curvature of a line is not 0.5
  check("1 1 0 0\n1 1 0 0\n", Status::invalid_input, 1);                    // coincident points: no G1 clothoid
  check("CLOTHOID_LIST\n2\n0 0 0 0\n1 0 0 0\n", Status::invalid_input, 0);  // fewer segments than the header
  check("CLOTHOID_LIST\n1\n0 0 0 0\n1 0 0 0\n1 0 0 0\n2 0 0 0\n", Status::invalid_input, 5);  // more
  check("CLOTHOID_LIST\nzero\n", Status::invalid_input, 2);
  check("CLOTHOID_LIST\n0\n", Status::invalid_input, 2);
  check("0 0 0 0\n" + std::string(2000, '1') + "\n", Status::invalid_input, 2);               // line too long
}

TEST_CASE("load checks the curvatures with the tolerance", "[io]") {
  ClothoidList L;
  const std::string text = "0 0 0 0\n1 0 0 1e-6\n";
  CHECK(load(text, L, 1e-8).status == Status::out_of_range);
  CHECK(load(text, L, 1e-5).ok());
}

TEST_CASE("import_table reports the errors with their line", "[io]") {
  ClothoidList L;
  auto check = [&](const std::string &text, Status status, std::size_t line) {
    INFO(text);
    const clothoids::LoadResult r = import_table(text, L);
    CHECK(r.status == status);
    CHECK(r.line == line);
    CHECK(L.num_segments() == 0);
  };
  check("", Status::invalid_input, 0);
  check("x  y theta0\tkappa0 dkappa L \n", Status::ok, 0);  // blanks of any kind between the words of the header
  check("x y theta0 kappa0 dkappa\n", Status::invalid_input, 1);
  check("x y theta0 kappa0 dkappa L\n0 0 0 0 0\n", Status::invalid_input, 2);
  check("x y theta0 kappa0 dkappa L\n0 0 0 0 0 -1\n", Status::invalid_input, 2);  // negative length
  check("x y theta0 kappa0 dkappa L\n0 0 0 0 0 inf\n", Status::invalid_input, 2);
  check("x y theta0 kappa0 dkappa L\n0 0 nan 0 0 1\n", Status::invalid_input, 2);
}

TEST_CASE("a full fixed list and a failed stream are reported", "[io]") {
  std::ostringstream out;
  REQUIRE(clothoids::export_table(out, spline()) == Status::ok);
  clothoids::ClothoidListBuffer<2> buffer;
  clothoids::FixedClothoidList F(buffer.segments, buffer.abscissae);
  const clothoids::LoadResult r = import_table(out.str(), F);
  CHECK(r.status == Status::capacity_exceeded);
  CHECK(r.line == 4);  // the header and two segments fit
  CHECK(F.num_segments() == 0);

  std::istringstream failed("0 0 0 0\n1 0 0 0\n");
  failed.setstate(std::ios::badbit);
  ClothoidList L;
  CHECK(clothoids::load(failed, L).status == Status::io_error);
  std::ostringstream bad;
  bad.setstate(std::ios::badbit);
  CHECK(clothoids::save(bad, L) == Status::io_error);
  CHECK(clothoids::export_table(bad, L) == Status::io_error);
}
