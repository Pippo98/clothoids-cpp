// Lists saved and loaded: the format of the original library, the exact table of the parameters, and errors.

#include <clothoids/clothoids.hpp>
#include <clothoids/io.hpp>
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>

int main() {
  const std::vector<double> x{ 0, 1, 2, 3, 4 };
  const std::vector<double> y{ 0, 1, 0, 1, 0 };
  clothoids::ClothoidList path;
  if (path.build_G2(x, y, 0.0, 0.0) != clothoids::Status::ok) {
    return 1;
  }

  // a std::ofstream or std::ifstream work the same way
  std::stringstream text;
  if (clothoids::save(text, path) != clothoids::Status::ok) {
    return 1;
  }
  std::printf("saved:\n%s\n", text.str().c_str());

  clothoids::ClothoidList loaded;
  clothoids::LoadResult r = clothoids::load(text, loaded);
  std::printf("load: %s, %zu segments, length %.15f (original %.15f)\n",
              clothoids::to_string(r.status).data(),
              loaded.num_segments(),
              loaded.length(),
              path.length());

  // the table reads back the same doubles
  std::stringstream table;
  if (clothoids::export_table(table, path) != clothoids::Status::ok) {
    return 1;
  }
  r          = clothoids::import_table(table, loaded);
  bool exact = r.ok() && loaded.num_segments() == path.num_segments();
  for (std::size_t i = 0; exact && i < path.num_segments(); ++i) {
    exact = loaded.segment(i).state_begin() == path.segment(i).state_begin() &&
            loaded.segment(i).dkappa() == path.segment(i).dkappa() &&
            loaded.segment(i).length() == path.segment(i).length();
  }
  std::printf("table: %s, exact %s\n", clothoids::to_string(r.status).data(), exact ? "yes" : "no");

  // a broken file: the status and the line of the error, the list left empty
  std::string bad      = text.str();
  const std::size_t at = bad.find("3.0577");
  bad.replace(at, 6, "oops");
  std::stringstream broken(bad);
  r = clothoids::load(broken, loaded);
  std::printf("broken file: %s at line %zu, %zu segments\n",
              clothoids::to_string(r.status).data(),
              r.line,
              loaded.num_segments());

  // curvatures that do not match the segments: rejected unless the tolerance allows them
  std::stringstream rough("0 0 0 0\n1 0 0 0.01\n");
  r = clothoids::load(rough, loaded);
  std::printf("rough file: %s", clothoids::to_string(r.status).data());
  rough.clear();
  rough.seekg(0);
  r = clothoids::load(rough, loaded, clothoids::LoadOptions{ .tolerance = 0.1 });
  std::printf(", with tolerance 0.1: %s\n", clothoids::to_string(r.status).data());
  return 0;
}
