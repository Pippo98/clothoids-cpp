#include "clothoids/io.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <istream>
#include <limits>
#include <ostream>
#include <span>
#include <string_view>
#include <system_error>

#include "clothoids/clothoid_list.hpp"
#include "clothoids/g1.hpp"

#if !CLOTHOIDS_HAVE_FLOAT_CHARCONV
#include <locale>
#include <sstream>
#include <string>
#endif

namespace clothoids {

  namespace {

    constexpr std::string_view list_header  = "CLOTHOID_LIST";
    constexpr std::string_view table_header = "x\ty\ttheta0\tkappa0\tdkappa\tL";

    bool is_blank(char c) noexcept {
      return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == '\v' || c == '\f';
    }

    // -- Numbers ------------------------------------------------------------------------------------------------------

    // Shortest text that reads back to the same double, without the locale.
    struct Number {
      std::array<char, 32> text{};
      std::size_t size{ 0 };
    };

    Number format(real_type v) {
      Number n;
#if CLOTHOIDS_HAVE_FLOAT_CHARCONV
      const std::to_chars_result r = std::to_chars(n.text.data(), n.text.data() + n.text.size(), v);
      n.size                       = static_cast<std::size_t>(r.ptr - n.text.data());
#else
      std::ostringstream s;
      s.imbue(std::locale::classic());
      s.precision(std::numeric_limits<real_type>::max_digits10);
      s << v;
      const std::string t = s.str();
      n.size              = std::min(t.size(), n.text.size());
      std::memcpy(n.text.data(), t.data(), n.size);
#endif
      return n;
    }

    // Reads the whole token [first, last) as a double.
    bool parse(const char *first, const char *last, real_type &v) {
#if CLOTHOIDS_HAVE_FLOAT_CHARCONV
      const std::from_chars_result r = std::from_chars(first, last, v);
      return r.ec == std::errc{} && r.ptr == last;
#else
      std::istringstream s(std::string(first, last));
      s.imbue(std::locale::classic());
      s >> v;
      return !s.fail() && (s >> std::ws).eof();
#endif
    }

    // Exactly v.size() numbers separated by blanks.
    bool parse_numbers(std::string_view line, std::span<real_type> v) {
      const char *p         = line.data();
      const char *const end = p + line.size();
      for (real_type &x : v) {
        while (p != end && is_blank(*p)) {
          ++p;
        }
        const char *const token = p;
        while (p != end && !is_blank(*p)) {
          ++p;
        }
        if (token == p || !parse(token, p, x)) {
          return false;
        }
      }
      while (p != end && is_blank(*p)) {
        ++p;
      }
      return p == end;
    }

    // True when the blank separated words of a and b are the same.
    bool same_words(std::string_view a, std::string_view b) noexcept {
      auto next = [](std::string_view &s) noexcept {
        std::size_t i = 0;
        while (i < s.size() && is_blank(s[i])) {
          ++i;
        }
        std::size_t j = i;
        while (j < s.size() && !is_blank(s[j])) {
          ++j;
        }
        const std::string_view w = s.substr(i, j - i);
        s.remove_prefix(j);
        return w;
      };
      for (;;) {
        const std::string_view wa = next(a);
        const std::string_view wb = next(b);
        if (wa != wb) {
          return false;
        }
        if (wa.empty()) {
          return true;
        }
      }
    }

    // -- Lines --------------------------------------------------------------------------------------------------------

    // The data lines of a stream: the empty lines and those starting with '#' are skipped.
    class LineReader {
     public:
      enum class Next : std::uint8_t {
        data,
        end,
        error,
        too_long
      };

      explicit LineReader(std::istream &in) noexcept
          : m_in(in) {}

      // The next data line, without the blanks around it.
      Next next(std::string_view &line) {
        for (;;) {
          m_in.getline(m_buffer.data(), static_cast<std::streamsize>(m_buffer.size()));
          if (m_in.bad()) {
            return Next::error;
          }
          if (m_in.fail()) {
            if (m_in.eof() && m_in.gcount() == 0) {
              return Next::end;
            }
            ++m_line;
            return Next::too_long;
          }
          ++m_line;
          std::string_view s(m_buffer.data(), std::strlen(m_buffer.data()));
          while (!s.empty() && is_blank(s.front())) {
            s.remove_prefix(1);
          }
          while (!s.empty() && is_blank(s.back())) {
            s.remove_suffix(1);
          }
          if (!s.empty() && s.front() != '#') {
            line = s;
            return Next::data;
          }
        }
      }

      [[nodiscard]] std::size_t line() const noexcept {
        return m_line;
      }

     private:
      std::istream &m_in;
      std::array<char, 1024> m_buffer{};
      std::size_t m_line{ 0 };
    };

    LoadResult failed(ClothoidListBase &list, Status status, std::size_t line) noexcept {
      list.clear();
      return { status, line };
    }

    // Status of a line that is not data.
    Status status_of(LineReader::Next n) noexcept {
      return n == LineReader::Next::error ? Status::io_error : Status::invalid_input;
    }

    void write_numbers(std::ostream &out, std::initializer_list<real_type> values) {
      bool first = true;
      for (const real_type v : values) {
        if (!first) {
          out.put('\t');
        }
        first          = false;
        const Number n = format(v);
        out.write(n.text.data(), static_cast<std::streamsize>(n.size));
      }
      out.put('\n');
    }

    Status stream_status(const std::ostream &out) noexcept {
      return out.good() ? Status::ok : Status::io_error;
    }

  }  // namespace

  bool LoadResult::ok() const noexcept {
    return status == Status::ok;
  }

  // -- Format of the original library ---------------------------------------------------------------------------------

  Status save(std::ostream &out, const ClothoidListBase &list) {
    if (!out.good()) {
      return Status::io_error;
    }
    out << "# x y theta kappa\n";
    for (std::size_t i = 0; i < list.num_segments(); ++i) {
      const ClothoidCurve &c = list.segment(i);
      out << "# segment n." << i + 1 << '\n';
      write_numbers(out, { c.x_begin(), c.y_begin(), c.theta_begin(), c.kappa_begin() });
      write_numbers(out, { c.x_end(), c.y_end(), c.theta_end(), c.kappa_end() });
    }
    out << "# EOF\n";
    return stream_status(out);
  }

  LoadResult load(std::istream &in, ClothoidListBase &list, const LoadOptions &options) {
    list.clear();
    if (!in.good()) {
      return failed(list, Status::io_error, 0);
    }
    LineReader reader(in);
    std::string_view line;
    LineReader::Next n = reader.next(line);

    // optional header: CLOTHOID_LIST and the number of segments
    bool has_header      = false;
    std::size_t expected = 0;
    if (n == LineReader::Next::data && line == list_header) {
      has_header = true;
      n          = reader.next(line);
      if (n != LineReader::Next::data) {
        return failed(list, status_of(n), reader.line());
      }
      const std::from_chars_result r = std::from_chars(line.data(), line.data() + line.size(), expected);
      if (r.ec != std::errc{} || r.ptr != line.data() + line.size() || expected == 0) {
        return failed(list, Status::invalid_input, reader.line());
      }
      n = reader.next(line);
    }

    while (n == LineReader::Next::data) {
      const std::size_t first_line = reader.line();
      if (has_header && list.num_segments() == expected) {
        return failed(list, Status::invalid_input, first_line);  // more segments than the header says
      }
      std::array<real_type, 4> p0{};
      std::array<real_type, 4> p1{};
      if (!parse_numbers(line, p0)) {
        return failed(list, Status::invalid_input, first_line);
      }
      n = reader.next(line);
      if (n != LineReader::Next::data) {
        return failed(list, n == LineReader::Next::end ? Status::invalid_input : status_of(n), reader.line());
      }
      if (!parse_numbers(line, p1)) {
        return failed(list, Status::invalid_input, reader.line());
      }
      const G1Result g = build_G1({ p0[0], p0[1], p0[2] }, { p1[0], p1[1], p1[2] });
      if (!g.ok()) {
        return failed(list, g.status, first_line);
      }
      const ClothoidCurve &c = g.curve;
      const real_type error  = std::max(std::abs(p0[3] - c.kappa_begin()), std::abs(p1[3] - c.kappa_end()));
      if (!(error * c.length() <= options.tolerance)) {
        return failed(list, Status::out_of_range, first_line);
      }
      if (const Status st = list.push_back(c); st != Status::ok) {
        return failed(list, st, first_line);
      }
      n = reader.next(line);
    }
    if (n != LineReader::Next::end) {
      return failed(list, status_of(n), reader.line());
    }
    if (has_header && list.num_segments() != expected) {
      return failed(list, Status::invalid_input, 0);
    }
    return {};
  }

  // -- Table of the parameters ----------------------------------------------------------------------------------------

  Status export_table(std::ostream &out, const ClothoidListBase &list) {
    if (!out.good()) {
      return Status::io_error;
    }
    out << table_header << '\n';
    for (std::size_t i = 0; i < list.num_segments(); ++i) {
      const ClothoidCurve &c = list.segment(i);
      write_numbers(out, { c.x_begin(), c.y_begin(), c.theta_begin(), c.kappa_begin(), c.dkappa(), c.length() });
    }
    return stream_status(out);
  }

  LoadResult import_table(std::istream &in, ClothoidListBase &list) {
    list.clear();
    if (!in.good()) {
      return failed(list, Status::io_error, 0);
    }
    LineReader reader(in);
    std::string_view line;
    LineReader::Next n = reader.next(line);
    if (n != LineReader::Next::data) {
      return failed(list, n == LineReader::Next::end ? Status::invalid_input : status_of(n), reader.line());
    }
    if (!same_words(line, table_header)) {
      return failed(list, Status::invalid_input, reader.line());
    }
    while ((n = reader.next(line)) == LineReader::Next::data) {
      std::array<real_type, 6> v{};
      if (!parse_numbers(line, v) ||
          !std::all_of(v.begin(),
                       v.end(),
                       [](real_type x) {
                         return std::isfinite(x);
                       }) ||
          v[5] < 0) {
        return failed(list, Status::invalid_input, reader.line());
      }
      if (const Status st = list.push_back(ClothoidCurve({ v[0], v[1], v[2], v[3] }, v[4], v[5])); st != Status::ok) {
        return failed(list, st, reader.line());
      }
    }
    if (n != LineReader::Next::end) {
      return failed(list, status_of(n), reader.line());
    }
    return {};
  }

}  // namespace clothoids
