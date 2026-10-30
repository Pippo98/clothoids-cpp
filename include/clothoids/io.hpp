/// @file
/// @brief Reading and writing clothoid lists as text.
///
/// Not included by clothoids.hpp: the rest of the library does no I/O, and this header brings in `<iosfwd>`.
#pragma once

#include <cstddef>
#include <iosfwd>

#include "clothoids/config.hpp"
#include "clothoids/fwd.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  /// @defgroup io Files
  /// @brief Clothoid lists as text, in two formats.
  ///
  /// The format of save() and load() is that of `ClothoidList::save` and `ClothoidList::load` of the original library
  /// (ebertolazzi/Clothoids), so that files go both ways between the two libraries. Each segment is two lines, the
  /// state `x y theta kappa` at its start and at its end:
  ///
  /// @verbatim
  ///   # x y theta kappa
  ///   # segment n.1
  ///   0       0       0.3     0.12
  ///   1.9     1.1     -0.4    -0.27
  ///   # segment n.2
  ///   ...
  ///   # EOF
  /// @endverbatim
  ///
  /// load() rebuilds each segment with build_G1() from its end points and angles, and checks the curvatures against
  /// those in the file. The file can start with a header, the line `CLOTHOID_LIST` followed by the number of segments.
  ///
  /// The table of export_table() and import_table() holds the parameters of each segment, one per line, so the list
  /// is read back exactly:
  ///
  /// @verbatim
  ///   x	y	theta0	kappa0	dkappa	L
  ///   0	0	0.3	0.12	-0.08	2.3
  ///   ...
  /// @endverbatim
  ///
  /// In both formats the readers skip empty lines and the lines starting with `#`, and the numbers are separated by
  /// spaces or tabs. The numbers are written in the shortest form that reads back to the same double and read in the
  /// same way, whatever the locale. Whether a list is closed is not stored: a list read back is open.
  ///
  /// These functions do not allocate and do not throw themselves; an exception enabled on the stream (with
  /// `exceptions()`) or thrown by the stream buffer propagates to the caller.
  /// @{

  /// @brief Options of load().
  struct LoadOptions {
    /// Largest error allowed on the curvatures of the file: |kappa - kappa_file| L at both ends of each segment.
    real_type tolerance{ 1e-8 };
  };

  /// @brief Result of load() and import_table().
  struct LoadResult {
    /// Status::io_error when the stream fails, Status::invalid_input for a line that cannot be read, a header that
    /// does not match the segments or a segment with a negative or infinite length, Status::out_of_range when a
    /// curvature differs from the file by more than the tolerance, the status of build_G1() when it fails, or that of
    /// push_back() when the list is full.
    Status status{ Status::ok };
    std::size_t line{ 0 };  ///< Line of the error, counted from 1; 0 when there is none or it is not on one line.

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;
  };

  /// @brief Writes a list in the format of the original library.
  /// @param out The stream.
  /// @param list The list.
  /// @return Status::io_error when the stream fails.
  [[nodiscard]] Status save(std::ostream &out, const ClothoidListBase &list);

  /// @brief Reads a list written by save() or by the original library, replacing the segments of @p list.
  /// @param in The stream.
  /// @param list The list; on error it is left empty.
  /// @param options Tolerance on the curvatures.
  /// @return See LoadResult.
  [[nodiscard]] LoadResult load(std::istream &in, ClothoidListBase &list, const LoadOptions &options = {});

  /// @brief Writes the parameters of the segments of a list, one segment per line, after a header line.
  /// @param out The stream.
  /// @param list The list.
  /// @return Status::io_error when the stream fails.
  [[nodiscard]] Status export_table(std::ostream &out, const ClothoidListBase &list);

  /// @brief Reads a table written by export_table(), replacing the segments of @p list.
  /// @param in The stream.
  /// @param list The list; on error it is left empty.
  /// @return See LoadResult.
  [[nodiscard]] LoadResult import_table(std::istream &in, ClothoidListBase &list);

  /// @}

}  // namespace clothoids
