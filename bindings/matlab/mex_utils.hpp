// Helpers of the MEX files: errors, arguments, outputs, object handles and command tables. Only the C MEX API is used,
// so the MEX files build with MATLAB (matlab_add_mex in CMake) and with Octave (mkoctfile --mex).
//
// The method of the original Clothoids toolbox: one MEX file per class, called as NameMexWrapper(command, args...).
// The command is looked up in a table of {name, handler, usage} entries and the handler gets the arguments of the call
// unchanged: prhs[0] is the command and, for the commands on an object, prhs[1] is the handle of the object. The
// objects live in the MEX file, MATLAB holds their handles inside a classdef (CurveBase.m and its subclasses).
//
// mexErrMsgIdAndTxt does not return: the handlers raise errors before creating C++ objects with a destructor or after
// destroying them, and take their temporary memory from the MEX API, which MATLAB releases on error. The error
// identifiers are clothoids:argument for a wrong call, clothoids:invalid_input for data that break a precondition and
// clothoids:<status> when the library fails (e.g. clothoids:not_converged).
#pragma once

#include <mex.h>

#include <cmath>
#include <cstdarg>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <span>
#include <string_view>
#include <unordered_map>
#include <utility>

#include "clothoids/types.hpp"

namespace {

  // -- Errors ---------------------------------------------------------------------------------------------------------

  // Class and command being executed, e.g. "ClothoidList.build_G2": the prefix of the error messages.
  char current_command[96] = "";

  // Usage of the command being executed, appended to the messages of a wrong call.
  std::string_view current_usage;

  // Raises the MATLAB error clothoids:<id> with a printf-style message; does not return.
  [[noreturn]] inline void raise(std::string_view id, const char *fmt, ...) {
    char text[4096];
    va_list args;
    va_start(args, fmt);
    std::vsnprintf(text, sizeof(text), fmt, args);
    va_end(args);
    char identifier[64];
    std::snprintf(identifier, sizeof(identifier), "clothoids:%.*s", static_cast<int>(id.size()), id.data());
    mexErrMsgIdAndTxt(identifier, "%s: %s", current_command, text);
    std::abort();  // not reached: mexErrMsgIdAndTxt does not return
  }

  // Raises clothoids:argument for a call that does not match the usage of the command.
  [[noreturn]] inline void raise_usage(const char *what) {
    raise("argument", "%s, usage: %.*s", what, static_cast<int>(current_usage.size()), current_usage.data());
  }

  // Raises clothoids:<status> when the library failed.
  inline void check(clothoids::Status s) {
    if (s != clothoids::Status::ok) {
      const std::string_view name = clothoids::to_string(s);
      raise(name, "failed with status %.*s", static_cast<int>(name.size()), name.data());
    }
  }

  // Raises clothoids:invalid_input when a precondition does not hold.
  inline void require(bool condition, const char *what) {
    if (!condition) {
      raise("invalid_input", "%s", what);
    }
  }

  // -- Arguments ------------------------------------------------------------------------------------------------------

  // Checks the number of outputs and inputs; the inputs are counted as in prhs, with the command and the handle.
  inline void check_call(int nlhs, int nrhs, int max_outputs, int min_inputs, int max_inputs) {
    if (nrhs < min_inputs || nrhs > max_inputs) {
      raise_usage("wrong number of arguments");
    }
    if (nlhs > max_outputs) {
      raise_usage("too many outputs");
    }
  }

  inline bool is_real_double(const mxArray *a) {
    return mxIsDouble(a) && !mxIsComplex(a) && !mxIsSparse(a);
  }

  // A real scalar of any numeric or logical class.
  inline double get_scalar(const mxArray *a, const char *name) {
    if (!(mxIsNumeric(a) || mxIsLogical(a)) || mxIsComplex(a) || mxGetNumberOfElements(a) != 1) {
      raise("argument", "%s must be a real scalar", name);
    }
    return mxGetScalar(a);
  }

  // An integer >= min_value, e.g. a 1-based index.
  inline std::size_t get_integer(const mxArray *a, const char *name, std::size_t min_value) {
    const double v = get_scalar(a, name);
    if (!(v >= static_cast<double>(min_value) && v <= 0x1p53) || v != std::floor(v)) {
      raise("argument", "%s must be an integer >= %zu", name, min_value);
    }
    return static_cast<std::size_t>(v);
  }

  // The elements of a real double array of any size, in column major order.
  inline std::span<const double> get_array(const mxArray *a, const char *name) {
    if (!is_real_double(a)) {
      raise("argument", "%s must be a real double array", name);
    }
    return { static_cast<const double *>(mxGetData(a)), mxGetNumberOfElements(a) };
  }

  // A short char array, such as the name of an option.
  struct ShortString {
    char text[64]{};

    [[nodiscard]] std::string_view view() const {
      return text;
    }
  };

  inline ShortString get_string(const mxArray *a, const char *name) {
    if (!mxIsChar(a)) {
      raise("argument", "%s must be a char array", name);
    }
    ShortString s;
    mxGetString(a, s.text, sizeof(s.text));  // a truncated text matches no name
    return s;
  }

  // -- Outputs --------------------------------------------------------------------------------------------------------

  inline mxArray *new_scalar(double v) {
    return mxCreateDoubleScalar(v);
  }

  // Real m x n matrix; data points to its elements, in column major order.
  inline mxArray *new_matrix(std::size_t m, std::size_t n, double *&data) {
    mxArray *a = mxCreateDoubleMatrix(m, n, mxREAL);
    data       = static_cast<double *>(mxGetData(a));
    return a;
  }

  // Real matrix with the size of another one.
  inline mxArray *new_matrix_like(const mxArray *shape, double *&data) {
    return new_matrix(mxGetM(shape), mxGetN(shape), data);
  }

  // Values returned as a row vector to a single output, or one per output.
  inline void set_values(int nlhs, mxArray *plhs[], std::span<const double> values) {
    if (nlhs <= 1) {
      double *row = nullptr;
      plhs[0]     = new_matrix(1, values.size(), row);
      std::memcpy(row, values.data(), values.size() * sizeof(double));
      return;
    }
    if (static_cast<std::size_t>(nlhs) > values.size()) {
      raise_usage("too many outputs");
    }
    for (int i = 0; i < nlhs; ++i) {
      plhs[i] = new_scalar(values[static_cast<std::size_t>(i)]);
    }
  }

  // -- Objects --------------------------------------------------------------------------------------------------------

  // The objects of one class owned by a MEX file, addressed by uint64 handles that are never reused: an unknown or
  // deleted handle is an error, not a dangling pointer. The MEX file stays locked in memory while it owns objects, so
  // that `clear mex` cannot invalidate the handles held by MATLAB.
  template <typename T>
  class ObjectTable {
   public:
    // Takes an object and returns its handle.
    mxArray *add(T &&object) {
      mxArray *handle        = mxCreateNumericMatrix(1, 1, mxUINT64_CLASS, mxREAL);
      const std::uint64_t id = m_next++;
      std::memcpy(mxGetData(handle), &id, sizeof(id));
      m_objects.emplace(id, std::move(object));
      mexLock();
      return handle;
    }

    // The object of a handle.
    T &get(const mxArray *handle) {
      const auto it = m_objects.find(id(handle));
      if (it == m_objects.end()) {
        raise("argument", "the object was deleted or does not exist");
      }
      return it->second;
    }

    // Destroys the object of a handle.
    void remove(const mxArray *handle) {
      if (m_objects.erase(id(handle)) == 0) {
        raise("argument", "the object was deleted or does not exist");
      }
      mexUnlock();
    }

   private:
    static std::uint64_t id(const mxArray *handle) {
      if (mxGetClassID(handle) != mxUINT64_CLASS || mxIsComplex(handle) || mxGetNumberOfElements(handle) != 1) {
        raise("argument", "the object handle must be a uint64 scalar");
      }
      std::uint64_t v = 0;
      std::memcpy(&v, mxGetData(handle), sizeof(v));
      return v;
    }

    std::unordered_map<std::uint64_t, T> m_objects;
    std::uint64_t m_next{ 1 };
  };

  // The objects of class T owned by this MEX file.
  template <typename T>
  ObjectTable<T> &objects() {
    static ObjectTable<T> table;
    return table;
  }

  // The object of a command: its handle is prhs[1].
  template <typename T>
  T &object(int nrhs, const mxArray *prhs[]) {
    if (nrhs < 2) {
      raise_usage("missing object");
    }
    return objects<T>().get(prhs[1]);
  }

  // -- Commands -------------------------------------------------------------------------------------------------------

  using Handler = void (*)(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);

  // A function exported to MATLAB: NameMexWrapper(name, args...) calls handler.
  struct Command {
    std::string_view name;
    Handler handler;
    std::string_view usage;  // e.g. "[x, y] = obj.eval(s [, offset])"
  };

  // Calls the command named by prhs[0], looked up in the tables of the MEX file of class_name.
  inline void dispatch(const char *class_name,
                       std::initializer_list<std::span<const Command>> tables,
                       int nlhs,
                       mxArray *plhs[],
                       int nrhs,
                       const mxArray *prhs[]) {
    char name[64] = "";
    if (nrhs > 0 && mxIsChar(prhs[0])) {
      mxGetString(prhs[0], name, sizeof(name));
    }
    for (std::span<const Command> table : tables) {
      for (const Command &c : table) {
        if (c.name == name) {
          std::snprintf(current_command, sizeof(current_command), "%s.%s", class_name, name);
          current_usage = c.usage;
          c.handler(nlhs, plhs, nrhs, prhs);
          return;
        }
      }
    }
    char list[2048]  = "";
    std::size_t used = 0;
    for (std::span<const Command> table : tables) {
      for (const Command &c : table) {
        if (used < sizeof(list)) {
          used += static_cast<std::size_t>(
              std::snprintf(list + used, sizeof(list) - used, " %.*s", static_cast<int>(c.name.size()), c.name.data()));
        }
      }
    }
    std::snprintf(current_command, sizeof(current_command), "%sMexWrapper", class_name);
    raise("argument", "unknown command '%s', the commands are:%s", name, list);
  }

}  // namespace
