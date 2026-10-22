# Maple interface to the clothoids library, through its C interface
# (bindings/c/include/clothoids_c.h, built with -DCLOTHOIDS_BUILD_C_API=ON)
# and define_external. Nothing is computed here: every procedure calls the
# library.
#
#   read "Clothoids.mpl":
#   Clothoids:-SetLibrary("/path/to/libclothoids_c.so"):  # .dylib, .dll
#   with(Clothoids):
#
# A clothoid is the list [x0, y0, theta0, kappa0, dkappa, L], a list of
# clothoids is a Maple list of them, a curve state is [x, y, theta, kappa].
# A failure raises an error with the status of the library.

Clothoids := module()
  description "G2 clothoids, G2 Hermite interpolation and G2 clothoid splines";
  option package;
  export SetLibrary, StatusName, Fresnel, GeneralizedFresnel, G1, G2_3arc,
         G2_2arc, G2_CLC, SplineAngles, SplineAnglesCyclic,
         SplineAnglesOptimal, ListG1, ListG2, ListG2Kappa, ListG2Cyclic,
         ListG2Optimal, ListEval, ListLength;
  local lib, ext, statusNames, targetNames, Init, Check, Floats, Unflatten,
        Flatten, TargetCode, ListOutput;

  lib := "libclothoids_c";
  ext := table();

  statusNames := ["ok", "invalid_input", "not_converged", "singular",
                  "out_of_range", "capacity_exceeded", "out_of_memory"];
  targetNames := ["min_end_dkappa", "min_end_lengths", "min_length",
                  "min_kappa2", "min_dkappa2", "min_jerk2"];

  # Path of the shared library with the C interface.
  SetLibrary := proc(path::string)
    lib := path;
    ext := table();
    NULL
  end proc;

  StatusName := proc(status::integer)
    if 0 <= status and status < nops(statusNames) then
      statusNames[status + 1]
    else
      "unknown"
    end if
  end proc;

  # The external functions, defined on the first call.
  Init := proc()
    if assigned(ext["fresnel_cs"]) then
      return NULL
    end if;
    ext["fresnel_cs"] := define_external('clothoids_fresnel_cs',
      'arg_x'::float[8], 'arg_cs'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["generalized_fresnel"] := define_external(
      'clothoids_generalized_fresnel', 'arg_nk'::integer[4],
      'arg_a'::float[8], 'arg_b'::float[8], 'arg_c'::float[8],
      'arg_C'::ARRAY(datatype = float[8]), 'arg_S'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["G1"] := define_external('clothoids_build_G1',
      'arg_x0'::float[8], 'arg_y0'::float[8], 'arg_theta0'::float[8],
      'arg_x1'::float[8], 'arg_y1'::float[8], 'arg_theta1'::float[8],
      'arg_clothoid'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["G2_3arc"] := define_external('clothoids_G2_3arc',
      'arg_p0'::ARRAY(datatype = float[8]), 'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["G2_2arc"] := define_external('clothoids_G2_2arc',
      'arg_p0'::ARRAY(datatype = float[8]), 'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["G2_CLC"] := define_external('clothoids_G2_CLC',
      'arg_p0'::ARRAY(datatype = float[8]), 'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["spline_angles"] := define_external('clothoids_spline_angles',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta_init'::float[8],
      'arg_theta_end'::float[8], 'arg_theta'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["spline_angles_cyclic"] := define_external(
      'clothoids_spline_angles_cyclic', 'arg_npts'::integer[4],
      'arg_x'::ARRAY(datatype = float[8]), 'arg_y'::ARRAY(datatype = float[8]),
      'arg_theta'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["spline_angles_optimal"] := define_external(
      'clothoids_spline_angles_optimal', 'arg_npts'::integer[4],
      'arg_x'::ARRAY(datatype = float[8]), 'arg_y'::ARRAY(datatype = float[8]),
      'arg_target'::integer[4], 'arg_theta'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G1"] := define_external('clothoids_list_G1',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta'::ARRAY(datatype = float[8]),
      'arg_capacity'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G1_guess"] := define_external('clothoids_list_G1_guess',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G2"] := define_external('clothoids_list_G2',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta_init'::float[8],
      'arg_theta_end'::float[8], 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G2_kappa"] := define_external('clothoids_list_G2_kappa',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta_init'::float[8],
      'arg_kappa_init'::float[8], 'arg_theta_end'::float[8],
      'arg_kappa_end'::float[8], 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G2_cyclic"] := define_external('clothoids_list_G2_cyclic',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G2_optimal"] := define_external('clothoids_list_G2_optimal',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_target'::integer[4],
      'arg_capacity'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_eval"] := define_external('clothoids_list_eval',
      'arg_nseg'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_closed'::integer[4], 'arg_ns'::integer[4],
      'arg_s'::ARRAY(datatype = float[8]), 'arg_offset'::float[8],
      'arg_xs'::ARRAY(datatype = float[8]), 'arg_ys'::ARRAY(datatype = float[8]),
      'arg_thetas'::ARRAY(datatype = float[8]),
      'arg_kappas'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    NULL
  end proc;

  Check := proc(status::integer, name::string)
    if status <> 0 then
      error "%1 failed: %2", name, StatusName(status)
    end if;
    NULL
  end proc;

  # Hardware float array with the values of the list v.
  Floats := proc(v::list(realcons))
    Array(1 .. max(1, nops(v)), map(evalf, v), datatype = float[8])
  end proc;

  # [x0, y0, theta0, kappa0, dkappa, L, ...] -> list of n clothoids
  Unflatten := proc(a, n::nonnegint)
    local i, j;
    [seq([seq(a[6 * (i - 1) + j], j = 1 .. 6)], i = 1 .. n)]
  end proc;

  Flatten := proc(P::list(list(realcons)))
    Floats(map(op, P))
  end proc;

  TargetCode := proc(target::string)
    local k;
    if not member(target, targetNames, 'k') then
      error "unknown target %1, one of %2", target, targetNames
    end if;
    k - 1
  end proc;

  # Call a list builder f(..., capacity, clothoids, nseg) and return the list.
  ListOutput := proc(name::string, capacity::posint, f)
    local out, nseg;
    out  := Array(1 .. 6 * capacity, datatype = float[8]);
    nseg := Array(1 .. 1, datatype = integer[4]);
    Check(f(capacity, out, nseg), name);
    Unflatten(out, nseg[1])
  end proc;

  # [C(x), S(x)]
  Fresnel := proc(x::realcons)
    local cs;
    Init();
    cs := Array(1 .. 2, datatype = float[8]);
    Check(ext["fresnel_cs"](evalf(x), cs), "Fresnel");
    [cs[1], cs[2]]
  end proc;

  # [[X_0, .., X_{nk-1}], [Y_0, .., Y_{nk-1}]],
  # X_k = int_0^1 t^k cos(a/2 t^2 + b t + c) dt
  GeneralizedFresnel := proc(nk::posint, a::realcons, b::realcons,
                             c::realcons)
    local C, S;
    Init();
    C := Array(1 .. nk, datatype = float[8]);
    S := Array(1 .. nk, datatype = float[8]);
    Check(ext["generalized_fresnel"](nk, evalf(a), evalf(b), evalf(c), C, S),
          "GeneralizedFresnel");
    [convert(C, list), convert(S, list)]
  end proc;

  # G1 Hermite interpolation: one clothoid.
  G1 := proc(x0::realcons, y0::realcons, theta0::realcons, x1::realcons,
             y1::realcons, theta1::realcons)
    local c;
    Init();
    c := Array(1 .. 6, datatype = float[8]);
    Check(ext["G1"](evalf(x0), evalf(y0), evalf(theta0), evalf(x1),
                    evalf(y1), evalf(theta1), c), "G1");
    convert(c, list)
  end proc;

  # G2 Hermite interpolation between the curve states p0 and p1.
  G2_3arc := proc(p0::list(realcons), p1::list(realcons))
    local out;
    Init();
    out := Array(1 .. 18, datatype = float[8]);
    Check(ext["G2_3arc"](Floats(p0), Floats(p1), out), "G2_3arc");
    Unflatten(out, 3)
  end proc;

  G2_2arc := proc(p0::list(realcons), p1::list(realcons))
    local out;
    Init();
    out := Array(1 .. 12, datatype = float[8]);
    Check(ext["G2_2arc"](Floats(p0), Floats(p1), out), "G2_2arc");
    Unflatten(out, 2)
  end proc;

  G2_CLC := proc(p0::list(realcons), p1::list(realcons))
    local out;
    Init();
    out := Array(1 .. 18, datatype = float[8]);
    Check(ext["G2_CLC"](Floats(p0), Floats(p1), out), "G2_CLC");
    Unflatten(out, 3)
  end proc;

  # Angles of the G2 spline through the points (x[i], y[i]).
  SplineAngles := proc(x::list(realcons), y::list(realcons),
                       theta_init::realcons, theta_end::realcons)
    local n, theta;
    Init();
    n     := nops(x);
    theta := Array(1 .. n, datatype = float[8]);
    Check(ext["spline_angles"](n, Floats(x), Floats(y), evalf(theta_init),
                               evalf(theta_end), theta), "SplineAngles");
    convert(theta, list)
  end proc;

  SplineAnglesCyclic := proc(x::list(realcons), y::list(realcons))
    local n, theta;
    Init();
    n     := nops(x);
    theta := Array(1 .. n, datatype = float[8]);
    Check(ext["spline_angles_cyclic"](n, Floats(x), Floats(y), theta),
          "SplineAnglesCyclic");
    convert(theta, list)
  end proc;

  # target: "min_end_dkappa", "min_end_lengths", "min_length", "min_kappa2",
  # "min_dkappa2" or "min_jerk2".
  SplineAnglesOptimal := proc(x::list(realcons), y::list(realcons),
                              target::string)
    local n, theta;
    Init();
    n     := nops(x);
    theta := Array(1 .. n, datatype = float[8]);
    Check(ext["spline_angles_optimal"](n, Floats(x), Floats(y),
                                       TargetCode(target), theta),
          "SplineAnglesOptimal");
    convert(theta, list)
  end proc;

  # G1 list; without theta the angles are guessed.
  ListG1 := proc(x::list(realcons), y::list(realcons),
                 theta::list(realcons) := [])
    local n, X, Y, T;
    Init();
    n := nops(x);
    X := Floats(x);
    Y := Floats(y);
    if nops(theta) > 0 then
      T := Floats(theta);
      ListOutput("ListG1", max(1, n - 1),
                 (cap, out, nseg) -> ext["list_G1"](n, X, Y, T, cap, out, nseg))
    else
      ListOutput("ListG1", max(1, n - 1),
                 (cap, out, nseg) -> ext["list_G1_guess"](n, X, Y, cap, out, nseg))
    end if
  end proc;

  ListG2 := proc(x::list(realcons), y::list(realcons), theta_init::realcons,
                 theta_end::realcons)
    local n, X, Y, a, b;
    Init();
    n := nops(x);
    X := Floats(x);
    Y := Floats(y);
    a := evalf(theta_init);
    b := evalf(theta_end);
    ListOutput("ListG2", max(1, n - 1),
               (cap, out, nseg) -> ext["list_G2"](n, X, Y, a, b, cap, out, nseg))
  end proc;

  ListG2Kappa := proc(x::list(realcons), y::list(realcons),
                      theta_init::realcons, kappa_init::realcons,
                      theta_end::realcons, kappa_end::realcons)
    local n, X, Y, a, ka, b, kb;
    Init();
    n  := nops(x);
    X  := Floats(x);
    Y  := Floats(y);
    a  := evalf(theta_init);
    ka := evalf(kappa_init);
    b  := evalf(theta_end);
    kb := evalf(kappa_end);
    ListOutput("ListG2Kappa", n + 3,
               (cap, out, nseg) -> ext["list_G2_kappa"](n, X, Y, a, ka, b, kb,
                                                       cap, out, nseg))
  end proc;

  ListG2Cyclic := proc(x::list(realcons), y::list(realcons))
    local n, X, Y;
    Init();
    n := nops(x);
    X := Floats(x);
    Y := Floats(y);
    ListOutput("ListG2Cyclic", max(1, n - 1),
               (cap, out, nseg) -> ext["list_G2_cyclic"](n, X, Y, cap, out, nseg))
  end proc;

  ListG2Optimal := proc(x::list(realcons), y::list(realcons), target::string)
    local n, X, Y, t;
    Init();
    n := nops(x);
    X := Floats(x);
    Y := Floats(y);
    t := TargetCode(target);
    ListOutput("ListG2Optimal", max(1, n - 1),
               (cap, out, nseg) -> ext["list_G2_optimal"](n, X, Y, t, cap, out,
                                                         nseg))
  end proc;

  # [xs, ys, thetas, kappas] of the list P at the abscissae s; with offset the
  # points are on the ISO offset curve, closed = true wraps the abscissae.
  ListEval := proc(P::list(list(realcons)), s::list(realcons),
                   {offset::realcons := 0, closed::truefalse := false})
    local ns, xs, ys, th, k;
    Init();
    ns := nops(s);
    xs := Array(1 .. max(1, ns), datatype = float[8]);
    ys := Array(1 .. max(1, ns), datatype = float[8]);
    th := Array(1 .. max(1, ns), datatype = float[8]);
    k  := Array(1 .. max(1, ns), datatype = float[8]);
    Check(ext["list_eval"](nops(P), Flatten(P), `if`(closed, 1, 0), ns,
                           Floats(s), evalf(offset), xs, ys, th, k),
          "ListEval");
    [convert(xs, list)[1 .. ns], convert(ys, list)[1 .. ns],
     convert(th, list)[1 .. ns], convert(k, list)[1 .. ns]]
  end proc;

  ListLength := proc(P::list(list(realcons)))
    local c;
    add(c[6], c in P)
  end proc;

end module:
