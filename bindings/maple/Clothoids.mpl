# Maple interface to the clothoids library, through its C interface
# (bindings/c/include/clothoids_c.h, built with -DCLOTHOIDS_BUILD_C_API=ON)
# and define_external. Nothing is computed here: every procedure calls the
# library.
#
# The build saves the package as a toolbox, with the C library next to it:
#   <build>/bindings/maple/toolbox/Clothoids/lib/Clothoids.mla
# Copied (or installed) to ~/maple/toolbox, it is loaded by
#   with(Clothoids):
# and ?Clothoids shows its help pages (bindings/maple/help).
# This file can also be read as it is, with the path of the library:
#   read "Clothoids.mpl":
#   Clothoids:-SetLibrary("/path/to/libclothoids_c.so"):  # .dylib, .dll
#   with(Clothoids):
#
# A clothoid is the list [x0, y0, theta0, kappa0, dkappa, L], a list of
# clothoids is a Maple list of them, a curve state is [x, y, theta, kappa].
# A closest point is [x, y, s, t, distance, segment, orthogonal], see
# ClosestPoint; segments are numbered from 1.
# A failure raises an error with the status of the library.

Clothoids := module()
  description "G2 clothoids: Hermite interpolation, splines, evaluation and closest points";
  option package;
  export SetLibrary, StatusName, Fresnel, GeneralizedFresnel, G1, G1_D, G1_DD,
         G2_3Clothoids, G2_2Clothoids, G2_CLC, Segment, ArcG1, Arc3P, Biarc, Biarc3P,
         ListBiarc, ListPolyline, ListPolylineApprox, Dubins, Dubins3P, DubinsRoute,
         ReedsShepp, ReedsSheppLength, ReedsSheppToPoint, ReedsSheppLengthToPoint, ReedsSheppPose, SplineAngles, SplineAnglesCyclic,
         SplineAnglesOptimal, SplineAdjoint, SplineAdjointCyclic,
         ListG1, ListG2, ListG2Kappa, ListG2Cyclic,
         ListG2Optimal, ListFromCurvature, ListFromNodes, ListEval, ListLength,
         ListBoundingBox, ListSample, ListTrim, ListJointGaps, ClosestPoint,
         ListClosestPoint, ListClosestPointInRange, ListClosestPointInSRange,
         Intersect, ListIntersect, Collision, ListCollision, ListSave, ListLoad,
         ListExportTable, ListImportTable;
  local lib, ext, statusNames, targetNames, ModuleLoad, Init, Check, Floats,
        Unflatten, Flatten, TargetCode, ListOutput, ClosestOutput, ReadFile,
        ConventionCode, IntersectOutput, PoseArray, PointArray;

  lib := "libclothoids_c";
  ext := table();

  # Called when the package is loaded from its archive: the C library is in
  # the same folder (the lib folder of the toolbox).
  ModuleLoad := proc()
    local entry, dir, name;
    for entry in [libname] do
      dir := `if`(FileTools:-IsDirectory(entry), entry,
                  FileTools:-ParentDirectory(entry));
      if FileTools:-Exists(cat(dir, "/Clothoids.mla")) then
        for name in ["libclothoids_c.dylib", "libclothoids_c.so",
                     "clothoids_c.dll", "libclothoids_c.dll"] do
          if FileTools:-Exists(cat(dir, "/", name)) then
            SetLibrary(cat(dir, "/", name));
            return NULL
          end if
        end do
      end if
    end do;
    NULL
  end proc;

  statusNames := ["ok", "invalid_input", "not_converged", "singular",
                  "out_of_range", "capacity_exceeded", "out_of_memory",
                  "io_error"];
  targetNames := ["min_end_dkappa", "min_end_lengths", "min_length",
                  "min_kappa2", "min_dkappa2", "min_jerk2"];

  # Path of the shared library with the C interface.
  SetLibrary := proc(path::string)
    description "use the C library libclothoids_c at path";
    lib := path;
    ext := table();
    NULL
  end proc;

  StatusName := proc(status::integer)
    description "name of a status code of the library";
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
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoid'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["G1_D"] := define_external('clothoids_build_G1_D',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoid'::ARRAY(datatype = float[8]),
      'arg_derivatives'::ARRAY(datatype = float[8]),
      'arg_point_derivatives'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["G1_DD"] := define_external('clothoids_build_G1_DD',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoid'::ARRAY(datatype = float[8]),
      'arg_derivatives'::ARRAY(datatype = float[8]),
      'arg_second_derivatives'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["G2_3arc"] := define_external('clothoids_build_G2_3clothoids',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["G2_2arc"] := define_external('clothoids_build_G2_2clothoids',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["G2_CLC"] := define_external('clothoids_build_G2_CLC',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["segment"] := define_external('clothoids_build_segment',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoid'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["arc_G1"] := define_external('clothoids_build_arc_G1',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoid'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["arc_3P"] := define_external('clothoids_build_arc_3P',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_p2'::ARRAY(datatype = float[8]),
      'arg_clothoid'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["biarc"] := define_external('clothoids_build_biarc',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["biarc_3P"] := define_external('clothoids_build_biarc_3P',
      'arg_p0'::ARRAY(datatype = float[8]),
      'arg_p1'::ARRAY(datatype = float[8]),
      'arg_p2'::ARRAY(datatype = float[8]),
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_biarc"] := define_external('clothoids_list_build_biarc_G1',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta'::ARRAY(datatype = float[8]),
      'arg_capacity'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_biarc_guess"] := define_external('clothoids_list_build_biarc_G1_guess',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_polyline"] := define_external('clothoids_list_build_polyline',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_polyline_approx"] := define_external('clothoids_list_build_polyline_approx',
      'arg_nseg'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_tolerance'::float[8], 'arg_capacity'::integer[4],
      'arg_polyline'::ARRAY(datatype = float[8]),
      'arg_nseg_polyline'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["reeds_shepp"] := define_external('clothoids_build_reeds_shepp',
      'arg_start'::ARRAY(datatype = float[8]),
      'arg_goal'::ARRAY(datatype = float[8]),
      'arg_k_max'::float[8],
      'arg_method'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_reverse'::ARRAY(datatype = integer[4]),
      'arg_count'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["reeds_shepp_length"] := define_external('clothoids_reeds_shepp_length',
      'arg_start'::ARRAY(datatype = float[8]),
      'arg_n'::integer[4],
      'arg_x1'::ARRAY(datatype = float[8]),
      'arg_y1'::ARRAY(datatype = float[8]),
      'arg_theta1'::ARRAY(datatype = float[8]),
      'arg_k_max'::float[8],
      'arg_method'::integer[4],
      'arg_lengths'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["reeds_shepp_to_point"] := define_external('clothoids_build_reeds_shepp_to_point',
      'arg_start'::ARRAY(datatype = float[8]),
      'arg_point'::ARRAY(datatype = float[8]),
      'arg_k_max'::float[8],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_reverse'::ARRAY(datatype = integer[4]),
      'arg_count'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["reeds_shepp_length_to_point"] := define_external('clothoids_reeds_shepp_length_to_point',
      'arg_start'::ARRAY(datatype = float[8]),
      'arg_n'::integer[4],
      'arg_x1'::ARRAY(datatype = float[8]),
      'arg_y1'::ARRAY(datatype = float[8]),
      'arg_k_max'::float[8],
      'arg_lengths'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["dubins"] := define_external('clothoids_build_dubins',
      'arg_start'::ARRAY(datatype = float[8]),
      'arg_goal'::ARRAY(datatype = float[8]),
      'arg_k_max'::float[8],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_type'::ARRAY(datatype = integer[4]),
      'arg_gradient'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["dubins_3p"] := define_external('clothoids_build_dubins_3p',
      'arg_start'::ARRAY(datatype = float[8]),
      'arg_middle'::ARRAY(datatype = float[8]),
      'arg_goal'::ARRAY(datatype = float[8]),
      'arg_k_max'::float[8],
      'arg_method'::integer[4],
      'arg_tolerance'::float[8],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_types'::ARRAY(datatype = integer[4]),
      'arg_evaluations'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_dubins_route"] := define_external('clothoids_list_build_dubins_route',
      'arg_npts'::integer[4],
      'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]),
      'arg_theta_init'::float[8],
      'arg_theta_end'::float[8],
      'arg_k_max'::float[8],
      'arg_method'::integer[4],
      'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["reeds_shepp_pose"] := define_external('clothoids_reeds_shepp_pose',
      'arg_count'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_reverse'::ARRAY(datatype = integer[4]),
      'arg_s'::float[8],
      'arg_pose'::ARRAY(datatype = float[8]),
      'arg_backward'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["spline_angles"] := define_external('clothoids_spline_angles',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta_init'::float[8],
      'arg_theta_end'::float[8], 'arg_theta'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["spline_adjoint"] := define_external('clothoids_spline_adjoint',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta'::ARRAY(datatype = float[8]),
      'arg_gradient'::ARRAY(datatype = float[8]),
      'arg_d_x'::ARRAY(datatype = float[8]), 'arg_d_y'::ARRAY(datatype = float[8]),
      'arg_d_theta_ends'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["spline_adjoint_cyclic"] := define_external('clothoids_spline_adjoint_cyclic',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta'::ARRAY(datatype = float[8]),
      'arg_gradient'::ARRAY(datatype = float[8]),
      'arg_d_x'::ARRAY(datatype = float[8]), 'arg_d_y'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["spline_angles_warm"] := define_external('clothoids_spline_angles_warm',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta_init'::float[8],
      'arg_theta_end'::float[8], 'arg_theta'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["spline_angles_cyclic_warm"] := define_external(
      'clothoids_spline_angles_cyclic_warm', 'arg_npts'::integer[4],
      'arg_x'::ARRAY(datatype = float[8]), 'arg_y'::ARRAY(datatype = float[8]),
      'arg_theta'::ARRAY(datatype = float[8]),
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
    ext["list_G1"] := define_external('clothoids_list_build_G1',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta'::ARRAY(datatype = float[8]),
      'arg_capacity'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G1_guess"] := define_external('clothoids_list_build_G1_guess',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G2"] := define_external('clothoids_list_build_G2',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_theta_init'::float[8],
      'arg_theta_end'::float[8], 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G2_kappa"] := define_external('clothoids_list_build_G2_kappa',
      'arg_npts'::integer[4],
      'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]),
      'arg_begin'::ARRAY(datatype = float[8]),
      'arg_end'::ARRAY(datatype = float[8]),
      'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G2_cyclic"] := define_external('clothoids_list_build_G2_cyclic',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_G2_optimal"] := define_external('clothoids_list_build_G2_optimal',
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
    ext["list_from_curvature"] := define_external('clothoids_list_build_from_curvature',
      'arg_start'::ARRAY(datatype = float[8]),
      'arg_npts'::integer[4],
      'arg_s'::ARRAY(datatype = float[8]),
      'arg_kappa'::ARRAY(datatype = float[8]),
      'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_from_nodes"] := define_external('clothoids_list_build_from_nodes',
      'arg_npts'::integer[4], 'arg_x'::ARRAY(datatype = float[8]),
      'arg_y'::ARRAY(datatype = float[8]), 'arg_s'::ARRAY(datatype = float[8]),
      'arg_theta'::ARRAY(datatype = float[8]),
      'arg_kappa'::ARRAY(datatype = float[8]), 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_trim"] := define_external('clothoids_list_trim',
      'arg_nseg'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_closed'::integer[4], 'arg_s_begin'::float[8], 'arg_s_end'::float[8],
      'arg_capacity'::integer[4], 'arg_part'::ARRAY(datatype = float[8]),
      'arg_nseg_part'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_joint_gaps"] := define_external('clothoids_list_joint_gaps',
      'arg_nseg'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_gaps'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_length"] := define_external('clothoids_list_length',
      'arg_nseg'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_offset'::float[8], 'arg_convention'::integer[4],
      'arg_length'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_bounding_box"] := define_external('clothoids_list_bounding_box',
      'arg_nseg'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_offset'::float[8], 'arg_convention'::integer[4],
      'arg_box'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_sample"] := define_external('clothoids_list_sample',
      'arg_nseg'::integer[4], 'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_offset'::float[8], 'arg_convention'::integer[4],
      'arg_max_angle'::float[8], 'arg_max_length'::float[8],
      'arg_capacity'::integer[4], 'arg_s'::ARRAY(datatype = float[8]),
      'arg_count'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["intersect"] := define_external('clothoids_intersect',
      'arg_clothoid1'::ARRAY(datatype = float[8]),
      'arg_clothoid2'::ARRAY(datatype = float[8]),
      'arg_offset1'::float[8], 'arg_offset2'::float[8],
      'arg_convention'::integer[4], 'arg_capacity'::integer[4],
      'arg_intersections'::ARRAY(datatype = float[8]),
      'arg_count'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_intersect"] := define_external('clothoids_list_intersect',
      'arg_nseg1'::integer[4], 'arg_clothoids1'::ARRAY(datatype = float[8]),
      'arg_closed1'::integer[4], 'arg_nseg2'::integer[4],
      'arg_clothoids2'::ARRAY(datatype = float[8]), 'arg_closed2'::integer[4],
      'arg_offset1'::float[8], 'arg_offset2'::float[8],
      'arg_convention'::integer[4], 'arg_capacity'::integer[4],
      'arg_intersections'::ARRAY(datatype = float[8]),
      'arg_count'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["collision"] := define_external('clothoids_collision',
      'arg_clothoid1'::ARRAY(datatype = float[8]),
      'arg_clothoid2'::ARRAY(datatype = float[8]),
      'arg_offset1'::float[8], 'arg_offset2'::float[8],
      'arg_convention'::integer[4],
      'arg_collide'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_collision"] := define_external('clothoids_list_collision',
      'arg_nseg1'::integer[4], 'arg_clothoids1'::ARRAY(datatype = float[8]),
      'arg_closed1'::integer[4], 'arg_nseg2'::integer[4],
      'arg_clothoids2'::ARRAY(datatype = float[8]), 'arg_closed2'::integer[4],
      'arg_offset1'::float[8], 'arg_offset2'::float[8],
      'arg_convention'::integer[4],
      'arg_collide'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_save"] := define_external('clothoids_list_save',
      'arg_path'::string, 'arg_nseg'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_export_table"] := define_external('clothoids_list_export_table',
      'arg_path'::string, 'arg_nseg'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_load"] := define_external('clothoids_list_load',
      'arg_path'::string, 'arg_tolerance'::float[8], 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'arg_line'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_import_table"] := define_external('clothoids_list_import_table',
      'arg_path'::string, 'arg_capacity'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]),
      'arg_nseg'::ARRAY(datatype = integer[4]),
      'arg_line'::ARRAY(datatype = integer[4]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["closest_point"] := define_external('clothoids_closest_point',
      'arg_clothoid'::ARRAY(datatype = float[8]), 'arg_nq'::integer[4],
      'arg_qx'::ARRAY(datatype = float[8]), 'arg_qy'::ARRAY(datatype = float[8]),
      'arg_offset'::float[8], 'arg_convention'::integer[4],
      'arg_closest'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_closest_point"] := define_external(
      'clothoids_list_closest_point', 'arg_nseg'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]), 'arg_closed'::integer[4],
      'arg_nq'::integer[4], 'arg_qx'::ARRAY(datatype = float[8]),
      'arg_qy'::ARRAY(datatype = float[8]), 'arg_offset'::float[8],
      'arg_convention'::integer[4], 'arg_closest'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_closest_point_in_range"] := define_external(
      'clothoids_list_closest_point_in_range', 'arg_nseg'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]), 'arg_closed'::integer[4],
      'arg_first'::integer[4], 'arg_last'::integer[4], 'arg_nq'::integer[4],
      'arg_qx'::ARRAY(datatype = float[8]), 'arg_qy'::ARRAY(datatype = float[8]),
      'arg_offset'::float[8], 'arg_convention'::integer[4],
      'arg_closest'::ARRAY(datatype = float[8]),
      'RETURN'::integer[4], 'LIB' = lib);
    ext["list_closest_point_in_s_range"] := define_external(
      'clothoids_list_closest_point_in_s_range', 'arg_nseg'::integer[4],
      'arg_clothoids'::ARRAY(datatype = float[8]), 'arg_closed'::integer[4],
      'arg_s_begin'::float[8], 'arg_s_end'::float[8], 'arg_nq'::integer[4],
      'arg_qx'::ARRAY(datatype = float[8]), 'arg_qy'::ARRAY(datatype = float[8]),
      'arg_offset'::float[8], 'arg_convention'::integer[4],
      'arg_closest'::ARRAY(datatype = float[8]),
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

  # A pose [x, y, theta] and a point [x, y] as arrays of the C interface.
  PoseArray := proc(p::list(realcons), name::string)
    if nops(p) <> 3 then
      error "%1 must be a pose [x, y, theta]", name
    end if;
    Floats(p)
  end proc;

  PointArray := proc(p::list(realcons), name::string)
    if nops(p) <> 2 then
      error "%1 must be a point [x, y]", name
    end if;
    Floats(p)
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

  # Code of the C interface of a convention, "ISO" or "SAE".
  ConventionCode := proc(convention::string)
    local c;
    if not member(convention, ["ISO", "SAE"], 'c') then
      error "unknown convention %1, one of ISO, SAE", convention
    end if;
    c - 1
  end proc;

  # Call f(capacity, intersections, count) of the C interface, again with the
  # capacity it asks for when the first one is too small, and return the
  # intersections, 9 values each.
  IntersectOutput := proc(name::string, f)
    local capacity, out, count, status, k, j;
    capacity := 16;
    do
      out    := Array(1 .. 9 * capacity, datatype = float[8]);
      count  := Array(1 .. 1, datatype = integer[4]);
      status := f(capacity, out, count);
      if status = 5 and count[1] > capacity then  # capacity_exceeded
        capacity := count[1]
      else
        break
      end if
    end do;
    Check(status, name);
    [seq([seq(out[9 * (k - 1) + j], j = 1 .. 9)], k = 1 .. count[1])]
  end proc;

  # Call f(capacity, clothoids, nseg, line) of the C interface, which reads a
  # file, again with the capacity it asks for when the first one is too small;
  # an error names the line of the file.
  ReadFile := proc(name::string, f)
    local capacity, out, nseg, line, status;
    capacity := 64;
    do
      out    := Array(1 .. 6 * capacity, datatype = float[8]);
      nseg   := Array(1 .. 1, datatype = integer[4]);
      line   := Array(1 .. 1, datatype = integer[4]);
      status := f(capacity, out, nseg, line);
      if status = 5 and nseg[1] > capacity then  # capacity_exceeded
        capacity := nseg[1]
      else
        break
      end if
    end do;
    if status <> 0 and line[1] > 0 then
      error "%1 failed: %2 at line %3", name, StatusName(status), line[1]
    end if;
    Check(status, name);
    Unflatten(out, nseg[1])
  end proc;

  # Call f(nq, qx, qy, offset, convention, closest) of the C interface and
  # return the closest points, with 1-based segments.
  ClosestOutput := proc(name::string, qx::list(realcons), qy::list(realcons),
                        offset::realcons, convention::string, f)
    local nq, out, c, k;
    if nops(qx) <> nops(qy) then
      error "qx and qy must have the same length"
    end if;
    if not member(convention, ["ISO", "SAE"], 'c') then
      error "unknown convention %1, one of ISO, SAE", convention
    end if;
    nq  := nops(qx);
    out := Array(1 .. 7 * max(1, nq), datatype = float[8]);
    Check(f(nq, Floats(qx), Floats(qy), evalf(offset), c - 1, out), name);
    [seq([out[7 * k - 6], out[7 * k - 5], out[7 * k - 4], out[7 * k - 3],
          out[7 * k - 2], round(out[7 * k - 1]) + 1, evalb(out[7 * k] > 0.5)],
         k = 1 .. nq)]
  end proc;

  # [C(x), S(x)]
  Fresnel := proc(x::realcons)
    description "Fresnel integrals [C(x), S(x)]";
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
    description "moments of the generalized Fresnel integrals";
    local C, S;
    Init();
    C := Array(1 .. nk, datatype = float[8]);
    S := Array(1 .. nk, datatype = float[8]);
    Check(ext["generalized_fresnel"](nk, evalf(a), evalf(b), evalf(c), C, S),
          "GeneralizedFresnel");
    [convert(C, list), convert(S, list)]
  end proc;

  # G1 Hermite interpolation: one clothoid.
  G1 := proc(p0::list(realcons), p1::list(realcons))
    description "G1 Hermite interpolation: one clothoid between two poses [x, y, theta]";
    local c;
    Init();
    c := Array(1 .. 6, datatype = float[8]);
    Check(ext["G1"](PoseArray(p0, "p0"), PoseArray(p1, "p1"), c), "G1");
    convert(c, list)
  end proc;

  # G1 Hermite interpolation with the derivatives of the clothoid with respect
  # to the end angles and the end points.
  G1_D := proc(p0::list(realcons), p1::list(realcons))
    description "G1 Hermite interpolation with the derivatives with respect to the end angles and the end points";
    local c, d, dp, i;
    Init();
    c := Array(1 .. 6, datatype = float[8]);
    d := Array(1 .. 8, datatype = float[8]);
    dp := Array(1 .. 16, datatype = float[8]);
    Check(ext["G1_D"](PoseArray(p0, "p0"), PoseArray(p1, "p1"), c, d, dp), "G1_D");
    [convert(c, list), [seq([d[2 * i - 1], d[2 * i]], i = 1 .. 4)],
     [seq([dp[4 * i - 3], dp[4 * i - 2], dp[4 * i - 1], dp[4 * i]], i = 1 .. 4)]]
  end proc;

  # G1 Hermite interpolation with the first and second derivatives of the
  # clothoid with respect to the end angles.
  G1_DD := proc(p0::list(realcons), p1::list(realcons))
    description "G1 Hermite interpolation with the first and second derivatives with respect to the end angles";
    local c, d, dd, i;
    Init();
    c := Array(1 .. 6, datatype = float[8]);
    d := Array(1 .. 8, datatype = float[8]);
    dd := Array(1 .. 12, datatype = float[8]);
    Check(ext["G1_DD"](PoseArray(p0, "p0"), PoseArray(p1, "p1"), c, d, dd), "G1_DD");
    [convert(c, list), [seq([d[2 * i - 1], d[2 * i]], i = 1 .. 4)],
     [seq([dd[3 * i - 2], dd[3 * i - 1], dd[3 * i]], i = 1 .. 4)]]
  end proc;

  # G2 Hermite interpolation between the curve states p0 and p1.
  G2_3Clothoids := proc(p0::list(realcons), p1::list(realcons))
    description "G2 Hermite interpolation with three clothoids";
    local out;
    Init();
    out := Array(1 .. 18, datatype = float[8]);
    Check(ext["G2_3arc"](Floats(p0), Floats(p1), out), "G2_3Clothoids");
    Unflatten(out, 3)
  end proc;

  G2_2Clothoids := proc(p0::list(realcons), p1::list(realcons))
    description "G2 Hermite interpolation with two clothoids";
    local out;
    Init();
    out := Array(1 .. 12, datatype = float[8]);
    Check(ext["G2_2arc"](Floats(p0), Floats(p1), out), "G2_2Clothoids");
    Unflatten(out, 2)
  end proc;

  G2_CLC := proc(p0::list(realcons), p1::list(realcons))
    description "G2 Hermite interpolation with a clothoid, a segment and a clothoid";
    local out;
    Init();
    out := Array(1 .. 18, datatype = float[8]);
    Check(ext["G2_CLC"](Floats(p0), Floats(p1), out), "G2_CLC");
    Unflatten(out, 3)
  end proc;

  # Segments, circle arcs and biarcs: clothoids with dkappa = 0.
  Segment := proc(p0::list(realcons), p1::list(realcons))
    description "The segment between two points [x, y]";
    local c;
    Init();
    c := Array(1 .. 6, datatype = float[8]);
    Check(ext["segment"](PointArray(p0, "p0"), PointArray(p1, "p1"), c), "Segment");
    convert(c, list)
  end proc;

  ArcG1 := proc(p0::list(realcons), p1::list(realcons))
    description "The circle arc from a pose [x, y, theta] to a point [x, y]";
    local c;
    Init();
    c := Array(1 .. 6, datatype = float[8]);
    Check(ext["arc_G1"](PoseArray(p0, "p0"), PointArray(p1, "p1"), c), "ArcG1");
    convert(c, list)
  end proc;

  Arc3P := proc(p0::list(realcons), p1::list(realcons), p2::list(realcons))
    description "The circle arc through three points [x, y]";
    local c;
    Init();
    c := Array(1 .. 6, datatype = float[8]);
    Check(ext["arc_3P"](PointArray(p0, "p0"), PointArray(p1, "p1"), PointArray(p2, "p2"), c), "Arc3P");
    convert(c, list)
  end proc;

  Biarc := proc(p0::list(realcons), p1::list(realcons))
    description "Two circle arcs between two poses [x, y, theta]";
    local out;
    Init();
    out := Array(1 .. 12, datatype = float[8]);
    Check(ext["biarc"](PoseArray(p0, "p0"), PoseArray(p1, "p1"), out), "Biarc");
    Unflatten(out, 2)
  end proc;

  Biarc3P := proc(p0::list(realcons), p1::list(realcons), p2::list(realcons))
    description "Two circle arcs through three points [x, y], meeting at the middle one";
    local out;
    Init();
    out := Array(1 .. 12, datatype = float[8]);
    Check(ext["biarc_3P"](PointArray(p0, "p0"), PointArray(p1, "p1"), PointArray(p2, "p2"), out), "Biarc3P");
    Unflatten(out, 2)
  end proc;

  ListBiarc := proc(x::list(realcons), y::list(realcons),
                    theta::list(realcons) := [])
    description "List of biarcs through points";
    local n, X, Y, T;
    Init();
    n := nops(x);
    X := Floats(x);
    Y := Floats(y);
    if nops(theta) > 0 then
      T := Floats(theta);
      ListOutput("ListBiarc", max(1, 2 * (n - 1)),
                 (cap, out, nseg) -> ext["list_biarc"](n, X, Y, T, cap, out, nseg))
    else
      ListOutput("ListBiarc", max(1, 2 * (n - 1)),
                 (cap, out, nseg) -> ext["list_biarc_guess"](n, X, Y, cap, out, nseg))
    end if
  end proc;

  # Polylines: lists of segments.
  ListPolyline := proc(x::list(realcons), y::list(realcons))
    description "The polyline through points";
    local n, X, Y;
    Init();
    n := nops(x);
    X := Floats(x);
    Y := Floats(y);
    ListOutput("ListPolyline", max(1, n - 1),
               (cap, out, nseg) -> ext["list_polyline"](n, X, Y, cap, out, nseg))
  end proc;

  ListPolylineApprox := proc(P::list(list(realcons)), tolerance::positive)
    description "A polyline with its vertices on a list of clothoids, within a tolerance of it";
    local capacity, out, nseg, status;
    Init();
    capacity := 64;
    do  # grow the output until the polyline fits
      out    := Array(1 .. 6 * capacity, datatype = float[8]);
      nseg   := Array(1 .. 1, datatype = integer[4]);
      status := ext["list_polyline_approx"](nops(P), Flatten(P), evalf(tolerance),
                                            capacity, out, nseg);
      if status = 5 then  # capacity_exceeded
        capacity := 4 * capacity
      else
        break
      end if
    end do;
    Check(status, "ListPolylineApprox");
    Unflatten(out, nseg[1])
  end proc;

  # Dubins path: the shortest path between two states with bounded curvature.
  Dubins := proc(start::list(realcons), goal::list(realcons), k_max::realcons)
    description "The shortest path between two poses [x, y, theta], with bounded curvature";
    local out, kind, grad;
    Init();
    out  := Array(1 .. 18, datatype = float[8]);
    kind := Array(1 .. 1, datatype = integer[4]);
    grad := Array(1 .. 2, datatype = float[8]);
    Check(ext["dubins"](PoseArray(start, "start"), PoseArray(goal, "goal"), evalf(k_max), out, kind,
                        grad), "Dubins");
    [Unflatten(out, 3), ["LSL", "RSR", "LSR", "RSL", "LRL", "RLR"][kind[1] + 1],
     convert(grad, list)]
  end proc;

  # Dubins path through three points, the angle at the middle one free.
  Dubins3P := proc(start::list(realcons), middle::list(realcons),
                   goal::list(realcons), k_max::realcons,
                   {method::string := "pattern_trichotomy_bracket",
                    tolerance::realcons := 0})
    description "The shortest path from a pose through a point to a pose, with bounded curvature";
    local methods, m, out, kinds, ev, names;
    Init();
    methods := ["sample", "pattern_search", "pattern_trichotomy",
                "pattern_search_bracket", "pattern_trichotomy_bracket",
                "ellipse"];
    if not member(method, methods, 'm') then
      error "unknown method %1, one of %2", method, methods
    end if;
    out   := Array(1 .. 36, datatype = float[8]);
    kinds := Array(1 .. 2, datatype = integer[4]);
    ev    := Array(1 .. 1, datatype = integer[4]);
    Check(ext["dubins_3p"](PoseArray(start, "start"), PointArray(middle, "middle"),
                           PoseArray(goal, "goal"), evalf(k_max), m - 1, evalf(tolerance), out, kinds,
                           ev), "Dubins3P");
    names := ["LSL", "RSR", "LSR", "RSL", "LRL", "RLR"];
    [Unflatten(out, 6), [names[kinds[1] + 1], names[kinds[2] + 1]], ev[1]]
  end proc;

  DubinsRoute := proc(x::list(realcons), y::list(realcons), theta_init::realcons,
                      theta_end::realcons, k_max::realcons,
                      {method::string := "pattern_trichotomy_bracket"})
    description "Dubins paths through points, the angles at the inner points found by a greedy search";
    local methods, m, n, X, Y, a, b, k;
    Init();
    methods := ["sample", "pattern_search", "pattern_trichotomy",
                "pattern_search_bracket", "pattern_trichotomy_bracket",
                "ellipse"];
    if not member(method, methods, 'm') then
      error "unknown method %1, one of %2", method, methods
    end if;
    n := nops(x);
    if nops(y) <> n then
      error "x and y must have the same length"
    end if;
    X := Floats(x);
    Y := Floats(y);
    a := evalf(theta_init);
    b := evalf(theta_end);
    k := evalf(k_max);
    ListOutput("DubinsRoute", max(1, 3 * (n - 1)),
               (cap, out, nseg) -> ext["list_dubins_route"](n, X, Y, a, b, k, m - 1,
                                                           cap, out, nseg))
  end proc;

  # Reeds-Shepp paths: forward and backward, with bounded curvature.
  ReedsShepp := proc(start::list(realcons), goal::list(realcons), k_max::realcons,
                     {method::string := "accelerated"})
    description "The shortest path between two poses [x, y, theta] driving forward and backward, with bounded curvature";
    local m, out, rev, count, n, i, P, word;
    Init();
    if not member(method, ["accelerated", "exhaustive"], 'm') then
      error "unknown method %1, one of accelerated, exhaustive", method
    end if;
    out   := Array(1 .. 30, datatype = float[8]);
    rev   := Array(1 .. 5, datatype = integer[4]);
    count := Array(1 .. 1, datatype = integer[4]);
    Check(ext["reeds_shepp"](PoseArray(start, "start"), PoseArray(goal, "goal"), evalf(k_max), m - 1,
                             out, rev, count), "ReedsShepp");
    n := count[1];
    P := Unflatten(out, n);
    # the kind of each segment from its curvature and direction
    word := cat(seq(`if`(P[i][4] = 0, "S",
                         `if`((P[i][4] > 0) = (rev[i] = 0), "L", "R")), i = 1 .. n));
    [P, word, [seq(evalb(rev[i] = 1), i = 1 .. n)]]
  end proc;

  ReedsSheppLength := proc(start::list(realcons), goal::list(realcons),
                           k_max::realcons, {method::string := "accelerated"})
    description "The length of the shortest path between two poses driving forward and backward";
    local m, L;
    Init();
    if not member(method, ["accelerated", "exhaustive"], 'm') then
      error "unknown method %1, one of accelerated, exhaustive", method
    end if;
    L := Array(1 .. 1, datatype = float[8]);
    PoseArray(goal, "goal");
    Check(ext["reeds_shepp_length"](PoseArray(start, "start"), 1,
                                    Floats([goal[1]]), Floats([goal[2]]), Floats([goal[3]]),
                                    evalf(k_max), m - 1, L), "ReedsSheppLength");
    L[1]
  end proc;

  ReedsSheppToPoint := proc(start::list(realcons), point::list(realcons), k_max::realcons)
    description "The shortest path from a pose [x, y, theta] to a point [x, y] driving forward and backward, the final heading free";
    local out, rev, count, n, i, P, word;
    Init();
    out   := Array(1 .. 18, datatype = float[8]);
    rev   := Array(1 .. 3, datatype = integer[4]);
    count := Array(1 .. 1, datatype = integer[4]);
    Check(ext["reeds_shepp_to_point"](PoseArray(start, "start"), PointArray(point, "point"),
                                      evalf(k_max), out,
                                      rev, count), "ReedsSheppToPoint");
    n := count[1];
    P := Unflatten(out, n);
    word := cat(seq(`if`(P[i][4] = 0, "S",
                         `if`((P[i][4] > 0) = (rev[i] = 0), "L", "R")), i = 1 .. n));
    [P, word, [seq(evalb(rev[i] = 1), i = 1 .. n)]]
  end proc;

  ReedsSheppLengthToPoint := proc(start::list(realcons), point::list(realcons), k_max::realcons)
    description "The length of the shortest path from a pose to a point driving forward and backward";
    local L;
    Init();
    L := Array(1 .. 1, datatype = float[8]);
    PointArray(point, "point");
    Check(ext["reeds_shepp_length_to_point"](PoseArray(start, "start"),
                                             1, Floats([point[1]]), Floats([point[2]]),
                                             evalf(k_max), L),
          "ReedsSheppLengthToPoint");
    L[1]
  end proc;

  ReedsSheppPose := proc(path::list, s::realcons)
    description "The vehicle after driving s along a path of ReedsShepp: [x, y, heading, backward]";
    local P, rev, n, out, back, i;
    Init();
    P   := path[1];
    rev := path[3];
    n   := nops(P);
    out  := Array(1 .. 3, datatype = float[8]);
    back := Array(1 .. 1, datatype = integer[4]);
    Check(ext["reeds_shepp_pose"](n, Floats(map(op, P)),
                                  Array(1 .. max(1, n), [seq(`if`(rev[i], 1, 0), i = 1 .. n)], datatype = integer[4]),
                                  evalf(s), out, back), "ReedsSheppPose");
    [out[1], out[2], out[3], evalb(back[1] = 1)]
  end proc;

  # Angles of the G2 spline through the points (x[i], y[i]).
  SplineAngles := proc(x::list(realcons), y::list(realcons),
                       theta_init::realcons, theta_end::realcons,
                       guess::list(realcons) := [])
    description "angles of the G2 clothoid spline through points, with assigned end angles";
    local n, theta;
    Init();
    n := nops(x);
    if guess = [] then
      theta := Array(1 .. n, datatype = float[8]);
      Check(ext["spline_angles"](n, Floats(x), Floats(y), evalf(theta_init),
                                 evalf(theta_end), theta), "SplineAngles");
    else
      if nops(guess) <> n then
        error "SplineAngles: the guess must have one angle per point"
      end if;
      theta := Floats(guess);
      Check(ext["spline_angles_warm"](n, Floats(x), Floats(y), evalf(theta_init),
                                      evalf(theta_end), theta), "SplineAngles");
    end if;
    convert(theta, list)
  end proc;

  SplineAdjoint := proc(x::list(realcons), y::list(realcons),
                        theta::list(realcons), G::list(list(realcons)))
    description "gradient of a functional of the G2 spline through points with respect to the points";
    local n, dx, dy, dt;
    Init();
    n := nops(x);
    if nops(G) <> n - 1 or ormap(g -> nops(g) <> 4, G) then
      error "SplineAdjoint: G must have n - 1 rows of 4 derivatives"
    end if;
    dx := Array(1 .. max(1, n), datatype = float[8]);
    dy := Array(1 .. max(1, n), datatype = float[8]);
    dt := Array(1 .. 2, datatype = float[8]);
    Check(ext["spline_adjoint"](n, Floats(x), Floats(y), Floats(theta),
                                Floats(map(op, G)), dx, dy, dt),
          "SplineAdjoint");
    [convert(dx, list), convert(dy, list), convert(dt, list)]
  end proc;

  SplineAdjointCyclic := proc(x::list(realcons), y::list(realcons),
                              theta::list(realcons), G::list(list(realcons)))
    description "gradient of a functional of the closed G2 spline through points with respect to the points";
    local n, dx, dy;
    Init();
    n := nops(x);
    if nops(G) <> n - 1 or ormap(g -> nops(g) <> 4, G) then
      error "SplineAdjointCyclic: G must have n - 1 rows of 4 derivatives"
    end if;
    dx := Array(1 .. max(1, n), datatype = float[8]);
    dy := Array(1 .. max(1, n), datatype = float[8]);
    Check(ext["spline_adjoint_cyclic"](n, Floats(x), Floats(y), Floats(theta),
                                       Floats(map(op, G)), dx, dy),
          "SplineAdjointCyclic");
    [convert(dx, list), convert(dy, list)]
  end proc;

  SplineAnglesCyclic := proc(x::list(realcons), y::list(realcons),
                             guess::list(realcons) := [])
    description "angles of the closed G2 clothoid spline through points";
    local n, theta;
    Init();
    n := nops(x);
    if guess = [] then
      theta := Array(1 .. n, datatype = float[8]);
      Check(ext["spline_angles_cyclic"](n, Floats(x), Floats(y), theta),
            "SplineAnglesCyclic");
    else
      if nops(guess) <> n then
        error "SplineAnglesCyclic: the guess must have one angle per point"
      end if;
      theta := Floats(guess);
      Check(ext["spline_angles_cyclic_warm"](n, Floats(x), Floats(y), theta),
            "SplineAnglesCyclic");
    end if;
    convert(theta, list)
  end proc;

  # target: "min_end_dkappa", "min_end_lengths", "min_length", "min_kappa2",
  # "min_dkappa2" or "min_jerk2".
  SplineAnglesOptimal := proc(x::list(realcons), y::list(realcons),
                              target::string)
    description "angles of the G2 clothoid spline through points that minimizes a functional";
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
    description "G1 list of clothoids through points";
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
    description "G2 clothoid spline through points, with assigned end angles";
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
                      at_begin::list(realcons), at_end::list(realcons))
    description "G2 clothoid spline through points, with assigned [angle, curvature] at both ends";
    local n, X, Y, B, E;
    Init();
    n := nops(x);
    X := Floats(x);
    Y := Floats(y);
    if nops(at_begin) <> 2 or nops(at_end) <> 2 then
      error "the end conditions are [theta, kappa]"
    end if;
    B := Floats(at_begin);
    E := Floats(at_end);
    ListOutput("ListG2Kappa", n + 3,
               (cap, out, nseg) -> ext["list_G2_kappa"](n, X, Y, B, E, cap, out, nseg))
  end proc;

  ListG2Cyclic := proc(x::list(realcons), y::list(realcons))
    description "closed G2 clothoid spline through points";
    local n, X, Y;
    Init();
    n := nops(x);
    X := Floats(x);
    Y := Floats(y);
    ListOutput("ListG2Cyclic", max(1, n - 1),
               (cap, out, nseg) -> ext["list_G2_cyclic"](n, X, Y, cap, out, nseg))
  end proc;

  ListG2Optimal := proc(x::list(realcons), y::list(realcons), target::string)
    description "G2 clothoid spline through points that minimizes a functional";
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

  # List with the curvature linear between the breakpoints: kappa[k] at the
  # abscissa s[k].
  ListFromCurvature := proc(start::list(realcons), s::list(realcons), kappa::list(realcons))
    description "list of clothoids from a pose [x, y, theta] with a piecewise linear curvature";
    local n, S, K, P0;
    Init();
    n := nops(s);
    if nops(kappa) <> n then
      error "s and kappa must have the same length"
    end if;
    S  := Floats(s);
    K  := Floats(kappa);
    P0 := PoseArray(start, "start");
    ListOutput("ListFromCurvature", max(1, n - 1),
               (cap, out, nseg) -> ext["list_from_curvature"](P0, n, S, K, cap, out, nseg))
  end proc;

  # List from the states [x[k], y[k], theta[k], kappa[k]] at its breakpoints,
  # at the abscissae s[k].
  ListFromNodes := proc(x::list(realcons), y::list(realcons),
                        s::list(realcons), theta::list(realcons),
                        kappa::list(realcons))
    description "list of clothoids from the states at its breakpoints";
    local n, X, Y, S, T, K;
    Init();
    n := nops(x);
    if nops(y) <> n or nops(s) <> n or nops(theta) <> n or nops(kappa) <> n then
      error "x, y, s, theta and kappa must have the same length"
    end if;
    X := Floats(x);
    Y := Floats(y);
    S := Floats(s);
    T := Floats(theta);
    K := Floats(kappa);
    ListOutput("ListFromNodes", max(1, n - 1),
               (cap, out, nseg) -> ext["list_from_nodes"](n, X, Y, S, T, K, cap,
                                                         out, nseg))
  end proc;

  # [xs, ys, thetas, kappas] of the list P at the abscissae s; with offset the
  # points are on the ISO offset curve, closed = true wraps the abscissae.
  ListEval := proc(P::list(list(realcons)), s::list(realcons),
                   {offset::realcons := 0, closed::truefalse := false})
    description "points, angles and curvatures of a list of clothoids, or of its offset curve";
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

  # Length of the list P, or of its offset curve.
  ListLength := proc(P::list(list(realcons)),
                     {offset::realcons := 0, convention::string := "ISO"})
    description "length of a list of clothoids, or of its offset curve";
    local c, len;
    if offset = 0 then
      return add(c[6], c in P)
    end if;
    Init();
    len := Array(1 .. 1, datatype = float[8]);
    Check(ext["list_length"](nops(P), Flatten(P), evalf(offset),
                             ConventionCode(convention), len), "ListLength");
    len[1]
  end proc;

  # [x_min, y_min, x_max, y_max] of the list P, or of its offset curve.
  ListBoundingBox := proc(P::list(list(realcons)),
                          {offset::realcons := 0, convention::string := "ISO"})
    description "smallest axis-aligned box containing a list of clothoids, or its offset curve";
    local box;
    Init();
    box := Array(1 .. 4, datatype = float[8]);
    Check(ext["list_bounding_box"](nops(P), Flatten(P), evalf(offset),
                                   ConventionCode(convention), box),
          "ListBoundingBox");
    convert(box, list)
  end proc;

  # Abscissae for drawing the list P, or its offset curve, as a polyline: the
  # tangent turns by at most max_angle and the curve is at most max_length long
  # between two of them; the breakpoints are among them.
  ListSample := proc(P::list(list(realcons)), max_angle::realcons,
                     max_length::realcons,
                     {offset::realcons := 0, convention::string := "ISO"})
    description "abscissae for drawing a list of clothoids, or its offset curve, as a polyline";
    local n, F, c, a, b, capacity, out, count, status;
    Init();
    n := nops(P);
    F := Flatten(P);
    c := ConventionCode(convention);
    # define_external takes no infinity: a bound of 1e300 is never reached
    a := `if`(max_angle = infinity, 1e300, evalf(max_angle));
    b := `if`(max_length = infinity, 1e300, evalf(max_length));
    capacity := 64;
    do
      out    := Array(1 .. capacity, datatype = float[8]);
      count  := Array(1 .. 1, datatype = integer[4]);
      status := ext["list_sample"](n, F, evalf(offset), c, a, b, capacity, out,
                                   count);
      if status = 5 and count[1] > capacity then  # capacity_exceeded
        capacity := count[1]
      else
        break
      end if
    end do;
    Check(status, "ListSample");
    convert(out, list)[1 .. count[1]]
  end proc;

  # The part of the list P from the abscissa s_begin to s_end; on a closed list
  # it goes forward from s_begin to s_end, across the closing point.
  ListTrim := proc(P::list(list(realcons)), s_begin::realcons, s_end::realcons,
                   {closed::truefalse := false})
    description "part of a list of clothoids between two abscissae";
    local n, F, a, b;
    Init();
    n := nops(P);
    F := Flatten(P);
    a := evalf(s_begin);
    b := evalf(s_end);
    ListOutput("ListTrim", n + 1,
               (cap, out, nseg) -> ext["list_trim"](n, F, `if`(closed, 1, 0), a,
                                                   b, cap, out, nseg))
  end proc;

  # Jumps at the joints of the list P: one [dx, dy, dtheta, dkappa] for each
  # clothoid, from its end to the start of the next one; for the last one, from
  # the end of the list to its start.
  ListJointGaps := proc(P::list(list(realcons)))
    description "jumps of position, angle and curvature at the joints of a list of clothoids";
    local n, g, i;
    Init();
    n := nops(P);
    g := Array(1 .. 4 * max(1, n), datatype = float[8]);
    Check(ext["list_joint_gaps"](n, Flatten(P), g), "ListJointGaps");
    [seq([g[4 * i - 3], g[4 * i - 2], g[4 * i - 1], g[4 * i]], i = 1 .. n)]
  end proc;

  # Closest points of the clothoid C, or of its offset curve, to the points
  # (qx[i], qy[i]): one [x, y, s, t, distance, segment, orthogonal] per point.
  # (x, y) is the closest point and s its abscissa, t the signed distance of
  # the query point from the offset curve along the left (convention = "ISO")
  # or right ("SAE") normal; orthogonal is false when the closest point is an
  # end or a cusp of the offset curve and the query point is not on the normal
  # there.
  ClosestPoint := proc(C::list(realcons), qx::list(realcons),
                       qy::list(realcons), {offset::realcons := 0,
                       convention::string := "ISO"})
    description "closest points of a clothoid, or of its offset curve";
    Init();
    ClosestOutput("ClosestPoint", qx, qy, offset, convention,
                  (nq, X, Y, o, c, out) -> ext["closest_point"](Floats(C), nq, X,
                                                                Y, o, c, out))
  end proc;

  # As ClosestPoint, for the list of clothoids P.
  ListClosestPoint := proc(P::list(list(realcons)), qx::list(realcons),
                           qy::list(realcons), {offset::realcons := 0,
                           convention::string := "ISO",
                           closed::truefalse := false})
    description "closest points of a list of clothoids, or of its offset curve";
    Init();
    ClosestOutput("ListClosestPoint", qx, qy, offset, convention,
                  (nq, X, Y, o, c, out) -> ext["list_closest_point"](nops(P),
                    Flatten(P), `if`(closed, 1, 0), nq, X, Y, o, c, out))
  end proc;

  # As ListClosestPoint, on the segments first .. last; with closed = true,
  # first > last wraps around the end of the list.
  ListClosestPointInRange := proc(P::list(list(realcons)), qx::list(realcons),
                                  qy::list(realcons), first::posint,
                                  last::posint, {offset::realcons := 0,
                                  convention::string := "ISO",
                                  closed::truefalse := false})
    description "closest points of a list of clothoids on a range of its segments";
    Init();
    ClosestOutput("ListClosestPointInRange", qx, qy, offset, convention,
                  (nq, X, Y, o, c, out) -> ext["list_closest_point_in_range"](
                    nops(P), Flatten(P), `if`(closed, 1, 0), first - 1,
                    last - 1, nq, X, Y, o, c, out))
  end proc;

  # As ListClosestPoint, with the abscissa in [s_begin, s_end]; with
  # closed = true the range goes forward from s_begin to s_end, wrapping around
  # the end of the list.
  ListClosestPointInSRange := proc(P::list(list(realcons)), qx::list(realcons),
                                   qy::list(realcons), s_begin::realcons,
                                   s_end::realcons, {offset::realcons := 0,
                                   convention::string := "ISO",
                                   closed::truefalse := false})
    description "closest points of a list of clothoids on a range of abscissae";
    Init();
    ClosestOutput("ListClosestPointInSRange", qx, qy, offset, convention,
                  (nq, X, Y, o, c, out) -> ext["list_closest_point_in_s_range"](
                    nops(P), Flatten(P), `if`(closed, 1, 0), evalf(s_begin),
                    evalf(s_end), nq, X, Y, o, c, out))
  end proc;

  # Files: the format of the original library, two lines x y theta kappa per
  # clothoid (ListSave, ListLoad), and the table of the parameters of the
  # clothoids, one per line (ListExportTable, ListImportTable).
  ListSave := proc(P::list(list(realcons)), file::string)
    description "save a list of clothoids in the format of the original library";
    Init();
    Check(ext["list_save"](file, nops(P), Flatten(P)), "ListSave")
  end proc;

  ListLoad := proc(file::string, {tolerance::realcons := 1e-8})
    description "load a list of clothoids saved by ListSave or by the original library";
    Init();
    ReadFile("ListLoad", (capacity, out, nseg, line) -> ext["list_load"](file,
             evalf(tolerance), capacity, out, nseg, line))
  end proc;

  ListExportTable := proc(P::list(list(realcons)), file::string)
    description "write the parameters of the clothoids of a list, one per line";
    Init();
    Check(ext["list_export_table"](file, nops(P), Flatten(P)), "ListExportTable")
  end proc;

  ListImportTable := proc(file::string)
    description "read a table of clothoids written by ListExportTable";
    Init();
    ReadFile("ListImportTable", (capacity, out, nseg, line) ->
             ext["list_import_table"](file, capacity, out, nseg, line))
  end proc;

  # Intersections of the clothoids C1 and C2, or of their offset curves
  # (offset1, offset2, positive on the left with convention = "ISO", on the
  # right with "SAE"): one [s1, s2, x, y, overlap, s1_end, s2_end] for each,
  # sorted by s1. overlap is true for a stretch shared by the two curves, from
  # (s1, s2) to (s1_end, s2_end).
  Intersect := proc(C1::list(realcons), C2::list(realcons),
                    {offset1::realcons := 0, offset2::realcons := 0,
                     convention::string := "ISO"})
    description "intersections of two clothoids, or of their offset curves";
    local c, r;
    Init();
    c := ConventionCode(convention);
    r := IntersectOutput("Intersect", (capacity, out, count) -> ext["intersect"](
           Floats(C1), Floats(C2), evalf(offset1), evalf(offset2), c, capacity,
           out, count));
    map(x -> [x[1], x[2], x[3], x[4], evalb(x[7] = 1), x[8], x[9]], r)
  end proc;

  # As Intersect, for the lists of clothoids P1 and P2: one [s1, s2, x, y,
  # segment1, segment2, overlap, s1_end, s2_end] for each, the abscissae of the
  # lists and the 1-based segments.
  ListIntersect := proc(P1::list(list(realcons)), P2::list(list(realcons)),
                        {offset1::realcons := 0, offset2::realcons := 0,
                         convention::string := "ISO",
                         closed1::truefalse := false,
                         closed2::truefalse := false})
    description "intersections of two lists of clothoids, or of their offset curves";
    local c, r;
    Init();
    c := ConventionCode(convention);
    r := IntersectOutput("ListIntersect", (capacity, out, count) ->
           ext["list_intersect"](nops(P1), Flatten(P1), `if`(closed1, 1, 0),
             nops(P2), Flatten(P2), `if`(closed2, 1, 0), evalf(offset1),
             evalf(offset2), c, capacity, out, count));
    map(x -> [x[1], x[2], x[3], x[4], round(x[5]) + 1, round(x[6]) + 1,
              evalb(x[7] = 1), x[8], x[9]], r)
  end proc;

  # True when the clothoids C1 and C2, or their offset curves, have a point in
  # common.
  Collision := proc(C1::list(realcons), C2::list(realcons),
                    {offset1::realcons := 0, offset2::realcons := 0,
                     convention::string := "ISO"})
    description "whether two clothoids, or their offset curves, have a point in common";
    local collide;
    Init();
    collide := Array(1 .. 1, datatype = integer[4]);
    Check(ext["collision"](Floats(C1), Floats(C2), evalf(offset1),
                           evalf(offset2), ConventionCode(convention), collide),
          "Collision");
    evalb(collide[1] = 1)
  end proc;

  # As Collision, for the lists of clothoids P1 and P2.
  ListCollision := proc(P1::list(list(realcons)), P2::list(list(realcons)),
                        {offset1::realcons := 0, offset2::realcons := 0,
                         convention::string := "ISO",
                         closed1::truefalse := false,
                         closed2::truefalse := false})
    description "whether two lists of clothoids, or their offset curves, have a point in common";
    local collide;
    Init();
    collide := Array(1 .. 1, datatype = integer[4]);
    Check(ext["list_collision"](nops(P1), Flatten(P1), `if`(closed1, 1, 0),
                                nops(P2), Flatten(P2), `if`(closed2, 1, 0),
                                evalf(offset1), evalf(offset2),
                                ConventionCode(convention), collide),
          "ListCollision");
    evalb(collide[1] = 1)
  end proc;

end module:
