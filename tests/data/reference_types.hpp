// Row types of the golden data in reference_data.hpp.
//
// The data is produced by tools/reference_generator, which runs the original library (ebertolazzi/Clothoids, branch
// Clothoids3.0).
#pragma once

namespace reference {

  struct FresnelRow {
    double x;
    double C;
    double S;
    double C_moments[5];  // int_0^x t^k cos(pi/2 t^2) dt, k = 0..4
    double S_moments[5];  // int_0^x t^k sin(pi/2 t^2) dt, k = 0..4
  };

  struct GeneralizedFresnelRow {
    double a;
    double b;
    double c;
    double C0;    // scalar overload
    double S0;
    double C[5];  // int_0^1 t^k cos(a/2 t^2 + b t + c) dt, k = 0..4
    double S[5];
  };

  struct CurveParams {
    double x0;
    double y0;
    double theta0;
    double kappa0;
    double dkappa;
    double length;
  };

  struct CurveEvalRow {
    CurveParams curve;
    double s;
    double x;
    double y;
    double theta;
    double kappa;
    double x_D;
    double y_D;
    double x_DD;
    double y_DD;
    double x_DDD;
    double y_DDD;
    double x_offset;  // ISO offset 0.37
    double y_offset;
    double integral_curvature2;
  };

  struct G1Row {
    double x0;
    double y0;
    double theta0;
    double x1;
    double y1;
    double theta1;
    int ok;
    double length;
    double kappa0;
    double dkappa;
    double L_L;  // dL/dtheta0
    double L_R;  // dL/dtheta1
    double k_L;
    double k_R;
    double dk_L;
    double dk_R;
  };

  struct G1DDRow {
    double x0;
    double y0;
    double theta0;
    double x1;
    double y1;
    double theta1;
    int ok;
    double L_LL;  // d2L/dtheta0^2
    double L_LR;  // d2L/dtheta0 dtheta1
    double L_RR;  // d2L/dtheta1^2
    double k_LL;
    double k_LR;
    double k_RR;
    double dk_LL;
    double dk_LR;
    double dk_RR;
  };

  // Intersections of two offset arcs found by the original (ClothoidCurve::intersect_ISO), with its duplicates.
  struct IntersectRow {
    CurveParams a;
    double oa;
    CurveParams b;
    double ob;
    int n;  // at most 32
    double s1[32];
    double s2[32];
  };

  // The same for two lists (ClothoidList::intersect_ISO).
  struct ListIntersectRow {
    const CurveParams *a;
    int na;
    const CurveParams *b;
    int nb;
    double oa;
    double ob;
    int n;  // at most 64
    double s1[64];
    double s2[64];
  };

  struct G2HermiteRow {
    double x0;
    double y0;
    double theta0;
    double kappa0;
    double x1;
    double y1;
    double theta1;
    double kappa1;
    int iterations;  // < 0 means failure
    CurveParams segments[3];
  };

  // target: 1 = P1, 2 = P2 (cyclic), 4..9 = P4..P9
  struct SplineRow {
    const char *dataset;
    int target;
    double theta_init;
    double theta_end;
    int ok;
    const double *x;
    const double *y;
    const double *theta;
    int npts;
  };

  // Closest point of a curve to (qx, qy), offset 0 (ISO).
  struct CurveClosestRow {
    CurveParams curve;
    double qx;
    double qy;
    double x;
    double y;
    double s;
    double t;
    double distance;
  };

  // Closest point of a list to (qx, qy), offset 0 (ISO), on the whole list (first = last = -1) or on the segments
  // first, ..., last (first > last wraps around a closed list).
  struct ListClosestRow {
    const CurveParams *segments;
    int nseg;
    int closed;
    int first;
    int last;
    double qx;
    double qy;
    double x;
    double y;
    double s;
    double t;
    double distance;
    int segment;
  };

  // kind: "G1" (angles guessed), "G2K" (end angles and curvatures), "G2C" (cyclic)
  struct ListRow {
    const char *kind;
    const char *dataset;
    double theta0;
    double kappa0;
    double theta1;
    double kappa1;
    int ok;
    const double *x;
    const double *y;
    int npts;
    const CurveParams *segments;
    int nseg;
  };

  // Length of the ISO offset curve of a curve (ClothoidCurve::length_ISO).
  struct OffsetLengthRow {
    CurveParams curve;
    double offset;
    double length;
  };

  // Part of an open list between two abscissae inside it, away from its breakpoints (ClothoidList::trim).
  struct ListTrimRow {
    const CurveParams *list;
    int nseg;
    double s_begin;
    double s_end;
    const CurveParams *segments;  // the part
    int count;
  };

  // List with a piecewise linear curvature (ClothoidList::build(x0, y0, theta0, s, kappa)).
  struct CurvatureListRow {
    double x0;
    double y0;
    double theta0;
    const double *s;
    const double *kappa;
    int npts;
    const CurveParams *segments;
    int nseg;
  };

  // Circle arc from a point with an angle to a second point (CircleArc::build_G1).
  struct ArcG1Row {
    double x0;
    double y0;
    double theta0;
    double x1;
    double y1;
    CurveParams arc;
  };

  // Circle arc through three points (CircleArc::build_3P).
  struct Arc3PRow {
    double x0;
    double y0;
    double x1;
    double y1;
    double x2;
    double y2;
    CurveParams arc;
  };

  // Biarc between two states (Biarc::build).
  struct BiarcRow {
    double x0;
    double y0;
    double theta0;
    double x1;
    double y1;
    double theta1;
    int ok;
    CurveParams arcs[2];
  };

  // Biarc through three points, the arcs meeting at the middle one (Biarc::build_3P).
  struct Biarc3PRow {
    double x0;
    double y0;
    double x1;
    double y1;
    double x2;
    double y2;
    int ok;
    CurveParams arcs[2];
  };

  // List of biarcs through points (BiarcList::build_G1), with the angles given or guessed (theta == nullptr).
  struct BiarcListRow {
    const double *x;
    const double *y;
    const double *theta;
    int npts;
    const CurveParams *segments;
    int nseg;
  };

  // Dubins path (Dubins::build): type is the index of the kind, LSL RSR LSR RSL LRL RLR; grad the derivatives of the
  // length with respect to theta0 and theta1.
  struct DubinsRow {
    double x0;
    double y0;
    double theta0;
    double x1;
    double y1;
    double theta1;
    double k_max;
    int ok;
    int type;
    CurveParams arcs[3];
    double grad[2];
  };

  // Shortest Dubins path through three points (Dubins3p::build) with each method, in the order sample, pattern_search,
  // pattern_trichotomy, pattern_search_bracket, pattern_trichotomy_bracket, ellipse: success, length, angle at the
  // middle point, number of evaluations and kinds of the two paths (indices as DubinsRow::type).
  struct Dubins3pRow {
    double xi;
    double yi;
    double thetai;
    double xm;
    double ym;
    double xf;
    double yf;
    double thetaf;
    double k_max;
    int ok[6];
    double length[6];
    double theta_middle[6];
    int evaluations[6];
    int type0[6];
    int type1[6];
  };

  // Polyline approximating a list within a tolerance (PolyLine::build(ClothoidList, tol)): its vertices.
  struct PolylineRow {
    const CurveParams *list;
    int nseg;
    double tolerance;
    const double *x;
    const double *y;
    int nvert;
  };

  // Intersections of two polylines (PolyLine::intersect(PolyLine, s1, s2)), in the order of the original.
  struct PolylineIntersectRow {
    const double *x1;
    const double *y1;
    int n1;
    const double *x2;
    const double *y2;
    int n2;
    const double *s1;
    const double *s2;
    int count;
  };

}  // namespace reference
