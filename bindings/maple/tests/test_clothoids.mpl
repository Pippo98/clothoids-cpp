# Unit tests of the Maple package. CTest runs them in command-line Maple:
# maple_toolbox on the toolbox of the build (with(Clothoids) finds the archive
# in libname, the archive finds the C library), maple_source on Clothoids.mpl
# with the paths in the environment:
#   CLOTHOIDS_MAPLE_PACKAGE=<path of Clothoids.mpl> \
#   CLOTHOIDS_C_LIBRARY=<path of libclothoids_c> maple -q test_clothoids.mpl
# the exit status is 1 when a check fails. In a worksheet, with the toolbox
# installed:
#   restart;
#   read "<path of test_clothoids.mpl>";
# or, for the source of the package, assign the paths before reading this file:
#   clothoids_package := "<path of Clothoids.mpl>":
#   clothoids_library := "<path of libclothoids_c>":
# The results are checked against Maple's own quadrature and Fresnel integrals
# and against the geometry they must have (end points, angles, curvature
# continuity), so that a wrong marshalling of the arrays shows up.

if not assigned(clothoids_package) then
  clothoids_package := cat("", getenv("CLOTHOIDS_MAPLE_PACKAGE"))
end if:
if not assigned(clothoids_library) then
  clothoids_library := cat("", getenv("CLOTHOIDS_C_LIBRARY"))
end if:
if clothoids_package <> "" then
  read clothoids_package
end if:
if not type(Clothoids, `module`) then
  printf("FAILED: cannot load the package (%a)\n",
         `if`(clothoids_package = "", "Clothoids.mla in libname", clothoids_package));
  if not IsWorksheetInterface() then
    `quit`(1)
  end if
end if:
if clothoids_library <> "" then
  Clothoids:-SetLibrary(clothoids_library)
end if:
with(Clothoids):

Digits   := 16:  # the checks below compare hardware floats
failures := 0:

Expect := proc(ok, what::string)
  global failures;
  if evalb(ok) <> true then
    printf("FAILED: %s\n", what);
    failures := failures + 1
  end if;
  NULL
end proc:

Near := (a, b, tol) -> evalb(abs(a - b) <= tol):

NearList := proc(a, b, tol)
  local i;
  evalb(nops(a) = nops(b) and max(0, seq(abs(a[i] - b[i]), i = 1 .. nops(a))) <= tol)
end proc:

# Message of the error raised by f(), "" if none.
ErrorOf := proc(f)
  try
    f();
    ""
  catch:
    StringTools:-FormatMessage(lastexception[2 .. -1])
  end try
end proc:

# State [x, y, theta, kappa] at s of the clothoid c, by Maple's quadrature.
Quadrature := proc(c::list, s)
  local t, theta;
  theta := c[3] + c[4] * t + c[5] * t^2 / 2;
  [c[1] + evalf(Int(cos(theta), t = 0 .. s)),
   c[2] + evalf(Int(sin(theta), t = 0 .. s)),
   eval(theta, t = s), c[4] + c[5] * s]
end proc:

# State [x, y, theta, kappa] at s of the list P.
State := proc(P, s, {closed::truefalse := false})
  local e;
  e := ListEval(P, [s], ':-closed' = closed);
  [e[1][1], e[2][1], e[3][1], e[4][1]]
end proc:

# Largest jump of position, angle and curvature between consecutive clothoids;
# with closed = true also between the last and the first.
Joints := proc(P, {closed::truefalse := false})
  local i, j, a, b, n, jump;
  n    := nops(P);
  jump := 0;
  for i to `if`(closed, n, n - 1) do
    j    := `if`(i = n, 1, i + 1);
    a    := Quadrature(P[i], P[i][6]);
    b    := P[j];
    jump := max(jump, abs(a[1] - b[1]), abs(a[2] - b[2]),
                abs(sin(a[3] - b[3])), abs(a[4] - b[4]))
  end do;
  jump
end proc:

# -- Status names and Fresnel integrals -------------------------------------

Expect(StatusName(0) = "ok" and StatusName(2) = "not_converged" and
       StatusName(6) = "out_of_memory" and StatusName(7) = "io_error" and
       StatusName(8) = "unknown",
       "status names"):

for x in [1.0, -2.5, 0.01, 7.3] do
  f := Fresnel(x);
  Expect(Near(f[1], evalf[20](FresnelC(x)), 1e-14) and
         Near(f[2], evalf[20](FresnelS(x)), 1e-14),
         sprintf("Fresnel(%g)", x))
end do:

for abc in [[0.7, -1.3, 0.4], [10, 2, 0], [0.005, 0.3, -1], [0, 0, 0]] do
  g := GeneralizedFresnel(3, op(abc));
  q := [seq(evalf(Int(t^k * cos(abc[1] / 2 * t^2 + abc[2] * t + abc[3]),
                      t = 0 .. 1)), k = 0 .. 2)],
       [seq(evalf(Int(t^k * sin(abc[1] / 2 * t^2 + abc[2] * t + abc[3]),
                      t = 0 .. 1)), k = 0 .. 2)];
  Expect(NearList(g[1], q[1], 1e-12) and NearList(g[2], q[2], 1e-12),
         sprintf("GeneralizedFresnel%a", abc))
end do:

# -- Evaluation ---------------------------------------------------------------

c := [0.5, 0.25, -1.2, 1.5, -2.0, 1.3]:
for s in [0, 0.4, 1.3] do
  Expect(NearList(State([c], s), Quadrature(c, s), 1e-12),
         sprintf("ListEval of a clothoid at %g", s))
end do:
e := ListEval([c], [0.7], offset = 0.3):
p := Quadrature(c, 0.7):
Expect(Near(e[1][1], p[1] - 0.3 * sin(p[3]), 1e-12) and
       Near(e[2][1], p[2] + 0.3 * cos(p[3]), 1e-12),
       "ListEval with an offset, on the left"):
Expect(ErrorOf(() -> ListEval([], [0])) = "ListEval failed: invalid_input",
       "ListEval of an empty list"):

# -- G1 and G2 Hermite interpolation ------------------------------------------

c := G1([0, 0, 0.3], [2, 1, -0.4]):
Expect(NearList(c[1 .. 3], [0, 0, 0.3], 1e-15) and
       NearList(Quadrature(c, c[6])[1 .. 3], [2, 1, -0.4], 1e-9),
       "G1 joins the two points with their angles"):
Expect(ErrorOf(() -> G1([1, 1, 0], [1, 1, 0])) = "G1 failed: invalid_input",
       "G1 between coincident points"):

c2, dG, ddG := op(G1_DD([0, 0, 0.3], [2, 1, -0.4])):
Expect(NearList(c2, c, 1e-15), "G1_DD gives the clothoid of G1"):
h := 1e-5:
dGp := G1_DD([0, 0, 0.3], [2, 1, -0.4 + h])[2]:
dGm := G1_DD([0, 0, 0.3], [2, 1, -0.4 - h])[2]:
Expect(abs(ddG[1][2] - (dGp[1][1] - dGm[1][1]) / (2 * h)) < 1e-6,
       "G1_DD: mixed second derivative of the length"):
Expect(ErrorOf(() -> G1_DD([1, 1, 0], [1, 1, 0])) = "G1_DD failed: invalid_input",
       "G1_DD between coincident points"):

c3, dG1, dP := op(G1_D([0, 0, 0.3], [2, 1, -0.4])):
Expect(NearList(c3, c, 1e-15) and dG1 = dG, "G1_D gives the clothoid and the angle derivatives of G1_DD"):
h := 1e-6:
k1 := proc(y1) local q; q := G1([0, 0, 0.3], [2, y1, -0.4]); q[4] + q[5] * q[6] end proc:
Expect(abs(dP[4][4] - (k1(1 + h) - k1(1 - h)) / (2 * h)) < 1e-6 and dP[4][2] = -dP[4][4],
       "G1_D: derivative of the final curvature with respect to y1"):
Expect(ErrorOf(() -> G1_D([1, 1, 0], [1, 1, 0])) = "G1_D failed: invalid_input",
       "G1_D between coincident points"):

for problem in [[G2_3Clothoids, [0, 0, 0.5, 0.2], [6, 2, -1.0, -0.3], 3],
                [G2_2Clothoids, [0, 0, 0, 0.1], [4, 1, 0.3, -0.1], 2],
                [G2_CLC, [-1, 0, -1, 2], [1, 0, 0.3, 0.4], 3]] do
  P := problem[1](problem[2], problem[3]);
  Expect(nops(P) = problem[4] and NearList(P[1][1 .. 4], problem[2], 1e-12) and
         NearList(Quadrature(P[-1], P[-1][6]), problem[3], 1e-9) and
         Joints(P) < 1e-9,
         sprintf("%a is G2 from %a to %a", problem[1], problem[2], problem[3]))
end do:
Expect(ErrorOf(() -> G2_2Clothoids([0, 0, 0.5, 0.2], [6, 2, -1.0, -0.3])) =
       "G2_2Clothoids failed: not_converged", "G2_2Clothoids without a solution"):

# -- Splines ------------------------------------------------------------------

x := [0, 1, 2, 3, 4]:
y := [0, 1, 0.5, 2, 1]:

# the list passes through the points with the angles theta
Through := proc(P, x, y, theta)
  local n;
  n := nops(x);
  evalb(nops(P) = n - 1 and
        NearList(map(c -> c[1], P), x[1 .. n - 1], 1e-12) and
        NearList(map(c -> c[2], P), y[1 .. n - 1], 1e-12) and
        NearList(map(c -> c[3], P), theta[1 .. n - 1], 1e-12) and
        NearList(Quadrature(P[-1], P[-1][6])[1 .. 3], [x[n], y[n], theta[n]],
                 1e-9))
end proc:

theta := SplineAngles(x, y, 0.3, -0.2):
Expect(nops(theta) = 5 and theta[1] = 0.3 and theta[5] = -0.2,
       "SplineAngles keeps the end angles"):
Expect(NearList(SplineAngles(x, y, 0.3, -0.2, theta), theta, 1e-12),
       "SplineAngles with a warm start from the solution"):
Expect(ErrorOf(() -> SplineAngles(x, y, 0.3, -0.2, [0])) =
       "SplineAngles: the guess must have one angle per point",
       "SplineAngles with a guess of the wrong size"):
S := ListG2(x, y, 0.3, -0.2):
Expect(Through(S, x, y, theta) and Joints(S) < 1e-9,
       "ListG2 is G2 through the points, with the angles of SplineAngles"):

# adjoint of the total length (dJ/dL = 1) against a central difference in y[3]
dx, dy, dt := op(SplineAdjoint(x, y, theta, [[1, 0, 0, 0] $ 4])):
h := 1e-6:
yp := subsop(3 = y[3] + h, y):
ym := subsop(3 = y[3] - h, y):
Expect(nops(dx) = 5 and nops(dt) = 2 and
       abs(dy[3] - (ListLength(ListG2(x, yp, 0.3, -0.2)) -
                    ListLength(ListG2(x, ym, 0.3, -0.2))) / (2 * h)) < 1e-6,
       "SplineAdjoint: derivative of the length against a finite difference"):
Expect(ErrorOf(() -> SplineAdjoint(x, y, theta, [[1, 0, 0, 0]])) =
       "SplineAdjoint: G must have n - 1 rows of 4 derivatives",
       "SplineAdjoint with too few rows"):

K := ListG2Kappa(x, y, [0.3, 0.1], [-0.2, -0.1]):
e := Quadrature(K[-1], K[-1][6]):
Expect(nops(K) = 8 and NearList(K[1][1 .. 4], [0, 0, 0.3, 0.1], 1e-12) and
       NearList(e, [4, 1, -0.2, -0.1], 1e-9) and Joints(K) < 1e-9,
       "ListG2Kappa is G2 with the end curvatures"):

for target in ["min_end_dkappa", "min_end_lengths", "min_length",
               "min_kappa2", "min_dkappa2", "min_jerk2"] do
  theta := SplineAnglesOptimal(x, y, target);
  P     := ListG2Optimal(x, y, target);
  Expect(Through(P, x, y, theta) and Joints(P) < 1e-9,
         sprintf("ListG2Optimal %s", target))
end do:
Expect(ErrorOf(() -> ListG2Optimal(x, y, "min_fuel")) =
       sprintf("unknown target min_fuel, one of %a",
               ["min_end_dkappa", "min_end_lengths", "min_length",
                "min_kappa2", "min_dkappa2", "min_jerk2"]),
       "unknown target"):

cx := [0, 2, 4, 4, 2, 0]:
cy := [0, 3, 2, 0, -1, 0]:
theta := SplineAnglesCyclic(cx, cy):
Expect(NearList(SplineAnglesCyclic(cx, cy, theta), theta, 1e-12),
       "SplineAnglesCyclic with a warm start from the solution"):
C := ListG2Cyclic(cx, cy):
Expect(nops(C) = 5 and NearList(map(c -> c[3], C), theta[1 .. 5], 1e-12) and
       Joints(C, closed = true) < 1e-9,
       "ListG2Cyclic is a closed G2 curve"):
Expect(NearList(State(C, ListLength(C) + 0.5, closed = true), State(C, 0.5),
                1e-12),
       "ListEval wraps the abscissae of a closed list"):

# cyclic adjoint of the total length against a central difference in cx[3]
dx, dy := op(SplineAdjointCyclic(cx, cy, theta, [[1, 0, 0, 0] $ 5])):
h := 1e-6:
xp := subsop(3 = cx[3] + h, cx):
xm := subsop(3 = cx[3] - h, cx):
Expect(dx[1] = dx[6] and
       abs(dx[3] - (ListLength(ListG2Cyclic(xp, cy)) -
                    ListLength(ListG2Cyclic(xm, cy))) / (2 * h)) < 1e-6,
       "SplineAdjointCyclic: derivative of the length against a finite difference"):

theta := SplineAngles(x, y, 0.3, -0.2):
Expect(Through(ListG1(x, y, theta), x, y, theta),
       "ListG1 with angles"):
G := ListG1(x, y):
Expect(nops(G) = 4 and Near(Quadrature(G[-1], G[-1][6])[1], 4, 1e-9),
       "ListG1 with guessed angles"):

# -- Closest points ------------------------------------------------------------

line := [0, 0, 0, 0, 0, 4]:
r := ClosestPoint(line, [2, -1], [1, 0]):
Expect(NearList(r[1][1 .. 6], [2, 0, 2, 1, 1, 1], 1e-15) and r[1][7] = true,
       "closest point of a segment"):
Expect(r[2][3] = 0 and r[2][7] = false,
       "closest point behind the start: not orthogonal"):
r := ClosestPoint(line, [2], [1], offset = 0.5):
Expect(NearList(r[1][1 .. 4], [2, 0.5, 2, 0.5], 1e-15),
       "closest point of an offset curve, ISO"):
r := ClosestPoint(line, [2], [1], offset = 0.5, convention = "SAE"):
Expect(NearList(r[1][1 .. 4], [2, -0.5, 2, -1.5], 1e-15),
       "closest point of an offset curve, SAE"):
Expect(ErrorOf(() -> ClosestPoint(line, [1], [1], convention = "XYZ")) =
       "unknown convention XYZ, one of ISO, SAE", "unknown convention"):
Expect(ErrorOf(() -> ClosestPoint(line, [1, 2], [1])) =
       "qx and qy must have the same length", "query points"):

# on a clothoid: q - point along the normal (or the point at an end), t its
# normal component, and no sample of the curve closer
c := [0.5, 0.25, -1.2, 1.5, -2.0, 1.3]:
for q in [[1, 1], [0, -1], [2, 0.3]] do
  r := ClosestPoint(c, [q[1]], [q[2]])[1];
  p := Quadrature(c, r[3]);
  samples := ListEval([c], [seq(c[6] * i / 400, i = 0 .. 400)]);
  Expect(NearList(r[1 .. 2], p[1 .. 2], 1e-12) and
         `if`(r[7],
              Near((q[1] - p[1]) * cos(p[3]) + (q[2] - p[2]) * sin(p[3]), 0,
                   1e-9),
              r[3] = 0 or r[3] = c[6]) and
         Near(r[4], -(q[1] - p[1]) * sin(p[3]) + (q[2] - p[2]) * cos(p[3]),
              1e-12) and
         r[5] <= min(seq(sqrt((samples[1][i] - q[1])^2 +
                              (samples[2][i] - q[2])^2), i = 1 .. 401)) + 1e-12,
         sprintf("closest point of a clothoid to %a", q))
end do:

# beyond the tip of a cusp of the offset curve: the cusp, q off its normal
arc := [0, 0, 0.3, 0.5, 1, 2]:
p := Quadrature(arc, 1.5):
tip := [p[1] - 0.5 * sin(p[3]), p[2] + 0.5 * cos(p[3])]:
q := [tip[1] + 0.3 * cos(p[3]) - 0.1 * sin(p[3]),
      tip[2] + 0.3 * sin(p[3]) + 0.1 * cos(p[3])]:
r := ClosestPoint(arc, [q[1]], [q[2]], offset = 0.5)[1]:
Expect(Near(r[3], 1.5, 1e-12) and Near(r[5], sqrt(0.1), 1e-12) and
       r[7] = false, "closest point at a cusp of the offset curve"):

# the points of a list are on it, at the joints between segments
r := ListClosestPoint(S, x[2 .. 3], y[2 .. 3]):
Expect(Near(r[1][5], 0, 1e-9) and member(r[1][6], [1, 2]) and
       Near(r[2][5], 0, 1e-9) and member(r[2][6], [2, 3]),
       "the points of a list are on it"):
iso := ListClosestPoint(S, [2.5], [0.5], offset = -0.2)[1]:
sae := ListClosestPoint(S, [2.5], [0.5], offset = 0.2, convention = "SAE")[1]:
Expect(NearList(iso[1 .. 3], sae[1 .. 3], 1e-14) and Near(iso[4], -sae[4], 1e-14),
       "SAE is ISO with the offset and t negated"):

r := ListClosestPointInRange(S, [x[1]], [y[1]], 2, 3)[1]:
Expect(member(r[6], [2, 3]) and r[3] >= S[1][6] - 1e-12 and r[5] > 0.5,
       "closest point in a range of segments"):
Expect(ErrorOf(() -> ListClosestPointInRange(S, [0], [0], 3, 2)) =
       "ListClosestPointInRange failed: invalid_input",
       "no wrap on an open list"):
r := ListClosestPointInRange(C, [0.5], [-0.2], 5, 1, closed = true)[1]:
Expect(member(r[6], [5, 1]), "a closed list wraps the range of segments"):

r := ListClosestPointInSRange(S, [x[5]], [y[5]], 0.5, 1.0)[1]:
Expect(r[3] = 1.0, "closest point in a range of abscissae"):
L := ListLength(C):
r := ListClosestPointInSRange(C, [2], [3], L - 0.5, 0.5, closed = true)[1]:
Expect(r[3] >= L - 0.5 or r[3] <= 0.5,
       "a closed list wraps the range of abscissae"):

# -- Intersections -------------------------------------------------------------

lx := [-2, 0, 0, 0, 0, 4]:
circle := [1, 0, evalf(Pi / 2), 1, 0, evalf(2 * Pi)]:
X := Intersect(lx, circle):
Expect(nops(X) = 3 and abs(X[1][1] - 1) < 1e-12 and abs(X[1][3] + 1) < 1e-12 and
       X[1][5] = false,
       "Intersect of a line and a circle (passing (1, 0) at both ends)"):
X := Intersect(lx, circle, offset1 = 0.5, convention = "SAE"):
Expect(nops(X) = 2 and abs(X[1][4] + 0.5) < 1e-12, "Intersect with an SAE offset"):
Expect(Collision(lx, circle) and not Collision([-2, 3, 0, 0, 0, 4], circle),
       "Collision"):
S := ListG2([0, 1, 2, 3, 4], [0, 1, 0.5, 2, 1], 0.3, -0.2):
X := ListIntersect(S, S):
Expect(nops(X) = 1 and X[1][7] and abs(X[1][8] - ListLength(S)) < 1e-9,
       "ListIntersect of a list and itself: one shared stretch"):
X := ListIntersect(S, [[2.5, -1, evalf(Pi / 2), 0, 0, 4]]):
Expect(nops(X) = 1 and X[1][5] = 3 and X[1][6] = 1,
       "ListIntersect with 1-based segments"):
Expect(not ListCollision(S, S, offset1 = 0.1, offset2 = -0.1),
       "ListCollision of the offsets on the two sides"):
Expect(ErrorOf(() -> Intersect(lx, circle, convention = "XYZ")) =
       "unknown convention XYZ, one of ISO, SAE", "Intersect with an unknown convention"):

# -- Files ---------------------------------------------------------------------

S := ListG2([0, 1, 2, 3, 4], [0, 1, 0.5, 2, 1], 0.3, -0.2):
file := FileTools:-TemporaryFilename():
ListSave(S, file):
B := ListLoad(file):
Expect(nops(B) = nops(S) and
       max(seq(seq(abs(B[i][j] - S[i][j]), j = 1 .. 6), i = 1 .. nops(S))) < 1e-12,
       "ListLoad gives back the list of ListSave"):
ListExportTable(S, file):
T := ListImportTable(file):  # S is passed with Digits digits, written and read back exactly
Expect(nops(T) = nops(S) and
       max(seq(seq(abs(T[i][j] - S[i][j]), j = 1 .. 6), i = 1 .. nops(S))) < 1e-14,
       "ListImportTable gives back the list of ListExportTable"):
ListExportTable(T, file):
Expect(ListImportTable(file) = T, "ListImportTable is exact"):
Expect(ErrorOf(() -> ListLoad(file)) = "ListLoad failed: invalid_input at line 1",
       "ListLoad of a table names the line"):
# more clothoids than the first capacity of ListLoad
long := [seq([i, 0, 0, 0, 0, 1], i = 0 .. 99)]:
ListSave(long, file):
Expect(nops(ListLoad(file)) = 100, "ListLoad of 100 clothoids"):
FileTools:-Remove(file):
Expect(ErrorOf(() -> ListLoad(file)) = "ListLoad failed: io_error",
       "ListLoad of a missing file"):

# -- Parts, breakpoints and offset curves of lists ------------------------------

S := ListG2(x, y, 0.3, -0.2):
len := ListLength(S):
T := ListTrim(S, 0.5, len - 0.5):
Expect(nops(T) = nops(S) and Near(ListLength(T), len - 1, 1e-12) and
       NearList(State(T, 1.0), State(S, 1.5), 1e-12),
       "ListTrim of an open list"):
Expect(ErrorOf(() -> ListTrim(S, 2, 1)) = "ListTrim failed: invalid_input",
       "ListTrim of a reversed range"):
Expect(nops(ListTrim(C, 0.2, 0.1, closed = true)) = nops(C) + 1 and
       Near(ListLength(ListTrim(C, 0.2, 0.1, closed = true)),
            ListLength(C) - 0.1, 1e-12),
       "ListTrim across the closing point"):

P := ListFromCurvature([0, 0, 0], [0, 1, 3], [0, 1, -1]):
Expect(nops(P) = 2 and Joints(P) < 1e-12 and
       NearList(State(P, 3)[3 .. 4], [0.5, -1], 1e-14),
       "ListFromCurvature: continuous, the angle is the integral of the curvature"):
Expect(NearList(Quadrature(P[1], 1)[1 .. 2], State(P, 1)[1 .. 2], 1e-12),
       "ListFromCurvature against the quadrature"):
Expect(ErrorOf(() -> ListFromCurvature([0, 0, 0], [0, 1], [0])) =
       "s and kappa must have the same length", "ListFromCurvature lengths"):

s := [0, seq(add(S[j][6], j = 1 .. k), k = 1 .. nops(S))]:
E := ListEval(S, s):
R := ListFromNodes(E[1], E[2], s, E[3], E[4]):
Expect(nops(R) = nops(S) and
       max(seq(seq(abs(R[k][j] - S[k][j]), j = 1 .. 6), k = 1 .. nops(S))) < 1e-12,
       "ListFromNodes gives back the list of its breakpoints"):

g := ListJointGaps(S):
Expect(nops(g) = nops(S) and
       max(seq(seq(abs(g[k][j]), j = 1 .. 4), k = 1 .. nops(S) - 1)) < 1e-9 and
       NearList(g[-1][1 .. 2], [x[1] - x[-1], y[1] - y[-1]], 1e-12),
       "ListJointGaps of a G2 spline: only the closing gap"):
Expect(max(map(abs, ListJointGaps(C)[-1])) < 1e-9,
       "ListJointGaps of a closed spline"):

# segments, circle arcs and biarcs
Expect(NearList(Segment([1, 2], [4, 6]), [1, 2, evalf(arctan(4, 3)), 0, 0, 5], 1e-15),
       "Segment"):
Expect(ErrorOf(() -> Segment([1, 2], [1, 2])) = "Segment failed: invalid_input",
       "Segment between coincident points"):
a := ArcG1([1, 0, Pi / 2], [0, 1]):
Expect(Near(a[4], 1, 1e-14) and Near(a[6], evalf(Pi / 2), 1e-14), "ArcG1"):
a := Arc3P([1, 0], [0, 1], [-1, 0]):
Expect(Near(a[4], 1, 1e-14) and Near(a[6], evalf(Pi), 1e-14), "Arc3P"):
Expect(ErrorOf(() -> Arc3P([0, 0], [3, 3], [1, 1])) = "Arc3P failed: invalid_input",
       "Arc3P on aligned points out of order"):
B := Biarc([1, 0, Pi / 2], [-1, 0, -Pi / 2]):
Expect(nops(B) = 2 and Near(ListLength(B), evalf(Pi), 1e-14) and
       Near(B[2][2], 1, 1e-14), "Biarc"):
B := Biarc3P([0, 0], [1, 1], [2, 0]):
Expect(NearList(B[2][1 .. 2], [1, 1], 1e-14) and
       NearList(map(v -> v[1], ListEval(B, [ListLength(B)])[1 .. 2]), [2, 0], 1e-13),
       "Biarc3P"):
B := ListBiarc([0, 1, 2, 3], [0, 1, 0, 1]):
Expect(nops(B) = 6 and max(map(c -> abs(c[5]), B)) = 0 and
       NearList(map(v -> v[1], ListEval(B, [ListLength(B)])[1 .. 2]), [3, 1], 1e-13),
       "ListBiarc with guessed angles"):
Expect(nops(ListBiarc([0, 1, 2], [0, 1, 0], [0, 0, 0])) = 4,
       "ListBiarc with angles"):

# Reeds-Shepp paths: straight back, and the two methods
RS := ReedsShepp([0, 0, 0], [-5, 0, 0], 1):
Expect(Near(ListLength(RS[1]), 5, 1e-14) and nops(RS[3]) = nops(RS[1]) and
       length(RS[2]) = nops(RS[1]) and member(true, RS[3]), "ReedsShepp straight back"):
RS := ReedsShepp([1, 1, 0], [3, 3, Pi / 2], 0.5):
Expect(Near(ListLength(RS[1]), evalf(Pi), 1e-14), "ReedsShepp quarter circle"):
Expect(Near(ReedsSheppLength([0, 0, 0], [-1, 2, 1], 1.5),
            ReedsSheppLength([0, 0, 0], [-1, 2, 1], 1.5, method = "exhaustive"), 1e-12),
       "ReedsSheppLength with both methods"):
Expect(ErrorOf(() -> ReedsShepp([0, 0, 0], [1, 1, 0], 0)) = "ReedsShepp failed: invalid_input",
       "ReedsShepp with k_max = 0"):
RS := ReedsSheppToPoint([0, 0, 0], [3, 1], 1):
Expect(Near(ListLength(RS[1]), ReedsSheppLengthToPoint([0, 0, 0], [3, 1], 1), 1e-13) and
       nops(RS[1]) >= 2 and
       ReedsSheppLengthToPoint([0, 0, 0], [3, 1], 1) <= ReedsSheppLength([0, 0, 0], [3, 1, 0.7], 1) + 1e-12,
       "ReedsSheppToPoint"):

# polylines
PL := ListPolyline([0, 1, 2, 3], [0, 0, 1, 1]):
Expect(nops(PL) = 3 and Near(ListLength(PL), evalf(2 + sqrt(2)), 1e-14) and
       max(map(c -> abs(c[4]) + abs(c[5]), PL)) = 0, "ListPolyline"):
Expect(ErrorOf(() -> ListPolyline([0, 1, 1], [0, 0, 0])) = "ListPolyline failed: invalid_input",
       "ListPolyline with coincident points"):
Expect(nops(ListPolylineApprox([[2, 0, Pi / 2, 0.5, 0, 4 * Pi]], 0.01)) = 32 and
       nops(ListPolylineApprox([[2, 0, Pi / 2, 0.5, 0, 4 * Pi]], 0.0001)) > 64,
       "ListPolylineApprox"):

# Dubins paths: a half circle to the left, and the gradient of the length
DP := Dubins([0, 0, 0], [0, 2, Pi], 1):
Expect(nops(DP[1]) = 3 and DP[2] = "LSL" and Near(ListLength(DP[1]), evalf(Pi), 1e-14),
       "Dubins"):
DP := Dubins([0, 0, 0.3], [4, 1, -0.5], 1.5):
Expect(Near(DP[3][1], (ListLength(Dubins([0, 0, 0.3 + 1e-6], [4, 1, -0.5], 1.5)[1]) -
                      ListLength(Dubins([0, 0, 0.3 - 1e-6], [4, 1, -0.5], 1.5)[1])) / 2e-6,
            1e-6),
       "Dubins gradient"):
Expect(ErrorOf(() -> Dubins([0, 0, 0], [1, 1, 0], 0)) = "Dubins failed: invalid_input",
       "Dubins with k_max = 0"):

DP := Dubins3P([0, 0, 0], [2, 1], [4, 0, -1], 1):
Expect(nops(DP[1]) = 6 and nops(DP[2]) = 2 and DP[3] > 0 and
       NearList(DP[1][4][1 .. 2], [2, 1], 1e-14) and
       ListLength(DP[1]) <= ListLength(Dubins3P([0, 0, 0], [2, 1], [4, 0, -1], 1, method = "sample")[1]) + 1e-12,
       "Dubins3P"):
Expect(ErrorOf(() -> Dubins3P([0, 0, 0], [2, 1], [4, 0, -1], 1, method = "fast")) <> "",
       "Dubins3P with an unknown method"):
R := DubinsRoute([0, 3, 6, 6, 2], [0, 2, 0, 4, 5], 0, Pi, 0.5):
Expect(nops(R) = 12 and NearList(R[4][1 .. 2], [3, 2], 1e-9) and
       max(map(abs, map(g -> op(g[1 .. 3]), ListJointGaps(R)[1 .. -2]))) < 1e-9,
       "DubinsRoute: through the points, G1"):
Expect(ErrorOf(() -> DubinsRoute([0, 1], [0, 1], 0, 0, -1)) = "DubinsRoute failed: invalid_input",
       "DubinsRoute with k_max < 0"):
Expect(ErrorOf(() -> G1([0, 0], [1, 1, 0])) = "p0 must be a pose [x, y, theta]", "G1 with a point for a pose"):

RS := ReedsShepp([0, 0, 0], [-6, -2.5, 0], 1 / 4.5):
q := ReedsSheppPose(RS, ListLength(RS[1])):
Expect(NearList(q[1 .. 2], [-6, -2.5], 1e-9) and Near(q[3] - 2 * Pi * round(q[3] / (2 * Pi)), 0, 1e-9),
       "ReedsSheppPose at the goal"):
Expect(ReedsSheppPose(RS, ListLength(RS[1]) / 2)[4] = true and ReedsSheppPose(RS, 0)[4] = false,
       "ReedsSheppPose: backward in the middle of the parking"):

# the half circle of radius 2 offset by 1: towards the center a half circle of
# radius 1, away from it one of radius 3
half := [[2, 0, Pi / 2, 0.5, 0, 2 * Pi]]:
Expect(Near(ListLength(half, offset = 1), evalf(Pi), 1e-14) and
       Near(ListLength(half, offset = 1, convention = "SAE"), evalf(3 * Pi),
            1e-13),
       "ListLength of an offset curve"):
Expect(NearList(ListBoundingBox(half), [-2, 0, 2, 2], 1e-14) and
       NearList(ListBoundingBox(half, offset = 1), [-1, 0, 1, 1], 1e-14),
       "ListBoundingBox of a half circle and of its offset curve"):

s := ListSample(half, 0.1, infinity):
Expect(s[1] = 0 and Near(s[-1], evalf(2 * Pi), 1e-14) and
       max(seq(s[i + 1] - s[i], i = 1 .. nops(s) - 1)) <= 0.2 * (1 + 1e-12),
       "ListSample: the turn of a circle of radius 2 bounds the steps"):
s := ListSample(half, infinity, 0.25, offset = 1):
Expect(max(seq(s[i + 1] - s[i], i = 1 .. nops(s) - 1)) <= 0.5 * (1 + 1e-12),
       "ListSample: the length of the offset curve bounds the steps"):
s := ListSample(S, 0.01, 0.01):
Expect(nops(s) > 100 and
       `subset`({op(map(v -> round(v * 10^9), [0, seq(add(S[j][6], j = 1 .. k), k = 1 .. nops(S))]))},
                {op(map(v -> round(v * 10^9), s))}),
       "ListSample: more than one call, the breakpoints among the abscissae"):
Expect(ErrorOf(() -> ListSample(S, 0, 1)) = "ListSample failed: invalid_input",
       "ListSample: bound not positive"):

# -- Documentation -------------------------------------------------------------

# every command has a description, shown by Describe(Clothoids)
for e in [exports(Clothoids)] do
  Expect([op(5, eval(Clothoids[e]))] <> [], sprintf("description of %a", e))
end do:

# the help database next to the archive has a page for every command
help_database := "":
for entry in [libname] do
  dir := `if`(FileTools:-IsDirectory(entry), entry,
              FileTools:-ParentDirectory(entry));
  if FileTools:-Exists(cat(dir, "/Clothoids.mla")) and
     FileTools:-Exists(cat(dir, "/Clothoids.help")) then
    help_database := cat(dir, "/Clothoids.help");
    break
  end if
end do:
if help_database <> "" then
  topics := HelpTools:-Database:-GetTopics(help_database);
  Expect(member("Clothoids", topics), "help page of the package");
  for e in [exports(Clothoids)] do
    Expect(member(cat("Clothoids,", e), topics), sprintf("help page of %a", e))
  end do
elif clothoids_package = "" then
  Expect(false, "the toolbox has its help pages")
end if:

# the examples of the help pages (the lines "    > ...") run
help_source := cat("", getenv("CLOTHOIDS_MAPLE_HELP_SOURCE")):
if help_source <> "" then
  for help_page in FileTools:-ListDirectory(help_source,
                                            'returnonly' = "*.txt") do
    for help_line in StringTools:-Split(
                       FileTools:-Text:-ReadFile(cat(help_source, "/",
                                                     help_page)), "\n") do
      if StringTools:-IsPrefix("    > ", help_line) then
        example_error := ErrorOf(() -> parse(help_line[7 .. -1], 'statement'));
        Expect(example_error = "", sprintf("example of %s: %s %s", help_page,
                                           help_line[7 .. -1], example_error))
      end if
    end do
  end do
end if:

if failures = 0 then
  printf("all Maple checks passed\n")
else
  printf("%d Maple checks failed\n", failures)
end if:
# the exit status for CTest; in a worksheet quit would not end the session
if not IsWorksheetInterface() then
  `quit`(`if`(failures = 0, 0, 1))
end if:
