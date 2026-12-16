# Example of the Maple package, installed as a toolbox (see Clothoids.mpl and
# docs/BINDINGS.md). Without the toolbox, read the source and set the path of the C
# library built with -DCLOTHOIDS_BUILD_C_API=ON instead:
#   read "Clothoids.mpl":
#   Clothoids:-SetLibrary("build/bindings/c/libclothoids_c.so"):  # .dylib on macOS
with(Clothoids):

# Fresnel integrals: [C(1), S(1)] = [0.7798934004, 0.4382591474]
Fresnel(1.0);

# G2 Hermite interpolation with three clothoids
P := G2_3Clothoids([0, 0, 0.5, 0.2], [6, 2, -1.0, -0.3]):
L := ListLength(P);
ListEval(P, [L]);  # ends at x = 6, y = 2, theta = -1, kappa = -0.3

# G2 spline through points, assigned end angles
x := [0, 1, 2, 3, 4, 5]:
y := [0, 1, 0, -1, 0, 1]:
S := ListG2(x, y, 0.0, 0.8):

# spline minimizing the integral of the squared jerk
J := ListG2Optimal(x, y, "min_jerk2"):

# plot the two curves and the curvature of the first one
s := [seq(ListLength(S) * i / 200, i = 0 .. 200)]:
e := ListEval(S, s):
sj := [seq(ListLength(J) * i / 200, i = 0 .. 200)]:
ej := ListEval(J, sj):
plots:-display(
  plot(zip((a, b) -> [a, b], e[1], e[2]), color = blue),
  plot(zip((a, b) -> [a, b], ej[1], ej[2]), color = red),
  plots:-pointplot(zip((a, b) -> [a, b], x, y), symbol = solidcircle),
  scaling = constrained);
plot(zip((a, b) -> [a, b], s, e[4]), labels = ["s", "kappa"]);

# abscissa s and lateral offset t (positive on the left) of a point
cp := ListClosestPoint(S, [2.5], [0.5])[1];
cp[3], cp[4];
