function tests = test_clothoids
% Unit tests of the MATLAB classes, run by CTest (matlab_bindings) or with
%   addpath(<toolbox folder of the build>); runtests('test_clothoids')
% The results are checked against MATLAB's own quadrature and against the geometry they must have (end points,
% angles, curvature continuity), so that a wrong marshalling of the arrays shows up.
tests = functiontests(localfunctions);
end

% -- Helpers -----------------------------------------------------------------------------------------------------------

% Final state [x y theta kappa] of a curve.
function S = end_state(C)
S = [C.x_end() C.y_end() C.theta_end() C.kappa_end()];
end

% Largest curvature jump between consecutive clothoids of a nseg x 6 matrix of segments.
function j = curvature_jump(P)
kappa_end = P(1:end - 1, 4) + P(1:end - 1, 5) .* P(1:end - 1, 6);
j = max([0; abs(kappa_end - P(2:end, 4))]);
end

% Largest position gap between consecutive clothoids of a list.
function g = position_gap(list)
g = 0;
for i = 1:list.num_segments() - 1
    a = list.get(i);
    b = list.get(i + 1);
    g = max(g, hypot(a.x_end() - b.x_begin(), a.y_end() - b.y_begin()));
end
end

function check_G2_solution(tc, list, p0, p1)
tc.verifyEqual([list.x_begin() list.y_begin() list.theta_begin() list.kappa_begin()], p0, 'AbsTol', 1e-12);
tc.verifyEqual(end_state(list), p1, 'AbsTol', 1e-8);
tc.verifyLessThan(curvature_jump(list.segments()), 1e-8);
tc.verifyLessThan(position_gap(list), 1e-10);
end

% -- Fresnel integrals -------------------------------------------------------------------------------------------------

function testFresnel(tc)
[C, S] = FresnelCS([0 1 2]);
tc.verifySize(C, [1 3]);
tc.verifyEqual(C, [0 0.7798934003768228 0.4882534060753408], 'AbsTol', 1e-14);
tc.verifyEqual(S, [0 0.4382591473903548 0.3434156783636982], 'AbsTol', 1e-14);
tc.verifySize(FresnelCS([0; 1]), [2 1]);  % the size of x
end

function testGeneralizedFresnel(tc)
a = 1.3;
b = -0.4;
c = [0.7 -0.2];
[X, Y] = FresnelCS(5, a, b, c);
tc.verifySize(X, [5 2]);
for j = 1:2
    phase = @(t) a / 2 * t.^2 + b * t + c(j);
    for k = 0:4
        Xk = integral(@(t) t.^k .* cos(phase(t)), 0, 1, 'AbsTol', 1e-15, 'RelTol', 1e-13);
        Yk = integral(@(t) t.^k .* sin(phase(t)), 0, 1, 'AbsTol', 1e-15, 'RelTol', 1e-13);
        tc.verifyEqual(X(k + 1, j), Xk, 'AbsTol', 1e-12);
        tc.verifyEqual(Y(k + 1, j), Yk, 'AbsTol', 1e-12);
    end
end
end

% -- ClothoidCurve -----------------------------------------------------------------------------------------------------

function testCurve(tc)
C = ClothoidCurve([1, 2, 0.3, 0.1], 0.05, 4);
tc.verifyEqual(C.get_pars(), [1 2 0.3 0.1 0.05 4]);
[x0, y0, theta0, kappa0, dkappa, L] = C.get_pars();
tc.verifyEqual([x0 y0 theta0 kappa0 dkappa L], [1 2 0.3 0.1 0.05 4]);
tc.verifyEqual(C.length(), 4);
tc.verifyEqual(C.dkappa(), 0.05);
tc.verifyEqual(C.kappa_end(), 0.1 + 0.05 * 4, 'AbsTol', 1e-15);
% the end point against the quadrature of the definition
theta = @(s) 0.3 + 0.1 * s + 0.05 / 2 * s.^2;
xe = 1 + integral(@(s) cos(theta(s)), 0, 4, 'AbsTol', 1e-14);
ye = 2 + integral(@(s) sin(theta(s)), 0, 4, 'AbsTol', 1e-14);
tc.verifyEqual([C.x_end() C.y_end()], [xe ye], 'AbsTol', 1e-12);
tc.verifyEqual(C.integral_curvature2(), integral(@(s) (0.1 + 0.05 * s).^2, 0, 4), 'AbsTol', 1e-12);
[kmin, kmax] = C.kappa_range();
tc.verifyEqual([kmin kmax], [0.1 0.3], 'AbsTol', 1e-15);
tc.verifyEqual(C.theta_range(), [0.3 theta(4)], 'AbsTol', 1e-14);
% a default curve is a point
D = ClothoidCurve();
tc.verifyEqual(D.get_pars(), zeros(1, 6));
D.build([0, 0, 0, 1], 0, pi);  % half circle
tc.verifyEqual([D.x_end() D.y_end()], [0 2], 'AbsTol', 1e-14);
end

function testCurveG1(tc)
C = ClothoidCurve();
iter = C.build_G1([0, 0, 0], [1, 1, pi / 2]);
tc.verifyGreaterThan(iter, 0);
tc.verifyEqual(end_state(C), [1 1 pi / 2 C.kappa_end()], 'AbsTol', 1e-10);
% coincident points: an error, and the curve is unchanged
pars = C.get_pars();
tc.verifyError(@() C.build_G1([1, 1, 0], [1, 1, 0]), 'clothoids:invalid_input');
tc.verifyEqual(C.get_pars(), pars);
% with derivatives: the same arc, and the mixed derivative of the length against a finite difference
[~, D, DD] = C.build_G1_DD([0, 0, 0], [1, 1, pi / 2]);
tc.verifyEqual(size(D), [4 2]);
tc.verifyEqual(size(DD), [4 3]);
h = 1e-5;
E = ClothoidCurve();
[~, Dp] = E.build_G1_DD([0, 0, 0], [1, 1, pi / 2 + h]);
[~, Dm] = E.build_G1_DD([0, 0, 0], [1, 1, pi / 2 - h]);
tc.verifyEqual(DD(1, 2), (Dp(1, 1) - Dm(1, 1)) / (2 * h), 'AbsTol', 1e-6);
% point derivatives: the angle derivatives of build_G1_DD, and d kappa1 / d y1 against a finite difference
[~, D1, DP] = C.build_G1_D([0, 0, 0], [1, 1, pi / 2]);
tc.verifyEqual(D1, D);
tc.verifyEqual(size(DP), [4 4]);
tc.verifyEqual(DP(:, 1:2), -DP(:, 3:4));
h = 1e-6;
E.build_G1([0, 0, 0], [1, 1 + h, pi / 2]);
kp = E.kappa_end();
E.build_G1([0, 0, 0], [1, 1 - h, pi / 2]);
km = E.kappa_end();
tc.verifyEqual(DP(4, 4), (kp - km) / (2 * h), 'AbsTol', 1e-6);
end

function testCurveTransformations(tc)
C = ClothoidCurve([0, 0, 0.2, 0.3], -0.1, 2);
C.trim(0.5, 1.5);
tc.verifyEqual(C.length(), 1, 'AbsTol', 1e-15);
tc.verifyEqual(C.kappa_begin(), 0.3 - 0.1 * 0.5, 'AbsTol', 1e-15);
C.change_origin(5, 6);
tc.verifyEqual([C.x_begin() C.y_begin()], [5 6]);
C.translate(-5, -6);
C.rotate(pi / 2, 0, 0);
tc.verifyEqual([C.x_begin() C.y_begin()], [0 0], 'AbsTol', 1e-15);
xe = C.x_end();
C.scale(2);
tc.verifyEqual(C.length(), 2, 'AbsTol', 1e-15);
tc.verifyEqual(C.x_end(), 2 * xe, 'AbsTol', 1e-14);
[x1, y1] = C.eval(C.length());
C.reverse();
tc.verifyEqual([C.x_begin() C.y_begin()], [x1 y1], 'AbsTol', 1e-14);
tc.verifyError(@() C.scale(0), 'clothoids:invalid_input');
end

% -- Handles -----------------------------------------------------------------------------------------------------------

function testHandleSemantics(tc)
A = ClothoidCurve([0, 0, 0, 0], 0, 1);
B = A;  % the same curve
B.translate(1, 0);
tc.verifyEqual(A.x_begin(), 1);
C = A.copy();  % an independent curve
C.translate(1, 0);
tc.verifyEqual(A.x_begin(), 1);
tc.verifyEqual(C.x_begin(), 2);
L = ClothoidList();
L.push_back(A);
M = copy(L);
M.push_back(1, 0, 1);
tc.verifyEqual(L.num_segments(), 1);
tc.verifyEqual(M.num_segments(), 2);
% save and load build new objects
f = [tempname '.mat'];
tc.addTeardown(@() delete(f));
L.make_closed();
save(f, 'A', 'L');
S = load(f);
tc.verifyEqual(S.A.get_pars(), A.get_pars());
tc.verifyEqual(S.L.segments(), L.segments());
tc.verifyTrue(S.L.is_closed());
S.A.translate(1, 0);
tc.verifyEqual(A.x_begin(), 1);
% an unknown object
tc.verifyError(@() ClothoidCurveMexWrapper('length', uint64(123456)), 'clothoids:argument');
end

% -- Splines and lists -------------------------------------------------------------------------------------------------

function testSplineAngles(tc)
x = [0 1 2 3 4];
y = [0 1 0.5 2 1];
[theta, iter] = ClothoidList.spline_angles_G2(x, y, 0.3, -0.2);
tc.verifyGreaterThan(iter, 0);
tc.verifySize(theta, [1 5]);
tc.verifyEqual(theta([1 end]), [0.3 -0.2]);
% the G1 list with these angles is G2
L = ClothoidList();
L.build_G1(x, y, theta);
tc.verifyLessThan(curvature_jump(L.segments()), 1e-8);
% warm start from the solution: one Newton step, the same angles
[tw, iw] = ClothoidList.spline_angles_G2(x, y, 0.3, -0.2, theta);
tc.verifyEqual(iw, 1);
tc.verifyEqual(tw, theta, 'AbsTol', 1e-12);
tc.verifyError(@() ClothoidList.spline_angles_G2(x, y, 0.3, -0.2, [0 0]), 'clothoids:invalid_input');
% adjoint of the total length (dJ/dL = 1) against a central difference in y(3)
G = [ones(4, 1) zeros(4, 3)];
[dx, dy, dtheta] = ClothoidList.spline_adjoint_G2(x, y, theta, G);
tc.verifySize(dx, [1 5]);
tc.verifySize(dtheta, [1 2]);
h = 1e-6;
yp = y;
yp(3) = yp(3) + h;
ym = y;
ym(3) = ym(3) - h;
tc.verifyEqual(dy(3), (spline_length(x, yp) - spline_length(x, ym)) / (2 * h), 'AbsTol', 1e-6);
tc.verifyError(@() ClothoidList.spline_adjoint_G2(x, y, ClothoidList.guess_spline_angles(x, y), G), ...
               'clothoids:not_converged');
theta = ClothoidList.spline_angles_G2_optimal(x', y', "min_kappa2");  % a string target, column vectors
tc.verifySize(theta, [5 1]);
xc = [0 2 4 4 2 0];
yc = [0 3 2 0 -1 0];
theta = ClothoidList.spline_angles_G2_cyclic(xc, yc);
% cyclic adjoint of the total length against a central difference in xc(3)
[dx, dy] = ClothoidList.spline_adjoint_G2_cyclic(xc, yc, theta, [ones(5, 1) zeros(5, 3)]);
tc.verifyEqual([dx(1) dy(1)], [dx(end) dy(end)]);
xp = xc;
xp(3) = xp(3) + h;
xm = xc;
xm(3) = xm(3) - h;
tc.verifyEqual(dx(3), (cyclic_length(xp, yc) - cyclic_length(xm, yc)) / (2 * h), 'AbsTol', 1e-6);
tc.verifyEqual(mod(theta(end) - theta(1), 2 * pi), 0, 'AbsTol', 1e-10);
tc.verifySize(ClothoidList.guess_spline_angles(x, y), [1 5]);
end

function testListG1(tc)
x = [0 1 2 3 4];
y = [0 1 0.5 2 1];
L = ClothoidList();
L.build_G1(x, y);
tc.verifyEqual(L.num_segments(), 4);
P = L.segments();
tc.verifyEqual(P(:, 1:2), [x(1:4)' y(1:4)'], 'AbsTol', 1e-12);
tc.verifyLessThan(position_gap(L), 1e-10);
tc.verifyEqual(L.abscissae(), [0 cumsum(P(:, 6))'], 'AbsTol', 1e-12);
tc.verifyEqual(L.find_segment([0 L.length()]), [1 4]);
% segment by segment, with the angles of the list at the points
s = L.abscissae();
M = ClothoidList();
M.push_back(L.get(1));
for i = 3:5
    M.push_back_G1([x(i), y(i), L.theta(s(i))]);
end
tc.verifyEqual(M.segments(), P, 'AbsTol', 1e-10);
end

function testArcsAndBiarcs(tc)
C = ClothoidCurve();
C.build_segment([1, 2], [4, 6]);
tc.verifyEqual(C.get_pars(), [1 2 atan2(4, 3) 0 0 5], 'AbsTol', 1e-15);
C.build_arc_G1([1, 0, pi / 2], [0, 1]);
P = C.get_pars();
tc.verifyEqual(P([4 6]), [1 pi / 2], 'AbsTol', 1e-14);
C.build_arc_3P([1, 0], [0, 1], [-1, 0]);
tc.verifyEqual(C.length(), pi, 'AbsTol', 1e-14);
[x, y] = C.eval(C.length());
tc.verifyEqual([x y], [-1 0], 'AbsTol', 1e-14);
tc.verifyError(@() C.build_arc_3P([0, 0], [3, 3], [1, 1]), 'clothoids:invalid_input');
tc.verifyError(@() C.build_segment([0, 0], [0, 0]), 'clothoids:invalid_input');
% biarcs: two circle arcs with a common tangent
L = ClothoidList();
L.build_biarc([1, 0, pi / 2], [-1, 0, -pi / 2]);
tc.verifyEqual(L.num_segments(), 2);
tc.verifyEqual(L.length(), pi, 'AbsTol', 1e-14);
L.build_biarc_3P([0, 0], [1, 1], [2, 0]);
P = L.segments();
tc.verifyEqual(P(2, 1:2), [1 1], 'AbsTol', 1e-14);
tc.verifyEqual(P(:, 5), [0; 0]);
L.push_back_biarc([3, 1, pi / 2]);
L.push_back_biarc([5, 0, 0], [6, 1, 0]);
tc.verifyEqual(L.num_segments(), 6);
x = [0 1 2 3];
y = [0 1 0 1];
L.build_biarc_G1(x, y);
tc.verifyEqual(L.num_segments(), 6);
s = L.abscissae();
[xs, ys] = L.eval(s(1:2:end));
tc.verifyEqual([xs; ys], [x; y], 'AbsTol', 1e-13);
L.build_biarc_G1(x, y, [0 0 0 0]);
s = L.abscissae();
tc.verifyEqual(L.theta(s(3)), 0, 'AbsTol', 1e-14);
tc.verifyError(@() L.build_biarc_G1([0 1 1], [0 0 0]), 'clothoids:invalid_input');
end

function testPolyline(tc)
P = ClothoidList();
P.build_polyline([0 1 2 3], [0 0 1 1]);
tc.verifyEqual(P.num_segments(), 3);
tc.verifyEqual(P.length(), 2 + sqrt(2), 'AbsTol', 1e-14);
P.push_back_segment([3, 4]);
tc.verifyEqual(P.num_segments(), 4);
tc.verifyError(@() P.build_polyline([0 1 1], [0 0 0]), 'clothoids:invalid_input');
C = ClothoidCurve([2, 0, pi / 2, 0.5], 0, 4 * pi);
P.build_polyline(C, 0.01);
tc.verifyEqual(P.num_segments(), 32);
L = ClothoidList();
L.push_back(C);
P.build_polyline(L, 0.01);
tc.verifyEqual(P.num_segments(), 32);
tc.verifyError(@() P.build_polyline(P, 0.01), 'clothoids:invalid_input');
end

function testReedsShepp(tc)
L = ClothoidList();
[word, reverse] = L.build_reeds_shepp([0, 0, 0], [-5, 0, 0], 1);
tc.verifyClass(word, 'char');
tc.verifyClass(reverse, 'logical');
tc.verifyEqual(numel(word), L.num_segments());
tc.verifyEqual(L.length(), 5, 'AbsTol', 1e-14);
P = L.segments();
tc.verifyTrue(any(reverse(:) & P(:, 6) > 0));
L.build_reeds_shepp([1, 1, 0], [3, 3, pi / 2], 0.5);
tc.verifyEqual(L.length(), pi, 'AbsTol', 1e-14);
x1 = [-1 3; 0.5 2];
y1 = [2 1; -0.2 0];
t1 = [1 -2; 3 0];
La = ClothoidList.reeds_shepp_length([0, 0, 0], x1, y1, t1, 1.5);
Le = ClothoidList.reeds_shepp_length([0, 0, 0], x1, y1, t1, 1.5, 'exhaustive');
tc.verifySize(La, [2 2]);
tc.verifyEqual(La, Le, 'AbsTol', 1e-12);
L.build_reeds_shepp([0, 0, 0], [-1, 2, 1], 1.5, 'exhaustive');
tc.verifyEqual(L.length(), La(1, 1), 'AbsTol', 1e-12);
tc.verifyError(@() L.build_reeds_shepp([0, 0, 0], [1, 1, 0], 0), 'clothoids:invalid_input');
tc.verifyError(@() L.build_reeds_shepp([0, 0, 0], [1, 1, 0], 1, 'fast'), 'clothoids:argument');
% to a point, the final heading free
[word, reverse] = L.build_reeds_shepp_to_point([0, 0, 0], [3, 1], 1);
tc.verifyEqual(numel(word), numel(reverse));
Lp = ClothoidList.reeds_shepp_length_to_point([0, 0, 0], [3 0.5], [1 -0.2], 1);
tc.verifySize(Lp, [1 2]);
tc.verifyEqual(L.length(), Lp(1), 'AbsTol', 1e-13);
tc.verifyLessThanOrEqual(Lp(2), min(ClothoidList.reeds_shepp_length([0, 0, 0], 0.5 + 0 * (1:64), -0.2 + 0 * (1:64), ...
                                                                     linspace(-pi, pi, 64), 1)) + 1e-12);
end

function testDubins(tc)
L = ClothoidList();
[type, g] = L.build_dubins([0, 0, 0], [0, 2, pi], 1);
tc.verifyEqual(type, 'LSL');
tc.verifyEqual(L.num_segments(), 3);
tc.verifyEqual(L.length(), pi, 'AbsTol', 1e-14);
tc.verifySize(g, [1 2]);
[~, g] = L.build_dubins([0, 0, 0.3], [4, 1, -0.5], 1.5);
M = ClothoidList();
h = 1e-6;
M.build_dubins([0, 0, 0.3 + h], [4, 1, -0.5], 1.5);
Lp = M.length();
M.build_dubins([0, 0, 0.3 - h], [4, 1, -0.5], 1.5);
tc.verifyEqual(g(1), (Lp - M.length()) / (2 * h), 'AbsTol', 1e-6);
tc.verifyError(@() L.build_dubins([0, 0, 0], [1, 1, 0], 0), 'clothoids:invalid_input');
% through three points
[types, n] = L.build_dubins_3p([0, 0, 0], [2, 1], [4, 0, -1], 1);
tc.verifyEqual(L.num_segments(), 6);
tc.verifySize(types, [1 2]);
tc.verifyGreaterThan(n, 0);
P = L.segments();
tc.verifyEqual(P(4, 1:2), [2 1], 'AbsTol', 1e-14);
best = L.length();
L.build_dubins_3p([0, 0, 0], [2, 1], [4, 0, -1], 1, 'sample');
tc.verifyLessThanOrEqual(best, L.length() + 1e-12);
tc.verifyError(@() L.build_dubins_3p([0, 0, 0], [2, 1], [4, 0, -1], 1, 'fast'), 'clothoids:argument');
end

function testIntersect(tc)
line = ClothoidCurve([-2, 0, 0, 0], 0, 4);
circle = ClothoidCurve([1, 0, pi / 2, 1], 0, 2 * pi);
[s1, s2] = line.intersect(circle);
tc.verifyEqual(size(s1), [3 1]);  % the circle passes (1, 0) at both ends
tc.verifyEqual(s1(1), 1, 'AbsTol', 1e-12);
tc.verifyEqual(s2(1), pi, 'AbsTol', 1e-12);
[s1, ~] = line.intersect(circle, 0.5, 0);  % the line y = 0.5
tc.verifyEqual(numel(s1), 2);
[s1, ~] = line.intersect(circle, 0.5, 0, 'SAE');
tc.verifyEqual(numel(s1), 2);
tc.verifyTrue(line.collision(circle));
tc.verifyFalse(line.collision(ClothoidCurve([-2, 3, 0, 0], 0, 4)));
L = ClothoidList();
L.build_G2([0 1 2 3 4], [0 1 0.5 2 1], 0.3, -0.2);
[s1, s2, overlap, s1_end] = L.intersect(L);
tc.verifyEqual([s1 s2], [0 0], 'AbsTol', 1e-12);
tc.verifyTrue(overlap);
tc.verifyEqual(s1_end, L.length(), 'AbsTol', 1e-9);
% a list and an arc, from both sides
cross = ClothoidCurve([2.5, -1, pi / 2, 0], 0, 4);
[a1, a2] = L.intersect(cross);
[b1, b2] = cross.intersect(L);
tc.verifyEqual([a1 a2], [b2 b1], 'AbsTol', 1e-12);
tc.verifyError(@() L.intersect(1), 'clothoids:argument');
end

function testListFiles(tc)
L = ClothoidList();
L.build_G2([0 1 2 3 4], [0 1 0.5 2 1], 0.3, -0.2);
file = [tempname() '.txt'];
tc.addTeardown(@() delete(file));
L.save(file);
B = ClothoidList();
B.load(file);
tc.verifyEqual(B.segments(), L.segments(), 'AbsTol', 1e-12);
L.export_table(string(file));  % a string or a char array
B.import_table(file);
tc.verifyEqual(B.segments(), L.segments());  % exact
% a table is not a saved list: an error that names the line, and the list is unchanged
tc.verifyError(@() B.load(file), 'clothoids:invalid_input');
tc.verifyEqual(B.segments(), L.segments());
tc.verifyError(@() B.load([file '.missing']), 'clothoids:io_error');
end

function testListG2(tc)
x = [0 1 2 3 4];
y = [0 1 0.5 2 1];
L = ClothoidList();
L.build_G2(x, y, 0.3, -0.2);
tc.verifyEqual(L.num_segments(), 4);
tc.verifyEqual(L.theta_begin(), 0.3, 'AbsTol', 1e-14);
S = end_state(L);
tc.verifyEqual(S(1:3), [4 1 -0.2], 'AbsTol', 1e-9);
tc.verifyLessThan(curvature_jump(L.segments()), 1e-8);
% with the end curvatures: n + 3 clothoids
L.build_G2(x, y, [0.3, 0.1], [-0.2, -0.1]);
tc.verifyEqual(L.num_segments(), 8);
check_G2_solution(tc, L, [0 0 0.3 0.1], [4 1 -0.2 -0.1]);
for target = {'min_end_dkappa', 'min_end_lengths', 'min_length', 'min_kappa2', 'min_dkappa2', 'min_jerk2'}
    L.build_G2_optimal(x, y, target{1});
    tc.verifyLessThan(curvature_jump(L.segments()), 1e-8, target{1});
end
tc.verifyError(@() L.build_G2_optimal(x, y, 'no_such_target'), 'clothoids:argument');
end

function testListG2Cyclic(tc)
x = [0 2 4 4 2 0];
y = [0 3 2 0 -1 0];
L = ClothoidList();
L.build_G2_cyclic(x, y);
tc.verifyEqual(L.num_segments(), 5);
tc.verifyTrue(L.is_closed());
P = L.segments();
tc.verifyLessThan(curvature_jump([P; P(1, :)]), 1e-8);  % also across the closing point
% a closed list wraps the abscissa; an open one extends the last clothoid
[x1, y1] = L.eval([1 1 + L.length()]);
tc.verifyEqual(x1(1), x1(2), 'AbsTol', 1e-12);
tc.verifyEqual(y1(1), y1(2), 'AbsTol', 1e-12);
L.make_open();
tc.verifyFalse(L.is_closed());
[x2, ~] = L.eval(1 + L.length());
tc.verifyNotEqual(x2, x1(2));
tc.verifyError(@() L.build_G2_cyclic([0 1 2], [0 1 0]), 'clothoids:invalid_input');  % not closed
end

function testG2Hermite(tc)
p0 = [0 0 0.1 0.5];
p1 = [4 0.5 0.2 0.4];
L = ClothoidList();
iter = L.build_G2_3clothoids(p0, p1);
tc.verifyGreaterThan(iter, 0);
tc.verifyEqual(L.num_segments(), 3);
check_G2_solution(tc, L, p0, p1);
L.build_G2_2clothoids(p0, p1);
tc.verifyEqual(L.num_segments(), 2);
check_G2_solution(tc, L, p0, p1);
L.build_G2_CLC(p0, p1);
tc.verifyEqual(L.num_segments(), 3);
check_G2_solution(tc, L, p0, p1);
P = L.segments();
tc.verifyEqual(P(2, 4:5), [0 0], 'AbsTol', 1e-12);  % the middle arc is a segment
% zero end curvature: no clothoid-line-clothoid solution, and the list is unchanged
tc.verifyError(@() L.build_G2_CLC([0, 0, 0, 0], [1, 0, 0, 1]), 'clothoids:invalid_input');
tc.verifyEqual(L.segments(), P);
end

function testListParts(tc)
x = [0 1 2 3 4];
y = [0 1 0.5 2 1];
L = ClothoidList();
L.build_G2(x, y, 0.3, -0.2);
len = L.length();
% trim: the part follows the list
P = L.copy();
P.trim(0.5, len - 0.5);
tc.verifyEqual(P.length(), len - 1, 'AbsTol', 1e-12);
[px, py] = P.eval(0.7);
[qx, qy] = L.eval(1.2);
tc.verifyEqual([px py], [qx qy], 'AbsTol', 1e-12);
tc.verifyError(@() P.trim(2, 1), 'clothoids:invalid_input');
C = ClothoidList();
C.build_G2_cyclic([0 2 4 4 2 0], [0 3 2 0 -1 0]);
D = C.copy();
D.trim(C.length() - 1, 1);  % across the closing point
tc.verifyEqual(D.length(), 2, 'AbsTol', 1e-12);
tc.verifyFalse(D.is_closed());
% joints: only the gap that closes the open spline
[dx, dy, dtheta, dkappa] = L.joint_gaps();
tc.verifyEqual(size(dx), [L.num_segments() 1]);
tc.verifyLessThan(max(abs([dx(1:end - 1); dy(1:end - 1); dtheta(1:end - 1); dkappa(1:end - 1)])), 1e-9);
tc.verifyEqual([dx(end) dy(end)], [x(1) - x(end), y(1) - y(end)], 'AbsTol', 1e-12);
tc.verifyLessThan(max(abs(C.joint_gaps()), [], 'all'), 1e-9);
% the breakpoints give the list back
[s, theta, kappa] = L.get_STK();
[xb, yb] = L.get_XY();
tc.verifyEqual([xb(end) yb(end)], [x(end) y(end)], 'AbsTol', 1e-9);
R = ClothoidList();
R.build_from_nodes(xb, yb, s, theta, kappa);
tc.verifyEqual(R.segments(), L.segments(), 'AbsTol', 1e-12);
F = ClothoidList();
F.build_from_curvature([0, 0, 0], [0 1 3], [0 1 -1]);
tc.verifyEqual(F.theta_end(), 0.5, 'AbsTol', 1e-14);
tc.verifyEqual(F.kappa_end(), -1, 'AbsTol', 1e-14);
tc.verifyError(@() F.build_from_curvature([0, 0, 0], [0 1 1], [0 1 -1]), 'clothoids:invalid_input');
% appending and moving
A = ClothoidList();
A.push_back_G1([0, 0, 0], [1, 1, pi / 2]);
A.push_back(L);
tc.verifyEqual(A.num_segments(), 1 + L.num_segments());
A.change_origin(5, 6);
tc.verifyEqual([A.x_begin() A.y_begin()], [5 6]);
end

function testOffsetCurves(tc)
half = ClothoidCurve([2, 0, pi / 2, 0.5], 0, 2 * pi);  % half circle of radius 2
tc.verifyEqual(half.length(1), pi, 'AbsTol', 1e-14);
tc.verifyEqual(half.length(1, 'SAE'), 3 * pi, 'AbsTol', 1e-13);
tc.verifyEqual(half.bounding_box(1), [-1 0 1 1], 'AbsTol', 1e-14);
tc.verifyEqual(half.bounding_box(), [-2 0 2 2], 'AbsTol', 1e-14);
s = half.sample(0.1, Inf);
tc.verifyEqual([s(1) s(end)], [0 2 * pi], 'AbsTol', 1e-14);
tc.verifyLessThanOrEqual(max(diff(s)), 0.2 * (1 + 1e-12));
s = half.sample(Inf, 0.25, 1);
tc.verifyLessThanOrEqual(max(diff(s)), 0.5 * (1 + 1e-12));
tc.verifyError(@() half.sample(0, 1), 'clothoids:invalid_input');
L = ClothoidList();
L.build_G2([0 1 2 3 4], [0 1 0.5 2 1], 0.3, -0.2);
s = L.sample(0.05, 0.2, 0.1);
tc.verifyTrue(all(ismember(L.abscissae(), s)));
tc.verifyEqual(L.length(0.2, 'SAE'), L.length(-0.2));
end

% -- Evaluation --------------------------------------------------------------------------------------------------------

function testEval(tc)
L = ClothoidList();
L.build_G2([0 1 2 3 4], [0 1 0.5 2 1], 0.3, -0.2);
s = linspace(0, L.length(), 101)';
[x, y, theta, kappa] = L.evaluate(s);
tc.verifySize(x, [101 1]);
tc.verifyEqual(theta, L.theta(s));
tc.verifyEqual(kappa, L.kappa(s));
tc.verifyEqual(L.theta_D(s), kappa);
[xe, ye] = L.eval(s);
tc.verifyEqual([xe ye], [x y], 'AbsTol', 1e-14);
XY = L.eval(s);
tc.verifySize(XY, [2 101]);
tc.verifyEqual(XY, [x y]', 'AbsTol', 1e-14);
[dx, dy] = L.eval_D(s);
tc.verifyEqual([dx dy], [cos(theta) sin(theta)], 'AbsTol', 1e-12);
[ddx, ddy] = L.eval_DD(s);
tc.verifyEqual([ddx ddy], kappa .* [-sin(theta) cos(theta)], 'AbsTol', 1e-12);
% derivatives against central differences
h = 1e-5;
t = s(2:end - 1);
[xp, yp] = L.eval_DD(t + h);
[xm, ym] = L.eval_DD(t - h);
[dddx, dddy] = L.eval_DDD(t);
tc.verifyEqual([dddx dddy], [xp - xm, yp - ym] / (2 * h), 'AbsTol', 1e-5);
% ISO offset: at the given distance along the left normal
[xo, yo, thetao, kappao] = L.evaluate(s, 0.2);
tc.verifyEqual([xo yo], [x y] + 0.2 * [-sin(theta) cos(theta)], 'AbsTol', 1e-12);
tc.verifyEqual(thetao, theta);  % the angle of the list
tc.verifyEqual(kappao, kappa ./ (1 - 0.2 * kappa), 'RelTol', 1e-14);  % the curvature of the offset curve
[xo2, yo2] = L.eval(s, 0.2);
tc.verifyEqual([xo2 yo2], [xo yo], 'AbsTol', 1e-12);
% one abscissa, several offsets: the size of the offsets
[xs, ~] = L.eval(1, [0 0.1 0.2]);
tc.verifySize(xs, [1 3]);
end

% -- Closest point -----------------------------------------------------------------------------------------------------

function testClosestPoint(tc)
C = ClothoidCurve([0, 0, 0, 0.1], 0.02, 10);
% the closest point against fminbnd on the squared distance
qx = [4 -2 6];
qy = [3 1 -1];
[x, y, s, t, iflag, dst] = C.closest_point(qx, qy);
tc.verifySize(s, [1 3]);
for k = 1:3
    d2 = @(ss) sum((C.eval(ss) - [qx(k); qy(k)]).^2);
    sk = fminbnd(d2, 0, C.length(), optimset('TolX', 1e-12));
    tc.verifyLessThanOrEqual(dst(k), sqrt(d2(sk)) + 1e-12);
end
tc.verifyEqual(iflag, [1 -1 1]);  % (-2, 1) is behind the start
tc.verifyEqual(s(2), 0);
tc.verifyEqual(hypot(qx - x, qy - y), dst, 'AbsTol', 1e-14);
% an orthogonal projection: the query point is on the offset curve of offset t
[xq, yq] = C.eval(s(1), t(1));
tc.verifyEqual([xq yq], [qx(1) qy(1)], 'AbsTol', 1e-10);
% offset curve: t is the signed distance from it, along the left (ISO) or the right (SAE) normal
[~, ~, so, to] = C.closest_point(4, 3, 0.5);
tc.verifyEqual([so to], [s(1) t(1) - 0.5], 'AbsTol', 1e-12);
[~, ~, ss, ts] = C.closest_point(4, 3, -0.5, 'SAE');
tc.verifyEqual([ss ts], [so -to], 'AbsTol', 1e-15);
tc.verifyEqual(C.distance(qx, qy), dst);
P = C.closest_point(qx, qy);
tc.verifySize(P, [6 3]);
[x_min, y_min, x_max, y_max] = C.bounding_box();
[xs, ys] = C.eval(linspace(0, C.length(), 2000));
tc.verifyLessThanOrEqual([x_min y_min -x_max -y_max], [min(xs) min(ys) -max(xs) -max(ys)] + 1e-14);
end

function testListClosestPoint(tc)
L = ClothoidList();
L.build_G2_cyclic([0 2 4 4 2 0], [0 3 2 0 -1 0]);
[x, y, s, t, iflag, dst, segment] = L.closest_point(1, 1);
tc.verifyEqual(iflag, 1);
tc.verifyEqual(segment, L.find_segment(s));
tc.verifyEqual(hypot(1 - x, 1 - y), dst, 'AbsTol', 1e-14);
tc.verifyEqual(abs(t), dst, 'AbsTol', 1e-12);
% ranges of segments and of abscissae, wrapping around the closed list
n = L.num_segments();
[~, ~, ~, ~, ~, d_range, seg_range] = L.closest_point_in_range(1, 1, n, 1);
tc.verifyTrue(seg_range == n || seg_range == 1);
tc.verifyGreaterThanOrEqual(d_range, dst);
len = L.length();
[~, ~, s_r, ~, ~, d_r] = L.closest_point_in_s_range(1, 1, s - 0.1, s + 0.1, 0, 'ISO');
tc.verifyEqual([s_r d_r], [s dst], 'AbsTol', 1e-12);
[~, ~, s_w] = L.closest_point_in_s_range(1, 1, len - 0.5, len + 0.5);
tc.verifyTrue(s_w <= 0.5 || s_w >= len - 0.5);
L.make_open();
tc.verifyError(@() L.closest_point_in_range(1, 1, n, 1), 'clothoids:invalid_input');
tc.verifyError(@() L.closest_point(1, 1, 0, 'XYZ'), 'clothoids:argument');
end

% -- Errors ------------------------------------------------------------------------------------------------------------

function testErrors(tc)
L = ClothoidList();
tc.verifyError(@() L.eval(0), 'clothoids:invalid_input');  % empty
tc.verifyError(@() L.push_back(1, 0, 1), 'clothoids:invalid_input');  % empty
L.build_G1([0 1 2], [0 1 0]);
tc.verifyError(@() L.get(3), 'clothoids:argument');
tc.verifyError(@() L.build_G2([0 1 2], [0 1], 0, 0), 'clothoids:argument');
tc.verifyError(@() L.build_G2([0 1 2], [0 1 0], 0), 'clothoids:argument');
tc.verifyError(@() L.eval(1i), 'clothoids:argument');
tc.verifyError(@() L.eval([0 1], [0 1 2]), 'clothoids:argument');
tc.verifyError(@() ClothoidCurve([0, 0, 0, 0], 0, -1), 'clothoids:invalid_input');
tc.verifyError(@() ClothoidListMexWrapper(), 'clothoids:argument');
tc.verifyError(@() ClothoidListMexWrapper('no_such_command'), 'clothoids:argument');
tc.verifyError(@() FresnelCS(6, 0, 0, 0), 'clothoids:argument');
tc.verifyError(@() FresnelCS(1i), 'clothoids:argument');
% the MEX files still work after an error
tc.verifyEqual(FresnelCS(1), 0.7798934003768228, 'AbsTol', 1e-14);
tc.verifyEqual(L.num_segments(), 2);
end

% -- Example -----------------------------------------------------------------------------------------------------------

function testExample(tc)
example = fullfile(fileparts(mfilename('fullpath')), '..', 'clothoids_example.m');
f = figure('Visible', 'off');
tc.addTeardown(@() close(f));
evalc('run(example)');
end

function testPosesAndNewMethods(tc)
% poses as vectors: a wrong size is an argument error
C = ClothoidCurve();
tc.verifyError(@() C.build_G1([0 0], [1 1 0]), 'clothoids:argument');
tc.verifyError(@() ClothoidCurve([0 0 0], 0, 1), 'clothoids:argument');
% the jumps at the joints of a G2 spline, and the one that closes it
L = ClothoidList();
L.build_G2([0 1 2 3], [0 1 0 1], 0, 0);
tc.verifyLessThan(max(abs(L.max_joint_gap())), 1e-9);
g = L.closing_gap();
tc.verifyEqual(g(1), -3, 'AbsTol', 1e-12);
% a Dubins route through the points
R = ClothoidList();
R.build_dubins_route([0 3 6 6 2], [0 2 0 4 5], 0, pi, 0.5);
tc.verifyEqual(R.num_segments(), 12);
tc.verifyEqual([R.x_end() R.y_end()], [2 5], 'AbsTol', 1e-9);
gR = R.max_joint_gap();
tc.verifyLessThan(max(abs(gR(1:3))), 1e-9);
% the car along a parking path: backward in the middle, at the goal at the end
P = ClothoidList();
[~, reverse] = P.build_reeds_shepp([0 0 0], [-6 -2.5 0], 1 / 4.5);
[x, y, heading, backward] = P.reeds_shepp_pose(reverse, [0 P.length() / 2 P.length()]);
tc.verifyEqual([x(3) y(3)], [-6 -2.5], 'AbsTol', 1e-9);
tc.verifyEqual(mod(heading(3) + pi, 2 * pi) - pi, 0, 'AbsTol', 1e-9);
tc.verifyEqual(backward, [false true false]);
end

function L = spline_length(x, y)
% Length of the G2 spline through x, y with end angles 0.3 and -0.2.
C = ClothoidList();
C.build_G1(x, y, ClothoidList.spline_angles_G2(x, y, 0.3, -0.2));
L = C.length();
end

function L = cyclic_length(x, y)
% Length of the closed G2 spline through x, y.
C = ClothoidList();
C.build_G1(x, y, ClothoidList.spline_angles_G2_cyclic(x, y));
L = C.length();
end
