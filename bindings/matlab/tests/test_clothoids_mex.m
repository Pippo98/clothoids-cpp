function tests = test_clothoids_mex
% Unit tests of the MATLAB gateway, run by CTest (matlab_bindings) or with
%   addpath(<folder of clothoids_mex>); runtests('test_clothoids_mex')
% The results are checked against MATLAB's own quadrature and against the geometry they must have (end points,
% angles, curvature continuity), so that a wrong marshalling of the arrays shows up.
tests = functiontests(localfunctions);
end

% -- Helpers ----------------------------------------------------------------------------------------------------------

% Final state [x y theta kappa] of each clothoid of a nseg x 6 list.
function S = end_states(P)
[x, y, theta, kappa] = clothoids_mex('eval', P(end, :), P(end, 6));
S = [x y theta kappa];
end

% Largest curvature jump between consecutive clothoids.
function j = curvature_jump(P)
kappa_end = P(1:end - 1, 4) + P(1:end - 1, 5) .* P(1:end - 1, 6);
j = max([0; abs(kappa_end - P(2:end, 4))]);
end

% Largest position gap between consecutive clothoids.
function g = position_gap(P)
g = 0;
for i = 1:size(P, 1) - 1
    [x, y] = clothoids_mex('eval', P(i, :), P(i, 6));
    g = max(g, hypot(x - P(i + 1, 1), y - P(i + 1, 2)));
end
end

function check_G2_solution(tc, P, p0, p1)
tc.verifyEqual(P(1, 1:4), p0, 'AbsTol', 1e-12);
tc.verifyEqual(end_states(P), p1, 'AbsTol', 1e-8);
tc.verifyLessThan(curvature_jump(P), 1e-8);
tc.verifyLessThan(position_gap(P), 1e-10);
end

% -- Fresnel integrals ------------------------------------------------------------------------------------------------

function testFresnel(tc)
[C, S] = clothoids_mex('fresnel', [0 1 2]);
tc.verifySize(C, [3 1]);
tc.verifyEqual(C, [0; 0.7798934003768228; 0.4882534060753408], 'AbsTol', 1e-14);
tc.verifyEqual(S, [0; 0.4382591473903548; 0.3434156783636982], 'AbsTol', 1e-14);
end

function testGeneralizedFresnel(tc)
a = 1.3;
b = -0.4;
c = 0.7;
[C, S] = clothoids_mex('generalized_fresnel', 5, a, b, c);
tc.verifySize(C, [1 5]);
for k = 0:4
    phase = @(t) a / 2 * t.^2 + b * t + c;
    Xk = integral(@(t) t.^k .* cos(phase(t)), 0, 1, 'AbsTol', 1e-15, 'RelTol', 1e-13);
    Yk = integral(@(t) t.^k .* sin(phase(t)), 0, 1, 'AbsTol', 1e-15, 'RelTol', 1e-13);
    tc.verifyEqual(C(k + 1), Xk, 'AbsTol', 1e-12);
    tc.verifyEqual(S(k + 1), Yk, 'AbsTol', 1e-12);
end
end

% -- G1 and G2 Hermite interpolation ----------------------------------------------------------------------------------

function testG1(tc)
[P, status, iter] = clothoids_mex('g1', 0, 0, 0, 1, 1, pi / 2);
tc.verifyEqual(status, 'ok');
tc.verifySize(P, [1 6]);
tc.verifyGreaterThan(iter, 0);
[x, y, theta] = clothoids_mex('eval', P, P(6));
tc.verifyEqual([x y theta], [1 1 pi / 2], 'AbsTol', 1e-10);
% coincident points: a status, not an error
[P, status] = clothoids_mex('g1', 1, 1, 0, 1, 1, 0);
tc.verifyEqual(status, 'invalid_input');
tc.verifySize(P, [0 6]);
end

function testG2Hermite(tc)
p0 = [0 0 0.1 0.5];
p1 = [4 0.5 0.2 0.4];
[P, status] = clothoids_mex('g2_3arc', p0, p1);
tc.verifyEqual(status, 'ok');
tc.verifySize(P, [3 6]);
check_G2_solution(tc, P, p0, p1);
[P, status] = clothoids_mex('g2_2arc', p0, p1);
tc.verifyEqual(status, 'ok');
tc.verifySize(P, [2 6]);
check_G2_solution(tc, P, p0, p1);
[P, status] = clothoids_mex('g2_clc', p0, p1);
tc.verifyEqual(status, 'ok');
tc.verifySize(P, [3 6]);
check_G2_solution(tc, P, p0, p1);
tc.verifyEqual(P(2, 4:5), [0 0], 'AbsTol', 1e-12);  % the middle arc is a segment
% zero end curvature: no clothoid-line-clothoid solution
[P, status] = clothoids_mex('g2_clc', [0 0 0 0], [1 0 0 1]);
tc.verifyEqual(status, 'invalid_input');
tc.verifySize(P, [0 6]);
end

% -- Splines and lists ------------------------------------------------------------------------------------------------

function testSplineAngles(tc)
x = [0 1 2 3 4];
y = [0 1 0.5 2 1];
[theta, status, iter] = clothoids_mex('spline_angles', x, y, 0.3, -0.2);
tc.verifyEqual(status, 'ok');
tc.verifyGreaterThan(iter, 0);
tc.verifySize(theta, [1 5]);
tc.verifyEqual(theta([1 end]), [0.3 -0.2]);
% the G1 list with these angles is G2
[P, status] = clothoids_mex('list_G1', x, y, theta);
tc.verifyEqual(status, 'ok');
tc.verifyLessThan(curvature_jump(P), 1e-8);
[theta, status] = clothoids_mex('spline_angles_optimal', x, y, 'min_kappa2');
tc.verifyEqual(status, 'ok');
tc.verifySize(theta, [1 5]);
xc = [0 2 4 4 2 0];
yc = [0 3 2 0 -1 0];
[theta, status] = clothoids_mex('spline_angles_cyclic', xc, yc);
tc.verifyEqual(status, 'ok');
tc.verifyEqual(mod(theta(end) - theta(1), 2 * pi), 0, 'AbsTol', 1e-10);
end

function testListG1(tc)
x = [0 1 2 3 4];
y = [0 1 0.5 2 1];
[P, status] = clothoids_mex('list_G1', x, y);
tc.verifyEqual(status, 'ok');
tc.verifySize(P, [4 6]);
tc.verifyEqual(P(:, 1:2), [x(1:4)' y(1:4)'], 'AbsTol', 1e-12);
tc.verifyLessThan(position_gap(P), 1e-10);
end

function testListG2(tc)
x = [0 1 2 3 4];
y = [0 1 0.5 2 1];
[P, status] = clothoids_mex('list_G2', x, y, 0.3, -0.2);
tc.verifyEqual(status, 'ok');
tc.verifySize(P, [4 6]);
tc.verifyEqual(P(1, 3), 0.3, 'AbsTol', 1e-14);
S = end_states(P);
tc.verifyEqual(S(1:3), [4 1 -0.2], 'AbsTol', 1e-9);
tc.verifyLessThan(curvature_jump(P), 1e-8);
% with the end curvatures: n + 3 clothoids
[P, status] = clothoids_mex('list_G2', x, y, 0.3, 0.1, -0.2, -0.1);
tc.verifyEqual(status, 'ok');
tc.verifySize(P, [8 6]);
tc.verifyEqual(P(1, 3:4), [0.3 0.1], 'AbsTol', 1e-12);
tc.verifyEqual(end_states(P), [4 1 -0.2 -0.1], 'AbsTol', 1e-8);
tc.verifyLessThan(curvature_jump(P), 1e-8);
tc.verifyLessThan(position_gap(P), 1e-10);
for target = {'min_end_dkappa', 'min_end_lengths', 'min_length', 'min_kappa2', 'min_dkappa2', 'min_jerk2'}
    [P, status] = clothoids_mex('list_G2_optimal', x, y, target{1});
    tc.verifyEqual(status, 'ok', target{1});
    tc.verifyLessThan(curvature_jump(P), 1e-8, target{1});
end
end

function testListG2Cyclic(tc)
x = [0 2 4 4 2 0];
y = [0 3 2 0 -1 0];
[P, status] = clothoids_mex('list_G2_cyclic', x, y);
tc.verifyEqual(status, 'ok');
tc.verifySize(P, [5 6]);
tc.verifyLessThan(curvature_jump([P; P(1, :)]), 1e-8);  % also across the closing point
L = sum(P(:, 6));
% a closed list wraps the abscissa; an open one extends the last clothoid
[x1, y1] = clothoids_mex('eval', P, [1.0 1.0 + L], 0, 1);
tc.verifyEqual(x1(1), x1(2), 'AbsTol', 1e-12);
tc.verifyEqual(y1(1), y1(2), 'AbsTol', 1e-12);
[x2, ~] = clothoids_mex('eval', P, 1.0 + L);
tc.verifyNotEqual(x2, x1(2));
[P, status] = clothoids_mex('list_G2_cyclic', [0 1 2], [0 1 0]);  % not closed
tc.verifyEqual(status, 'invalid_input');
tc.verifySize(P, [0 6]);
end

% -- Evaluation -------------------------------------------------------------------------------------------------------

function testEval(tc)
P = clothoids_mex('list_G2', [0 1 2 3 4], [0 1 0.5 2 1], 0.3, -0.2);
s = linspace(0, sum(P(:, 6)), 101)';
[x, y, theta, kappa] = clothoids_mex('eval', P, s);
tc.verifySize(x, [101 1]);
[dx, dy] = clothoids_mex('eval_D', P, s);
tc.verifyEqual([dx dy], [cos(theta) sin(theta)], 'AbsTol', 1e-12);
[ddx, ddy] = clothoids_mex('eval_DD', P, s);
tc.verifyEqual([ddx ddy], kappa .* [-sin(theta) cos(theta)], 'AbsTol', 1e-12);
% derivatives against central differences
h = 1e-5;
t = s(2:end - 1);
[xp, yp] = clothoids_mex('eval_DD', P, t + h);
[xm, ym] = clothoids_mex('eval_DD', P, t - h);
[dddx, dddy] = clothoids_mex('eval_DDD', P, t);
tc.verifyEqual([dddx dddy], [xp - xm, yp - ym] / (2 * h), 'AbsTol', 1e-5);
% ISO offset: at the given distance along the left normal
[xo, yo, thetao, kappao] = clothoids_mex('eval', P, s, 0.2);
tc.verifyEqual([xo yo], [x y] + 0.2 * [-sin(theta) cos(theta)], 'AbsTol', 1e-12);
tc.verifyEqual([thetao kappao], [theta kappa]);  % angle and curvature of the list
end

% -- Errors -----------------------------------------------------------------------------------------------------------

function testErrors(tc)
id = 'clothoids:mex';
tc.verifyError(@() clothoids_mex(), id);
tc.verifyError(@() clothoids_mex('no_such_command'), id);
tc.verifyError(@() clothoids_mex(42), id);
tc.verifyError(@() clothoids_mex('generalized_fresnel', 6, 0, 0, 0), id);
tc.verifyError(@() clothoids_mex('list_G2', [0 1 2], [0 1], 0, 0), id);
tc.verifyError(@() clothoids_mex('list_G2', [0 1 2], [0 1 0], 0), id);
tc.verifyError(@() clothoids_mex('g2_3arc', [0 0 0], [1 0 0 0]), id);
tc.verifyError(@() clothoids_mex('spline_angles_optimal', [0 1 2], [0 1 0], 'no_such_target'), id);
tc.verifyError(@() clothoids_mex('eval', zeros(2, 5), 0), id);
tc.verifyError(@() clothoids_mex('fresnel', 1i), id);
% the gateway still works after an error
tc.verifyEqual(clothoids_mex('fresnel', 1), 0.7798934003768228, 'AbsTol', 1e-14);
end

% -- Example ----------------------------------------------------------------------------------------------------------

function testExample(tc)
example = fullfile(fileparts(mfilename('fullpath')), '..', 'clothoids_example.m');
f = figure('Visible', 'off');
tc.addTeardown(@() close(f));
evalc('run(example)');
end
