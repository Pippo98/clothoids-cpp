% Example of the MATLAB / Octave interface (see clothoids_mex.cpp for the
% list of commands). A list of clothoids is a nseg x 6 matrix with rows
% [x0 y0 theta0 kappa0 dkappa length].

% G2 Hermite interpolation with three clothoids
[P, status, iter] = clothoids_mex('g2_3arc', [0 0 0.5 0.2], [6 2 -1.0 -0.3]);
assert(strcmp(status, 'ok'));
fprintf('3-arc solution in %d iterations, length %g\n', iter, sum(P(:, 6)));

% G2 spline through points with assigned end angles
x = [0 1 2 3 4 5];
y = [0 1 0 -1 0 1];
[S, status] = clothoids_mex('list_G2', x, y, 0.0, 0.8);
assert(strcmp(status, 'ok'));

% spline minimizing the integral of the squared jerk
[J, status] = clothoids_mex('list_G2_optimal', x, y, 'min_jerk2');
assert(strcmp(status, 'ok'));

% sample and plot
s = linspace(0, sum(S(:, 6)), 400);
[xs, ys, theta, kappa] = clothoids_mex('eval', S, s);
sj = linspace(0, sum(J(:, 6)), 400);
[xj, yj] = clothoids_mex('eval', J, sj);
[xl, yl] = clothoids_mex('eval', S, s, 0.2);  % ISO offset curve
subplot(2, 1, 1);
plot(xs, ys, xj, yj, xl, yl, '--', x, y, 'o');
axis equal;
legend('end angles', 'min jerk', 'offset 0.2', 'points');
subplot(2, 1, 2);
plot(s, kappa);
xlabel('s');
ylabel('\kappa');
