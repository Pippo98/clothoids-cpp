% Example of the MATLAB / Octave classes ClothoidCurve and ClothoidList (help CurveBase for the shared methods). Add
% the toolbox folder of the build, or the matlab folder of the installation, to the MATLAB path.

% G1 Hermite interpolation with one clothoid
C = ClothoidCurve();
iter = C.build_G1([0, 0, 0], [3, 2, pi / 2]);
fprintf('G1 clothoid in %d iterations, length %g, dkappa %g\n', iter, C.length(), C.dkappa());

% G2 Hermite interpolation with three clothoids
H = ClothoidList();
iter = H.build_G2_3clothoids([0, 0, 0.5, 0.2], [6, 2, -1.0, -0.3]);
fprintf('3-arc solution in %d iterations, length %g\n', iter, H.length());

% G2 spline through points with assigned end angles
x = [0 1 2 3 4 5];
y = [0 1 0 -1 0 1];
S = ClothoidList();
S.build_G2(x, y, 0.0, 0.8);

% spline minimizing the integral of the squared jerk
J = ClothoidList();
J.build_G2_optimal(x, y, 'min_jerk2');

% sample and plot
s = linspace(0, S.length(), 400);
[xs, ys, theta, kappa] = S.evaluate(s);
[xl, yl] = S.eval(s, 0.2);  % ISO offset curve
subplot(2, 1, 1);
plot(xs, ys);
hold on;
J.plot();
plot(xl, yl, '--', x, y, 'o');
hold off;
axis equal;
legend('end angles', 'min jerk', 'offset 0.2', 'points');
subplot(2, 1, 2);
plot(s, kappa);
xlabel('s');
ylabel('\kappa');
