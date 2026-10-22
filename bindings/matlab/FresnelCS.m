% FresnelCS  Fresnel integrals and moments of the generalized Fresnel integrals.
%
% [C, S] = FresnelCS(x) are the Fresnel integrals at the points x (an array):
%
%   C(x) = int_0^x cos(pi/2 t^2) dt,   S(x) = int_0^x sin(pi/2 t^2) dt
%
% [X, Y] = FresnelCS(nk, a, b, c) are the moments k = 0..nk-1 (nk <= 5) of the generalized Fresnel integrals,
%
%   X_k(a, b, c) = int_0^1 t^k cos(a/2 t^2 + b t + c) dt,   Y_k(a, b, c) = int_0^1 t^k sin(a/2 t^2 + b t + c) dt
%
% in nk x n matrices, a column for each of the n elements of a, b and c (arrays of the same size, or scalars).
%
% This file holds the help: the function is the MEX file FresnelCS, in the same folder.
