% Runs the MATLAB examples of readme.md (example.m, linf.m) and checks their
% results. Needs cl1norm.mex* on the path, adds src/ for cl1norm_linf.m.
% Called by .github/workflows/mex.yml.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'), '-end');   % src/cl1norm.m: see test_cl1norm_linf.m

set(groot, 'DefaultFigureVisible', 'off');    % example.m plots
run(fullfile(here, 'example.m'));

assert(max(abs(x_l1 - [1; 0.5])) < 1e-12, 'example.m: x_l1 is wrong');
assert(max(abs(x_l2 - [1.5; 4/7])) < 1e-12, 'example.m: x_l2 is wrong');
assert(info(1) == 0, 'example.m: no optimal solution');
assert(max(abs(x - [1.2; 0.4])) < 1e-12, 'example.m: constrained x is wrong');
assert(numel(res) == 10, 'example.m: res must have k+l+m = 10 values');
assert(abs(info(2) - 7.8) < 1e-12, 'example.m: sum of |residuals| is wrong');
close all;
disp('example.m: OK');

run(fullfile(here, 'linf.m'));

% the values printed by examples/linf.c and linf.py
assert(max(abs(x - [0.999456; 1.016609; 0.421677; 0.279996])) < 1e-6, ...
       'linf.m: x is wrong');
assert(abs(maxerr - 5.4415e-4) < 1e-8, 'linf.m: max error is wrong');
assert(abs(max(abs(b - A*x)) - maxerr) < 1e-12, ...
       'linf.m: max error does not match the residuals');
assert(info(1) == 0, 'linf.m: no optimal solution');
assert(max(abs(x0 - [1; 1.012036; 0.430982; 0.274636])) < 1e-6, ...
       'linf.m: constrained x0 is wrong');
disp('linf.m: OK');
