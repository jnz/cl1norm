% Runs example.m (the MATLAB example of readme.md) and checks its results.
% Needs cl1norm.mex* on the path. Called by .github/workflows/mex.yml.

set(groot, 'DefaultFigureVisible', 'off');    % example.m plots
run(fullfile(fileparts(mfilename('fullpath')), 'example.m'));

assert(max(abs(x_l1 - [1; 0.5])) < 1e-12, 'example.m: x_l1 is wrong');
assert(max(abs(x_l2 - [1.5; 4/7])) < 1e-12, 'example.m: x_l2 is wrong');
assert(info(1) == 0, 'example.m: no optimal solution');
assert(max(abs(x - [1.2; 0.4])) < 1e-12, 'example.m: constrained x is wrong');
assert(numel(res) == 10, 'example.m: res must have k+l+m = 10 values');
assert(abs(info(2) - 7.8) < 1e-12, 'example.m: sum of |residuals| is wrong');

close all;
disp('example.m: OK');
