%TEST_CL1NORM_LINF Test of cl1norm_linf.m (Chebyshev fit with cl1norm).
%   Expects cl1norm on the MATLAB path, adds src/ for cl1norm_linf. Stops
%   with an error at the first check that fails (which fails the CI job).
%   The expected values were cross checked with cl1norm.solve_linf (Python).

addpath(fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'src'));

% cubic polynomial for exp(z) on [0, 1], the example of the readme
z = linspace(0, 1, 51)';
A = [ones(size(z)) z z.^2 z.^3];
b = exp(z);
[x, res, info] = cl1norm_linf(A, b);
assert(isequal(size(x), [4 1]) && isequal(size(res), [51 1]) && ...
       isequal(size(info), [3 1]), 'output sizes');
assert(info(1) == 0, 'fit: status');
assert(norm(x - [0.999456; 1.016609; 0.421677; 0.279996], inf) < 1e-6, 'fit: x');
assert(abs(info(2) - 5.4415e-4) < 1e-8, 'fit: max error');
assert(isequal(res, b - A*x), 'fit: res = b - A*x');
assert(abs(info(2) - max(abs(res))) < 1e-12 * info(2), 'fit: max error = max|res|');
assert(sum(abs(res) > info(2) * (1 - 1e-9)) >= 5, 'fit: equioscillation');
assert(info(3) > 0, 'fit: iterations');
assert(isequal(cl1norm_linf(A, b), x), 'fit: one output');

% equality and inequality constraint: p(0) = 1, z^3 coefficient <= 0.2
C = [1 0 0 0];  d = 1;
E = [0 0 0 1];  f = 0.2;
[x, res, info] = cl1norm_linf(A, b, C, d, E, f);
assert(info(1) == 0, 'constrained: status');
assert(norm(x - [1; 0.977046; 0.538237; 0.2], inf) < 1e-6, 'constrained: x');
assert(abs(info(2) - 2.9980e-3) < 1e-7, 'constrained: max error');
assert(numel(res) == 53, 'constrained: residuals of all k+l+m rows');
assert(isequal(res, [b - A*x; d - C*x; f - E*x]), 'constrained: res');

% C and D empty, only the inequality
[x, ~, info] = cl1norm_linf(A, b, [], [], E, f);
assert(info(1) == 0 && E*x <= f + 1e-12, 'inequality only: feasibility');
assert(abs(info(2) - 2.5857e-3) < 1e-7, 'inequality only: max error');

% tolerance and maxiter <= 0 select the defaults
[x0, ~, i0] = cl1norm_linf(A, b);
[x1, ~, i1] = cl1norm_linf(A, b, [], [], [], [], 0, 0);
assert(isequal(x0, x1) && isequal(i0, i1), 'defaults');

% iteration limit, infeasible constraints
[~, ~, info] = cl1norm_linf(A, b, [], [], [], [], 0, 1);
assert(info(1) == 3, 'iteration limit: status');
[~, ~, info] = cl1norm_linf(A, b, [C; C], [1; 2]);
assert(info(1) == 1, 'infeasible: status');

% argument checks
expect_error(@() cl1norm_linf(A), 'JanZwiener:cl1norm_linf:nrhs');
expect_error(@() cl1norm_linf(A, b, C), 'JanZwiener:cl1norm_linf:nrhs');
expect_error(@() cl1norm_linf(A, b'), 'JanZwiener:cl1norm_linf:dimension');
expect_error(@() cl1norm_linf(A, b, [1 1 1], 1), 'JanZwiener:cl1norm_linf:dimension');
expect_error(@() cl1norm_linf(A, b, [], [], E, [f; f]), 'JanZwiener:cl1norm_linf:dimension');

fprintf('cl1norm_linf test passed (%s)\n', which('cl1norm_linf'));

function expect_error(fn, id)
    try
        out = fn(); %#ok<NASGU>
    catch err
        assert(strcmp(err.identifier, id), ...
               'expected error %s, got %s', id, err.identifier);
        return;
    end
    error('test:noError', 'expected error %s, got none', id);
end
