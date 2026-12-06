%TEST_CL1NORM_MEX Smoke test of the compiled cl1norm mex module.
%   Expects cl1norm on the MATLAB path. Stops with an error at the first
%   check that fails (which fails the CI job). The expected values were
%   cross checked with the C library.

tol = 1e-10;

% consistent system: exact solution, zero residuals
A = [1 0; 0 1; 1 1; 1 -1];
b = A * [2; -3];
[x, res, info] = cl1norm(A, b);
assert(isequal(size(x), [2 1]) && isequal(size(res), [4 1]) && ...
       isequal(size(info), [3 1]), 'output sizes');
assert(norm(x - [2; -3], inf) < tol, 'exact system: x');
assert(info(1) == 0, 'exact system: status');
assert(abs(info(2)) < tol, 'exact system: sum of residuals');

% line fit with one gross outlier: the L1 fit ignores it
t = (1:10)';
A = [ones(10, 1) t];
b = 1 + 2*t;
b(5) = 100;
[x, res, info] = cl1norm(A, b);
assert(norm(x - [1; 2], inf) < tol, 'outlier: x');
assert(norm(res - (b - A*x), inf) < tol, 'outlier: res = b - A*x');
assert(abs(info(2) - 89) < tol, 'outlier: sum of residuals');
assert(info(3) > 0, 'outlier: iterations');

% equality and inequality constraint, the inequality ends up active
b = 1 + 2*t + 0.1*sin(t);
C = [1 1];  d = 3.5;    % x1 + x2 = 3.5
E = [0 1];  f = 1.9;    % x2 <= 1.9
[x, res, info] = cl1norm(A, b, C, d, E, f);
assert(info(1) == 0, 'constrained: status');
assert(norm(x - [1.6; 1.9], inf) < tol, 'constrained: x');
assert(numel(res) == 12, 'constrained: residuals of all k+l+m rows');
assert(abs(info(2) - sum(abs(b - A*x))) < tol, 'constrained: sum of residuals');

% C and D empty, only the inequality
x = cl1norm(A, b, [], [], E, f);
assert(E*x <= f + tol, 'inequality only: feasibility');

% f = Inf means no upper bound: that row is left out, also next to C*x = d
[x1, res1, i1] = cl1norm(A, b, C, d, E, f);
[x2, res2, i2] = cl1norm(A, b, C, d, [E; 1 0], [f; Inf]);
assert(i2(1) == 0, 'Inf bound: status');
assert(isequal(x1, x2) && isequal(i1, i2), 'Inf bound: same as without the row');
assert(isequal(res2, [res1; Inf]), 'Inf bound: residual of that row is Inf');
[~, ~, info] = cl1norm(A, b, C, d, [E; 1 0], [f; -Inf]);
assert(info(1) ~= 0, '-Inf bound: no solution');

% tolerance and maxiter <= 0 select the defaults
[x0, ~, i0] = cl1norm(A, b);
[x1, ~, i1] = cl1norm(A, b, [], [], [], [], 0, 0);
[x2, ~, i2] = cl1norm(A, b, [], [], [], [], 2e-11, 0);
assert(isequal(x0, x1, x2) && isequal(i0, i1, i2), 'defaults');

% iteration limit
[~, ~, info] = cl1norm(A, b, [], [], [], [], 0, 1);
assert(info(1) == 3, 'iteration limit: status');

% argument checks
expect_error(@() cl1norm(A), 'JanZwiener:cl1norm:nrhs');
expect_error(@() cl1norm(A, b, C), 'JanZwiener:cl1norm:nrhs');
expect_error(@() cl1norm(complex(A), b), 'JanZwiener:cl1norm:notReal');
expect_error(@() cl1norm(single(A), b), 'JanZwiener:cl1norm:notReal');
expect_error(@() cl1norm(A, b(1:end-1)), 'JanZwiener:cl1norm:dimension');
expect_error(@() cl1norm(A, b, [1 1 1], 1), 'JanZwiener:cl1norm:dimension');

fprintf('cl1norm mex smoke test passed (%s)\n', which('cl1norm'));

function expect_error(fn, id)
    try
        out = fn(); %#ok<NASGU> one output, the gateway requires it
    catch err
        assert(strcmp(err.identifier, id), ...
               'expected error %s, got %s', id, err.identifier);
        return;
    end
    error('test:noError', 'expected error %s, got none', id);
end
