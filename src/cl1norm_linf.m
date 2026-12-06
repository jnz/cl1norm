function [x, res, info] = cl1norm_linf(A, b, C, d, E, f, tol, maxiter)
%CL1NORM_LINF Chebyshev (L-infinity, minimax) fit with cl1norm.
%   X = CL1NORM_LINF(A, B) minimizes max(abs(B - A*X)).
%   X = CL1NORM_LINF(A, B, C, D, E, F) subject to C*X = D and E*X <= F.
%   C, D and/or E, F can be empty matrices [].
%   X = CL1NORM_LINF(A, B, C, D, E, F, TOL, MAXITER) sets the tolerance and
%   the iteration limit of cl1norm (0: the defaults). MAXITER counts the
%   iterations of the L1 problem below, the default is 10*(1 + l + 2k + m).
%
%   [X, RES, INFO] = CL1NORM_LINF(...) also returns, as cl1norm does,
%   RES = [B - A*X; D - C*X; F - E*X] and
%   INFO(1): 0 - optimal solution found, >= 1 no solution found
%   INFO(2): the minimum max(abs(B - A*X))
%   INFO(3): the number of simplex iterations
%
%   The arguments and outputs are those of cl1norm, only the norm differs.
%   The problem is solved by cl1norm as an L1 problem in Z = [X; T]:
%   minimize |T| subject to A*X - T <= B and -A*X - T <= -B (2k rows),
%   plus the constraints C*X = D and E*X <= F.
%
%   Needs the cl1norm mex file on the MATLAB path.
%
%   See also CL1NORM.

if nargin < 2 || nargin == 3 || nargin == 5
    error('JanZwiener:cl1norm_linf:nrhs', ...
          'Usage: [x, res, info] = cl1norm_linf(A, b, C, d, E, f, tol, maxiter)');
end
if nargin < 4
    C = [];
    d = [];
end
if nargin < 6
    E = [];
    f = [];
end
if nargin < 7
    tol = 0;
end
if nargin < 8
    maxiter = 0;
end

[k, n] = size(A);
l = size(C, 1);
m = size(E, 1);
if k < 1 || n < 1
    error('JanZwiener:cl1norm_linf:dimension', 'Matrix A empty.');
end
if ~isequal(size(b), [k 1])
    error('JanZwiener:cl1norm_linf:dimension', ...
          'B matrix dimension does not match A matrix.');
end
if (l > 0 && (size(C, 2) ~= n || ~isequal(size(d), [l 1]))) || ...
   (m > 0 && (size(E, 2) ~= n || ~isequal(size(f), [m 1])))
    error('JanZwiener:cl1norm_linf:dimension', 'Input dimension mismatch.');
end

% the L1 problem in z = [x; t]
obj = [zeros(1, n) 1];                  % the only 'observation': |t|
Ez = [A -ones(k, 1); -A -ones(k, 1)];   % A*x - t <= b, -A*x - t <= -b
fz = [b; -b];
if m > 0
    Ez = [Ez; E zeros(m, 1)];
    fz = [fz; f];
end
Cz = [];
dz = [];
if l > 0
    Cz = [C zeros(l, 1)];
    dz = d;
end
[z, ~, info] = cl1norm(obj, 0, Cz, dz, Ez, fz, tol, maxiter);

x = z(1:n);
info(2) = z(n + 1);
if nargout > 1
    res = b - A*x;
    if l > 0
        res = [res; d - C*x];
    end
    if m > 0
        res = [res; f - E*x];
    end
end
end
