function varargout = cl1norm(varargin)
%CL1NORM Constrained L1 fit (Barrodale-Roberts simplex method).
%   X = CL1NORM(A, B) minimizes sum(abs(B - A*X)) for a k x n matrix A and
%   a k x 1 vector B.
%   X = CL1NORM(A, B, C, D, E, F) subject to C*X = D and E*X <= F, with C
%   l x n and E m x n. C, D and/or E, F can be empty matrices []. A row of
%   F that is Inf is no bound, a row that is -Inf makes the problem
%   infeasible.
%   X = CL1NORM(A, B, C, D, E, F, TOL, MAXITER) sets the tolerance (default
%   2e-11) and the iteration limit (default 10*(k + l + m)); TOL <= 0 or
%   MAXITER <= 0 select the defaults.
%
%   [X, RES, INFO] = CL1NORM(...) also returns the residuals of all
%   k + l + m rows, RES = [B - A*X; D - C*X; F - E*X], and
%   INFO(1): 0 - optimal solution found,
%            1 - no feasible solution to the constraints,
%            2 - stopped early because of rounding errors,
%            3 - maximum number of iterations reached
%   INFO(2): the minimum sum(abs(B - A*X))
%   INFO(3): the number of simplex iterations
%
%   All inputs must be real double matrices.
%
%   Example: a line fit that ignores the outlier in the 5th measurement
%      t = (0:7)';
%      y = [1.0 1.5 2.0 2.5 9.0 3.5 4.0 4.5]';
%      x = cl1norm([ones(size(t)) t], y)   % [1; 0.5]
%
%   See also CL1NORM_LINF.

% cl1norm is the mex file cl1norm.mex* (src/cl1norm_mex.c). This file holds
% its help text: MATLAB and Octave run a mex file in place of the .m file of
% the same name in the same folder, and take the help text from the .m file.
% The Octave package (octave/make_pkg.sh) builds the mex file as
% __cl1norm_mex__ instead and this function calls it: pkg installs mex files
% in a folder of their own, where Octave finds no help text for them.

persistent pkgmex
if isempty(pkgmex)
    pkgmex = exist('__cl1norm_mex__') == 3; %#ok<EXIST> a mex file, not a .m
end
if pkgmex
    [varargout{1:nargout}] = feval('__cl1norm_mex__', varargin{:});
    return;
end
if exist('OCTAVE_VERSION', 'builtin')
    how = 'In Octave, install the cl1norm package (pkg install, see the readme).';
else
    how = sprintf(['Download cl1norm.%s from ' ...
                   'https://github.com/jnz/cl1norm/releases or build it ' ...
                   '(see the readme).'], mexext);
end
error('JanZwiener:cl1norm:noMex', ...
      ['%s.m runs in place of the cl1norm mex file, which is not in the ' ...
       'same folder (or that folder is later on the path). %s'], ...
      mfilename('fullpath'), how);
