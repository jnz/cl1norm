% approximate exp(z) on [0, 1] by a cubic polynomial, 51 points
z = linspace(0, 1, 51)';
A = [ones(size(z)) z z.^2 z.^3];   % k x n = 51 x 4
b = exp(z);

% minimize max(|b - A*x|): src/cl1norm_linf.m, next to the cl1norm mex file
[x, res, info] = cl1norm_linf(A, b);
x                                  % [0.999456; 1.016609; 0.421677; 0.279996]
maxerr = info(2)                   % 5.4415e-04

% with a constraint: exact at z = 0, i.e. p(0) = x(1) = 1
x0 = cl1norm_linf(A, b, [1 0 0 0], 1)  % [1; 1.012036; 0.430982; 0.274636]
