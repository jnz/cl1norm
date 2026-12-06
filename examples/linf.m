% approximate exp(z) on [0, 1] by a cubic polynomial, 51 points
z = linspace(0, 1, 51)';
A = [ones(size(z)) z z.^2 z.^3];   % k x n = 51 x 4
b = exp(z);
[k, n] = size(A);

% L1 problem in [x; t]: minimize |t| subject to -t <= b - A*x <= t
obj = [zeros(1, n) 1];             % the only 'observation': |t|
E = [A -ones(k, 1); -A -ones(k, 1)];
f = [b; -b];
xt = cl1norm(obj, 0, [], [], E, f);

x = xt(1:n)                        % [0.999456; 1.016609; 0.421677; 0.279996]
maxerr = xt(n + 1)                 % 5.4415e-04
