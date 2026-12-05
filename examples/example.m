% fit y = x(1) + x(2)*t, the 5th measurement is an outlier
t = (0:7)';
y = [1.0 1.5 2.0 2.5 9.0 3.5 4.0 4.5]';
A = [ones(size(t)) t];             % k x n = 8 x 2

x_l1 = cl1norm(A, y)               % [1.0; 0.5]
x_l2 = A \ y                       % least squares: [1.5; 0.571]

plot(t, y, 'o', t, A*x_l1, '-', t, A*x_l2, '--');
legend('measurements', 'L1 (cl1norm)', 'least squares');

% with constraints: offset fixed to 1.2 (C*x = d), slope at most 0.4 (E*x <= f)
[x, res, info] = cl1norm(A, y, [1 0], 1.2, [0 1], 0.4);
% x = [1.2; 0.4], res = [y - A*x; d - C*x; f - E*x], info(1) == 0: optimal
