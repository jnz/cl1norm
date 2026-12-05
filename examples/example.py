import numpy as np
import cl1norm

# fit y = x[0] + x[1]*t, the 5th measurement is an outlier
t = np.arange(8.0)
y = np.array([1.0, 1.5, 2.0, 2.5, 9.0, 3.5, 4.0, 4.5])
A = np.column_stack([np.ones_like(t), t])      # k x n = 8 x 2

x = cl1norm.solve(A, y)
print("L1:           ", x)
print("least squares:", np.linalg.lstsq(A, y, rcond=None)[0])

# with constraints: offset fixed to 1.2 (C @ x = d), slope at most 0.4 (E @ x <= f)
r = cl1norm.solve(A, y, C=[1, 0], d=1.2, E=[0, 1], f=0.4, full_output=True)
print("constrained:  ", r.x, f"sum |res| = {r.error:g},", r.message)
