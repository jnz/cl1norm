import numpy as np
import cl1norm

# approximate exp(z) on [0, 1] by a cubic polynomial, 51 points
z = np.linspace(0.0, 1.0, 51)
A = np.vander(z, 4, increasing=True)                 # 1, z, z^2, z^3
b = np.exp(z)

r = cl1norm.solve_linf(A, b, full_output=True)       # min max(|b - A @ x|)
print("Linf:  ", np.round(r.x, 6), f"max error {r.error:.4e}")

x2 = np.linalg.lstsq(A, b, rcond=None)[0]
print("L2:    ", np.round(x2, 6), f"max error {np.abs(b - A @ x2).max():.4e}")

# with a constraint: exact at z = 0, i.e. p(0) = x[0] = 1
r = cl1norm.solve_linf(A, b, C=[1, 0, 0, 0], d=1.0, full_output=True)
print("p(0)=1:", np.round(r.x, 6), f"max error {r.error:.4e}")
