import numpy as np
import cl1norm


def solve_linf(A, b, C=None, d=None):
    """Minimize max|b - A @ x| (optionally with C @ x = d) with cl1norm.

    L1 problem in z = [x, t]: minimize |t| subject to -t <= b - A @ x <= t.
    """
    k, n = A.shape
    obj = np.zeros((1, n + 1))
    obj[0, n] = 1.0                                  # the only 'observation': |t|
    E = np.block([[A, -np.ones((k, 1))],             #  A @ x - t <=  b
                  [-A, -np.ones((k, 1))]])           # -A @ x - t <= -b
    f = np.r_[b, -b]
    if C is not None:
        C = np.c_[np.atleast_2d(C), np.zeros(len(d))]  # t not in C @ x = d
    z = cl1norm.solve(obj, [0.0], C, d, E, f)
    return z[:n], z[n]


# approximate exp(z) on [0, 1] by a cubic polynomial, 51 points
z = np.linspace(0.0, 1.0, 51)
A = np.vander(z, 4, increasing=True)                 # 1, z, z^2, z^3
b = np.exp(z)

x, err = solve_linf(A, b)
print("Linf:  ", np.round(x, 6), f"max error {err:.4e}")

x2 = np.linalg.lstsq(A, b, rcond=None)[0]
print("L2:    ", np.round(x2, 6), f"max error {np.abs(b - A @ x2).max():.4e}")

# with a constraint: exact at z = 0, i.e. p(0) = x[0] = 1
x, err = solve_linf(A, b, C=[1, 0, 0, 0], d=[1.0])
print("p(0)=1:", np.round(x, 6), f"max error {err:.4e}")
