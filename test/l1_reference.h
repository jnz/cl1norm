/**
 * @file l1_reference.h
 *
 * Independent brute force reference solver for the constrained L1 problem
 *
 *     min. sum(|B - A*x|)   s.t.   C*x = D  and  E*x <= F
 *
 * The objective is piecewise linear and the feasible set is a polyhedron, so
 * (for a bounded problem whose hyperplane normals span R^n) an optimum is
 * attained at a point where n linearly independent hyperplanes out of
 *
 *     {A(i,:)*x = B(i)}, {C(i,:)*x = D(i)}, {E(i,:)*x = F(i)}
 *
 * intersect. The reference simply enumerates all n-subsets of those
 * hyperplanes, keeps the feasible intersection points and returns the
 * smallest objective value found. This is exponential and only usable for
 * tiny problems, but it is completely independent of the simplex code under
 * test.
 */

#ifndef L1_REFERENCE_H
#define L1_REFERENCE_H

#include <Eigen/Core>
#include <Eigen/LU>  /* FullPivLU */
#include <vector>

struct L1ReferenceResult
{
    bool            found;     /* true if a feasible vertex was found */
    double          objective; /* sum(|B - A*x|) at the optimum */
    Eigen::VectorXd x;         /* an optimal point */
};

/* sum(|B - A*x|) */
inline double l1_objective(const Eigen::MatrixXd& A,
                           const Eigen::VectorXd& B,
                           const Eigen::VectorXd& x)
{
    return (B - A * x).cwiseAbs().sum();
}

inline bool l1_reference_feasible(const Eigen::VectorXd& x,
                                  const Eigen::MatrixXd* C,
                                  const Eigen::VectorXd* D,
                                  const Eigen::MatrixXd* E,
                                  const Eigen::VectorXd* F,
                                  double tol)
{
    if (C && D && C->rows() > 0)
    {
        if (((*C) * x - (*D)).cwiseAbs().maxCoeff() > tol)
        {
            return false;
        }
    }
    if (E && F && E->rows() > 0)
    {
        if ((((*E) * x - (*F)).maxCoeff()) > tol)
        {
            return false;
        }
    }
    return true;
}

/**
 * Brute force reference solution.
 *
 * @param A,B      the L1 system A*x = B (required)
 * @param C,D      optional equality constraints (NULL if unused)
 * @param E,F      optional inequality constraints (NULL if unused)
 * @param tol      feasibility tolerance
 */
inline L1ReferenceResult l1_reference(const Eigen::MatrixXd& A,
                                      const Eigen::VectorXd& B,
                                      const Eigen::MatrixXd* C = NULL,
                                      const Eigen::VectorXd* D = NULL,
                                      const Eigen::MatrixXd* E = NULL,
                                      const Eigen::VectorXd* F = NULL,
                                      double tol = 1e-7)
{
    const int n = (int)A.cols();

    L1ReferenceResult result;
    result.found = false;
    result.objective = 0.0;
    result.x = Eigen::VectorXd::Zero(n);

    /* collect every hyperplane of the problem: normal' * x = rhs */
    Eigen::MatrixXd H(0, n);
    Eigen::VectorXd h(0);

    {
        int rows = (int)A.rows();
        if (C && D) { rows += (int)C->rows(); }
        if (E && F) { rows += (int)E->rows(); }

        H.resize(rows, n);
        h.resize(rows);

        int at = (int)A.rows();
        H.topRows(at) = A;
        h.head(at) = B;
        if (C && D)
        {
            H.block(at, 0, C->rows(), n) = *C;
            h.segment(at, C->rows()) = *D;
            at += (int)C->rows();
        }
        if (E && F)
        {
            H.block(at, 0, E->rows(), n) = *E;
            h.segment(at, E->rows()) = *F;
            at += (int)E->rows();
        }
    }

    const int rows = (int)H.rows();
    if (rows < n)
    {
        return result; /* not enough hyperplanes to pin down a vertex */
    }

    /* enumerate all n-subsets of the rows of H (combination index vector) */
    std::vector<int> idx((size_t)n);
    for (int i = 0; i < n; i++)
    {
        idx[(size_t)i] = i;
    }

    Eigen::MatrixXd M(n, n);
    Eigen::VectorXd r(n);

    for (;;)
    {
        for (int i = 0; i < n; i++)
        {
            M.row(i) = H.row(idx[(size_t)i]);
            r(i)     = h(idx[(size_t)i]);
        }

        Eigen::FullPivLU<Eigen::MatrixXd> lu(M);
        if (lu.rank() == n)
        {
            const Eigen::VectorXd x = lu.solve(r);

            if (l1_reference_feasible(x, C, D, E, F, tol))
            {
                const double obj = l1_objective(A, B, x);
                if (!result.found || obj < result.objective)
                {
                    result.found     = true;
                    result.objective = obj;
                    result.x         = x;
                }
            }
        }

        /* next combination */
        int i = n - 1;
        while (i >= 0 && idx[(size_t)i] == rows - n + i)
        {
            i--;
        }
        if (i < 0)
        {
            break;
        }
        idx[(size_t)i]++;
        for (int j = i + 1; j < n; j++)
        {
            idx[(size_t)j] = idx[(size_t)j - 1] + 1;
        }
    }

    return result;
}

/**
 * Simple deterministic pseudo random number generator, so that the randomized
 * tests are reproducible on every platform (no dependency on rand()).
 */
class TestRandom
{
public:
    explicit TestRandom(unsigned int seed = 12345u) : m_state(seed) {}

    unsigned int next_u32(void)
    {
        /* xorshift32 */
        m_state ^= m_state << 13;
        m_state ^= m_state >> 17;
        m_state ^= m_state << 5;
        return m_state;
    }

    /* uniform in [lo, hi) */
    double next_double(double lo = -1.0, double hi = 1.0)
    {
        const double u = (double)(next_u32() >> 8) / (double)(1u << 24);
        return lo + u * (hi - lo);
    }

    int next_int(int lo, int hi) /* inclusive */
    {
        return lo + (int)(next_u32() % (unsigned int)(hi - lo + 1));
    }

private:
    unsigned int m_state;
};

#endif /* L1_REFERENCE_H */
