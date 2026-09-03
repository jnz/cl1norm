/**
 * @file test_framework.h
 *
 * Minimal self-contained unit test framework for the cl1norm test suite.
 * No external dependencies, so the tests build with a plain C++ compiler.
 *
 * Usage:
 *
 *     TEST(my_test_name)
 *     {
 *         CHECK_EQ_INT(1, 1);
 *         REQUIRE_TRUE(ptr != NULL);
 *         CHECK_NEAR(x, 1.0, 1e-9);
 *     }
 *
 * CHECK_*  records a failure and continues.
 * REQUIRE_* records a failure and returns from the test function.
 */

#ifndef TEST_FRAMEWORK_H
#define TEST_FRAMEWORK_H

#include <stdio.h>
#include <math.h>
#include <vector>

typedef void (*test_fn_t)(void);

struct TestCase
{
    const char* name;
    const char* file;
    test_fn_t   fn;
};

/* registry of all tests, filled at static initialization time */
std::vector<TestCase>& test_registry(void);

/* called by the CHECK_/REQUIRE_ macros */
void test_fail(const char* file, int line, const char* fmt, ...);

/* number of failures recorded in the test case that is currently running */
int test_current_failures(void);

/* run all registered tests, return the number of failed test cases */
int test_run_all(const char* filter);

struct TestRegistrar
{
    TestRegistrar(const char* name, const char* file, test_fn_t fn)
    {
        TestCase tc;
        tc.name = name;
        tc.file = file;
        tc.fn   = fn;
        test_registry().push_back(tc);
    }
};

#define TEST(name)                                                            \
    static void name(void);                                                   \
    static TestRegistrar test_registrar_##name(#name, __FILE__, name);        \
    static void name(void)

#define CHECK_TRUE(cond)                                                      \
    do {                                                                      \
        if (!(cond))                                                          \
            test_fail(__FILE__, __LINE__, "expected true: %s", #cond);        \
    } while (0)

#define REQUIRE_TRUE(cond)                                                    \
    do {                                                                      \
        if (!(cond)) {                                                        \
            test_fail(__FILE__, __LINE__, "expected true: %s", #cond);        \
            return;                                                           \
        }                                                                     \
    } while (0)

#define CHECK_EQ_INT(actual, expected)                                        \
    do {                                                                      \
        const long long a_ = (long long)(actual);                             \
        const long long e_ = (long long)(expected);                           \
        if (a_ != e_)                                                         \
            test_fail(__FILE__, __LINE__, "%s: expected %lld, got %lld",      \
                      #actual, e_, a_);                                       \
    } while (0)

#define REQUIRE_EQ_INT(actual, expected)                                      \
    do {                                                                      \
        const long long a_ = (long long)(actual);                             \
        const long long e_ = (long long)(expected);                           \
        if (a_ != e_) {                                                       \
            test_fail(__FILE__, __LINE__, "%s: expected %lld, got %lld",      \
                      #actual, e_, a_);                                       \
            return;                                                           \
        }                                                                     \
    } while (0)

#define CHECK_NEAR(actual, expected, tol)                                     \
    do {                                                                      \
        const double a_ = (double)(actual);                                   \
        const double e_ = (double)(expected);                                 \
        if (!(fabs(a_ - e_) <= (double)(tol)))                                \
            test_fail(__FILE__, __LINE__,                                     \
                      "%s: expected %.12g +/- %g, got %.12g (delta %.3g)",    \
                      #actual, e_, (double)(tol), a_, fabs(a_ - e_));         \
    } while (0)

/* actual <= limit (with tolerance), e.g. for inequality constraints */
#define CHECK_LE(actual, limit, tol)                                          \
    do {                                                                      \
        const double a_ = (double)(actual);                                   \
        const double l_ = (double)(limit);                                    \
        if (!(a_ <= l_ + (double)(tol)))                                       \
            test_fail(__FILE__, __LINE__, "%s: expected <= %.12g, got %.12g", \
                      #actual, l_, a_);                                       \
    } while (0)

#endif /* TEST_FRAMEWORK_H */
