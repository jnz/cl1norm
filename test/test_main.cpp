/**
 * @file test_main.cpp
 *
 * Test framework implementation and entry point of the cl1norm test suite.
 */

#include "test_framework.h"

#include <stdarg.h>
#include <string.h>
#include <stdlib.h>

static int g_current_failures = 0;

std::vector<TestCase>& test_registry(void)
{
    /* function local static: avoids static initialization order problems */
    static std::vector<TestCase> registry;
    return registry;
}

int test_current_failures(void)
{
    return g_current_failures;
}

void test_fail(const char* file, int line, const char* fmt, ...)
{
    va_list args;
    const char* base = strrchr(file, '/');
    const char* base2 = strrchr(file, '\\');

    if (base2 > base)
    {
        base = base2;
    }
    base = base ? base + 1 : file;

    g_current_failures++;

    printf("\n    FAIL %s:%i: ", base, line);
    va_start(args, fmt);
    vprintf(fmt, args);
    va_end(args);
    printf("\n");
    fflush(stdout);
}

int test_run_all(const char* filter)
{
    const std::vector<TestCase>& tests = test_registry();
    size_t i;
    int failed_cases = 0;
    int skipped = 0;

    printf("cl1norm test suite: %i test case(s)\n", (int)tests.size());
    printf("--------------------------------------------------------------\n");

    for (i = 0; i < tests.size(); i++)
    {
        if (filter && !strstr(tests[i].name, filter))
        {
            skipped++;
            continue;
        }

        printf("[ RUN  ] %-46s", tests[i].name);
        fflush(stdout);

        g_current_failures = 0;
        tests[i].fn();

        if (g_current_failures == 0)
        {
            printf(" ok\n");
        }
        else
        {
            printf("[ FAIL ] %s (%i check(s) failed)\n",
                   tests[i].name, g_current_failures);
            failed_cases++;
        }
        fflush(stdout);
    }

    printf("--------------------------------------------------------------\n");
    if (skipped > 0)
    {
        printf("%i test case(s) skipped by filter '%s'\n", skipped, filter);
    }
    if (failed_cases == 0)
    {
        printf("PASSED: all %i test case(s) succeeded.\n",
               (int)tests.size() - skipped);
    }
    else
    {
        printf("FAILED: %i of %i test case(s) failed.\n",
               failed_cases, (int)tests.size() - skipped);
    }

    return failed_cases;
}

int main(int argc, char** argv)
{
    const char* filter = (argc > 1) ? argv[1] : NULL;

    return (test_run_all(filter) == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
