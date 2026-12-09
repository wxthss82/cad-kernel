#pragma once

// Minimal test harness shared by the test files. tests.cpp has main().

#include <cmath>
#include <cstdio>
#include <exception>
#include <vector>

namespace testing {

struct TestCase {
    const char* name;
    void (*fn)();
};

inline std::vector<TestCase>& registry() {
    static std::vector<TestCase> tests;
    return tests;
}

struct Registrar {
    Registrar(const char* name, void (*fn)()) { registry().push_back({name, fn}); }
};

inline int g_failures = 0;

inline void fail(const char* file, int line, const char* expr) {
    ++g_failures;
    std::printf("    FAILED %s:%d: %s\n", file, line, expr);
}

inline void failNear(const char* file, int line, const char* expr, double actual, double expected,
                     double tol) {
    ++g_failures;
    std::printf("    FAILED %s:%d: %s -> got %.12g, expected %.12g (tol %.3g)\n", file, line, expr,
                actual, expected, tol);
}

}  // namespace testing

#define TEST(name)                                            \
    void name();                                              \
    const testing::Registrar registrar_##name{#name, name};   \
    void name()

#define CHECK(cond)                                              \
    do {                                                         \
        if (!(cond)) testing::fail(__FILE__, __LINE__, #cond);   \
    } while (0)

#define CHECK_NEAR(actual, expected, tol)                                                 \
    do {                                                                                  \
        const double a_ = (actual);                                                       \
        const double e_ = (expected);                                                     \
        if (!(std::abs(a_ - e_) <= (tol)))                                                \
            testing::failNear(__FILE__, __LINE__, #actual " ~ " #expected, a_, e_, tol);  \
    } while (0)

#define CHECK_THROWS(expr)                                                         \
    do {                                                                           \
        bool threw_ = false;                                                       \
        try {                                                                      \
            (void)(expr);                                                          \
        } catch (const std::exception&) {                                          \
            threw_ = true;                                                         \
        }                                                                          \
        if (!threw_) testing::fail(__FILE__, __LINE__, "expected throw: " #expr);  \
    } while (0)
