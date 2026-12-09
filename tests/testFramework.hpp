#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  Minimal self-registering test framework (no external dependency).
//
//      OB_TEST(group, name) { OB_CHECK(cond); OB_CHECK_NEAR(a, b, tol); }
//
//  ./build/tests                 run everything
//  ./build/tests <substring>     run the tests whose "group.name" contains it
//  ./build/tests --list          list the tests
// ─────────────────────────────────────────────────────────────────────────────
#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace obtest {

struct Case { std::string group, name; std::function<void()> fn; };
inline std::vector<Case>& registry() { static std::vector<Case> r; return r; }
inline int& failures() { static int f = 0; return f; }   // failed checks of the running test

struct Registrar {
    Registrar(const char* g, const char* n, std::function<void()> f) { registry().push_back({g, n, std::move(f)}); }
};

inline std::string repoPath(const std::string& rel) {
#ifdef OB_SOURCE_DIR
    return std::string(OB_SOURCE_DIR) + "/" + rel;
#else
    return rel;
#endif
}

} // namespace obtest

#define OB_TEST(group, name)                                                              \
    static void ob_test_##group##_##name();                                               \
    static obtest::Registrar ob_reg_##group##_##name(#group, #name, ob_test_##group##_##name); \
    static void ob_test_##group##_##name()

#define OB_CHECK(cond)                                                                    \
    do {                                                                                  \
        if (!(cond)) {                                                                    \
            ++obtest::failures();                                                         \
            std::cout << "    [FAIL] " << __FILE__ << ":" << __LINE__ << "  " #cond "\n";  \
        }                                                                                 \
    } while (0)

#define OB_CHECK_NEAR(a, b, tol)                                                          \
    do {                                                                                  \
        const double ob_a = (a), ob_b = (b), ob_t = (tol);                                \
        if (!(std::abs(ob_a - ob_b) <= ob_t)) {                                           \
            ++obtest::failures();                                                         \
            std::cout << "    [FAIL] " << __FILE__ << ":" << __LINE__ << "  " #a " = " << ob_a \
                      << "  vs  " #b " = " << ob_b << "  (tol " << ob_t << ")\n";          \
        }                                                                                 \
    } while (0)
