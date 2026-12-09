// Test runner of OptiBalloonC (see tests/testFramework.hpp).
#include <chrono>
#include <iomanip>

#include "testFramework.hpp"
#include "balloon/utils/runLog.hpp"

int main(int argc, char* argv[]) {
    std::string filter;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--list") {
            for (const auto& c : obtest::registry()) std::cout << c.group << "." << c.name << "\n";
            return 0;
        }
        filter = a;
    }
    OB::runlog::setVerbose(OB::runlog::envFlag("MMS_VERBOSE"));   // quiet IPOPT unless asked

    int run = 0, failed = 0;
    const auto T0 = std::chrono::steady_clock::now();
    for (const auto& c : obtest::registry()) {
        const std::string id = c.group + "." + c.name;
        if (!filter.empty() && id.find(filter) == std::string::npos) continue;
        ++run;
        obtest::failures() = 0;
        std::cout << "[ RUN      ] " << id << std::endl;
        const auto t0 = std::chrono::steady_clock::now();
        try {
            c.fn();
        } catch (const std::exception& e) {
            ++obtest::failures();
            std::cout << "    [EXCEPTION] " << e.what() << "\n";
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        const bool ok = obtest::failures() == 0;
        if (!ok) ++failed;
        std::cout << (ok ? "[       OK ] " : "[  FAILED  ] ") << id << " (" << std::fixed << std::setprecision(0)
                  << ms << " ms)" << std::endl;
        std::cout.unsetf(std::ios::floatfield);
    }
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count();
    std::cout << "\n" << run - failed << "/" << run << " tests passed (" << std::fixed << std::setprecision(1) << s
              << " s)" << (failed ? "  — FAILURES: " + std::to_string(failed) : "") << std::endl;
    return failed == 0 && run > 0 ? 0 : 1;
}
