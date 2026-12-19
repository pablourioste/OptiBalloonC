// ─────────────────────────────────────────────────────────────────────────────
//  optiballoon — command-line driver (--input_path, --output_dir, --verbose)
//
//    ./build/optiballoon --input_path cases/01_wind_shear_basic.json --output_dir results/case01 [--verbose]
//
//  Extra flags (OptiBalloonC):  --N <int>                override the node count
//                               --hessian exact|lbfgs     override the Hessian mode
//                               --alpha <0..1>            override control_time_fuel
//                               --no_wind_features        ignore "wind_features" (1-D wind only: baseline run)
//
//  Pipeline: settings.json (next to the input) → input.json → data/<model>.json
//  → checkInput → balloonDirectOCP → trajectory.json + trajectory.csv.
//  Exit code: 0 if IPOPT converged (Solve_Succeeded / acceptable), 2 otherwise,
//  1 on input errors.
// ─────────────────────────────────────────────────────────────────────────────
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <optional>
#include <string>

#include "balloon/balloonDirectOCP.hpp"
#include "balloon/io/checkInput.hpp"
#include "balloon/io/inputData.hpp"
#include "balloon/io/outputWriter.hpp"
#include "balloon/io/settings.hpp"
#include "balloon/models/balloonModel.hpp"
#include "balloon/utils/runLog.hpp"

using namespace OB;

namespace {

void usage() {
    std::cerr << "Usage: optiballoon [--input_path <path>] [--output_dir <path>] [--verbose]\n"
                 "                   [--N <int>] [--hessian exact|lbfgs] [--alpha <0..1>] [--no_wind_features]\n";
}

void printSummary(const RunSummary& s) {
    std::cout << std::fixed << std::setprecision(2)
              << "\n====================================================\n"
              << "  RESULT  " << s.case_name << "\n"
              << "====================================================\n"
              << "  IPOPT status        : " << s.status << " (" << s.flag << ")\n"
              << "  iterations / time   : " << s.iterations << " it / " << std::setprecision(3) << s.solve_time_s
              << " s  (" << s.hessian << " Hessian)\n" << std::setprecision(2)
              << "  N / vars / cons     : " << s.N << " / " << s.n_vars << " / " << s.n_cons << "\n"
              << "  alpha (time->energy): " << s.alpha << "\n"
              << "  flight time t_f     : " << s.tf_s << " s  (" << s.tf_s / 3600.0 << " h)\n"
              << "  energy E_f          : " << s.E_f_kj << " kJ  (pump " << s.E_pump_kj << " kJ)\n"
              << "  altitude range      : " << s.alt_min_m << " .. " << s.alt_max_m << " m  (sum|dh| = "
              << s.climb_total_m << " m)\n"
              << std::scientific << std::setprecision(2)
              << "  max constr. viol.   : " << s.max_constraint_violation << "\n"
              << "  final pos. error    : " << s.final_pos_error_m << " m\n";
    if (std::isfinite(s.nfz_min_clearance_m))
        std::cout << std::fixed << "  min NFZ clearance   : " << s.nfz_min_clearance_m << " m\n";
    std::cout << "====================================================\n";
    std::cout.unsetf(std::ios::floatfield);
}

} // namespace

int main(int argc, char* argv[]) {
    std::string input_path = "cases/01_wind_shear_basic.json";
    std::string output_dir = "results/output/";
    bool verbose = runlog::envFlag("OB_VERBOSE");
    OcpOptions opt;
    std::optional<double> alpha_override;
    bool no_wind_features = false;

    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--input_path" && i + 1 < argc)      input_path = argv[++i];
        else if (a == "--output_dir" && i + 1 < argc) output_dir = argv[++i];
        else if (a == "--verbose")                    verbose = true;
        else if (a == "--N" && i + 1 < argc)          opt.N_override = std::stoi(argv[++i]);
        else if (a == "--alpha" && i + 1 < argc)      alpha_override = std::stod(argv[++i]);
        else if (a == "--no_wind_features")           no_wind_features = true;
        else if (a == "--hessian" && i + 1 < argc) {
            const std::string h = argv[++i];
            if (h == "exact") opt.hessian_override = "exact";
            else if (h == "lbfgs" || h == "limited-memory") opt.hessian_override = "limited-memory";
            else { usage(); return 1; }
        } else { usage(); return 1; }
    }
    runlog::setVerbose(verbose);
    runlog::clearStages();
    if (!output_dir.empty() && output_dir.back() != '/') output_dir += '/';

    const auto t0 = std::chrono::steady_clock::now();
    std::cout << "====================================================\n"
              << "        OPTIBALLOONC — STRATOSPHERIC WIND-SURFING   \n"
              << "====================================================\n"
              << " >> Input file      : " << input_path << "\n"
              << " >> Output directory: " << output_dir << "\n";

    try {
        if (!std::filesystem::exists(input_path)) {
            std::cerr << "   [!] Error: input file does not exist: " << input_path << "\n";
            return 1;
        }
        std::filesystem::create_directories(output_dir);

        const std::string settings_path =
            (std::filesystem::path(input_path).parent_path() / "settings.json").string();
        const Settings settings = readSettings(settings_path);

        InputData in;
        readInput(input_path, in);
        if (alpha_override) in.control_time_fuel = std::clamp(*alpha_override, 0.0, 1.0);
        if (no_wind_features) in.wind.clearFeatures();

        const BalloonModel balloon = BalloonModel::load("data/" + in.model_name + ".json");
        in.wind.setHalfWidth(balloon.wind_smooth_half_width_m);   // same δ for double and AD evaluation
        std::cout << " >> Balloon model   : " << balloon.name << " (" << balloon.description << ")\n";

        transformInputDataToNed(in, true);

        const int N = opt.N_override > 0 ? opt.N_override : (in.N > 0 ? in.N : settings.N_default);
        const InputCheck chk = checkInput(in, balloon, N);
        for (const auto& w : chk.warnings) std::cout << "  [checkInput] WARNING: " << w << "\n";
        for (const auto& e : chk.errors)   std::cerr << "  [checkInput] ERROR: " << e << "\n";
        if (!chk.ok()) return 1;

        opt.verbose = true;
        const BalloonRun run = balloonDirectOCP(balloon, in, settings, opt);

        writeTrajectoryJson(output_dir + "trajectory.json", run.summary, run.nodes, in, balloon);
        writeTrajectoryCsv(output_dir + "trajectory.csv", run.nodes);
        std::filesystem::copy_file(input_path, output_dir + "input.json",
                                   std::filesystem::copy_options::overwrite_existing);

        printSummary(run.summary);
        std::cout << " >> Wrote " << output_dir << "trajectory.json, trajectory.csv, input.json\n";
        const double total = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        runlog::printTimingSummary(total);
        return run.outcome.ok ? 0 : 2;
    } catch (const std::exception& e) {
        std::cerr << "   [!] Error: " << e.what() << "\n";
        return 1;
    }
}
