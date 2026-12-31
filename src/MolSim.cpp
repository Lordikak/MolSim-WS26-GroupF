
#include <CLI11/CLI11.hpp>
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <ranges>
#include <string>

#include "Simulation.h"
#include "SimulationSpec.h"
#include "inputReader/FileReader.h"
#include "outputWriter/OutputWriter.h"
#include "utils/Logging.h"
#include "utils/ProgressBar.h"

int main(int argc, char *argsv[]) {
    // Set by CLI11
    std::optional<double> delta_t;
    std::optional<double> end_time;
    std::optional<double> start_time;

    std::string file_path;

    const std::map<std::string, output_writer::OutputFormat> format_names{
        {"xyz", output_writer::OutputFormat::kXyz},
#ifdef ENABLE_VTK_OUTPUT
        {"vtk", output_writer::OutputFormat::kVtk},
        {"vtka", output_writer::OutputFormat::kVtkAscii},
#endif
    };
    std::string format_list;
    for (const auto &name : format_names | std::views::keys) {
        if (!format_list.empty()) {
            format_list += ',';
        }
        format_list += name;
    }

    std::vector<std::unique_ptr<output_writer::OutputWriter>> writers;

    constexpr SimulationSettings kDefaultSettings{0.0, 1000.0, 0.014};

    // parse command line inputs with CLI 11
    CLI::App app("MD simulation");

    // optional arguments for delta T and end time, provided with default values
    app.add_option("file", file_path, "Input File")->required()->check(CLI::ExistingFile);

    app.add_option("--dt", delta_t, "Time step per iteration")
        ->default_str(fmt::format("{}", kDefaultSettings.delta_t))
        ->check(CLI::PositiveNumber);
    app.add_option("--start", start_time, "Start time of the sim")
        ->default_str(fmt::format("{}", kDefaultSettings.start_time));
    app.add_option("--end", end_time, "End Time of the sim")
        ->default_str(fmt::format("{}", kDefaultSettings.end_time));
    std::vector<output_writer::OutputFormat> output_formats;
    app.add_option("--format", output_formats, "Output format")
        ->transform(CLI::CheckedTransformer(format_names, CLI::ignore_case))
        ->delimiter(',')
        ->option_text(format_list);
    std::optional<int> write_every;
    app.add_option("--write_every", write_every, "Write output every n iterations")
        ->default_str("10")
        ->check(CLI::PositiveNumber);
    std::optional<std::string> basename;
    app.add_option("--basename", basename, "Base filename")->default_str("MD_Iteration");
    std::filesystem::path out_dir;
    app.add_option("-o,--output", out_dir, "Output directory")->default_val("output");
    const std::map<std::string, spdlog::level::level_enum> log_levels{
        {"trace", spdlog::level::trace}, {"debug", spdlog::level::debug},
        {"info", spdlog::level::info},   {"warn", spdlog::level::warn},
        {"error", spdlog::level::err},   {"off", spdlog::level::off},
    };
    std::optional<double> cutoff;
    auto cutoff_opt =
        app.add_option("--cutoff", cutoff, "Cutoff distance")->check(CLI::PositiveNumber);
    bool direct_sum = false;
    app.add_flag("--direct-sum", direct_sum, "Direct sum")->excludes(cutoff_opt);
    auto log_lvl = spdlog::level::info;
    app.add_option("--log-level", log_lvl, "Log level")
        ->transform(CLI::CheckedTransformer(log_levels, CLI::ignore_case));
    bool benchmark = false;
    app.add_flag("--benchmark,--bench", benchmark, "Measure runtime without any output");

    app.callback([&] {
        const auto finite = [](const std::optional<double> &v) { return !v || std::isfinite(*v); };
        if (!finite(start_time) || !finite(end_time) || !finite(delta_t)) {
            throw CLI::ValidationError("--start/--end/--dt", "must be finite numbers");
        }
    });

    app.footer(
        "Example:\n"
        "./MolSim input/eingabe-sonne.txt --dt 0.014 --end 1000");
    app.failure_message(CLI::FailureMessage::help);

    // parse with library functions
    CLI11_PARSE(app, argc, argsv);

    logging::InitLogging(log_lvl);

    SPDLOG_INFO("MolSim started");

    // define the config specification
    SimulationSpec spec;
    try {
        auto reader = file_reader::FileReader::MakeReader(file_path);
        spec = reader->Read(kDefaultSettings);

        // Overwrite with CLI inputs
        if (start_time) spec.settings.start_time = *start_time;
        if (end_time) spec.settings.end_time = *end_time;
        if (delta_t) spec.settings.delta_t = *delta_t;

        if (spec.settings.end_time <= spec.settings.start_time) {
            throw std::invalid_argument("end must be greater than the start time");
        }
        if (spec.settings.delta_t <= 0 ||
            spec.settings.delta_t > (spec.settings.end_time - spec.settings.start_time)) {
            throw std::invalid_argument(
                "'delta_t' must be a positive double <= the duration of the simulation");
        }
        // Add default writers
        if (output_formats.empty() && spec.output_settings.formats) {
            for (const auto &name : *spec.output_settings.formats) {
                auto it = format_names.find(name);
                if (it == format_names.end()) {
                    throw std::invalid_argument(fmt::format("Unsupported output format: {}", name));
                }
                output_formats.push_back(it->second);
            }
        }
        if (output_formats.empty()) {
            output_formats.push_back(output_writer::OutputFormat::kXyz);
        }
    } catch (const std::exception &e) {
        SPDLOG_ERROR("Could not read input: {}", e.what());
        return 1;
    }

    // Create Writers
    const std::string out_name =
        basename.value_or(spec.output_settings.basename.value_or("MD_Iteration"));

    for (const std::set unique_formats(output_formats.begin(), output_formats.end());
         const auto format : unique_formats) {
        writers.push_back(output_writer::OutputWriter::MakeWriter(format, out_dir, out_name));
    }

    ProgressBar bar{spec.settings.start_time, spec.settings.end_time};

    const int effective_write_every =
        write_every.value_or(spec.output_settings.write_every.value_or(10));

    const auto post_iter = [&writers, effective_write_every, &bar](
                               const ParticleContainer &p, const int iteration, const double time) {
        if (iteration % effective_write_every == 0) {
            output_writer::OutputWriter::PlotParticles(p, writers, iteration);
        }
        bar.Update(time);
    };

    using StepCallback = std::function<void(const ParticleContainer &, int, double)>;
    const StepCallback on_step = benchmark
                                     ? StepCallback{[](const ParticleContainer &, int, double) {}}
                                     : StepCallback{post_iter};

    if (spec.domain) {
        if (direct_sum) {
            spec.domain->cutoff = kF64Inf;
        } else if (cutoff) {
            spec.domain->cutoff = *cutoff;
        }
    }

    LennardJones kernel{};
    if (spec.domain) {
        kernel.r_cutoff = spec.domain->cutoff;
    } else if (cutoff) {
        kernel.r_cutoff = *cutoff;
    }

    // TODO remove dummy setup + implement into yaml reader
    // TODO how dimensions are handeled?

    TemperatureSettings temp_specs;
    temp_specs.set_temperature_every = 5;

    // TODO impliment inital temp
    temp_specs.initial_temperature = 50;

    // example implemtation
    temp_specs.target_temperatures =
        std::vector<TemperatureTargetSetting>{{100.0, 0, 0, std::nullopt, 10},
                                              {60.0, 1, 0, 12345, std::nullopt},
                                              {70.0, 2, 0, std::nullopt, std::nullopt}};
    spec.temperature_settings = temp_specs;
    // TODO dummy setup ends here

    try {
        simulation::Simulation sim{std::move(spec), kernel};

        const auto start = std::chrono::steady_clock::now();
        sim.Run(on_step);
        const auto end = std::chrono::steady_clock::now();

        if (benchmark) {
            const std::chrono::duration<double, std::milli> elapsed = end - start;
            const std::chrono::duration<double, std::micro> per_iteration =
                elapsed / sim.IterationCount();
            std::cout << std::fixed << std::setprecision(3) << "Runtime: " << elapsed.count()
                      << " ms\n"
                      << "Per iteration: " << per_iteration.count() << " us\n";
        }
    } catch (const std::exception &e) {
        SPDLOG_ERROR("Could not create simulation: {}", e.what());
        return 1;
    }

    SPDLOG_INFO("Simulation finished, output written to {}, Terminating ...", out_dir.string());
    return 0;
}
