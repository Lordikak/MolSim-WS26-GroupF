#include "JsonReader.h"

#include <spdlog/fmt/ranges.h>
#include <spdlog/spdlog.h>

#include <nlohmann/json.hpp>

#include "ParticleContainer.h"

namespace file_reader {
namespace {
using Json = nlohmann::json;

Vec3 ReadVec3(const Json &value, const std::string &field_name) {
    if (!value.is_array() || value.size() != 3) {
        throw std::invalid_argument("'" + field_name + "' must be an array of exactly 3 numbers");
    }

    Vec3 result{};
    for (std::size_t i = 0; i < 3; ++i) {
        result[i] = value.at(i).get<double>();
        if (!std::isfinite(result[i])) {
            throw std::invalid_argument("'" + field_name + "' values must be finite");
        }
    }

    return result;
}

std::size_t ReadPositiveCount(const Json &value, const std::string &field_name) {
    if (!value.is_number_integer()) {
        throw std::invalid_argument("'" + field_name + "' must be a positive integer");
    }

    // Read as a signed value first so negative counts are rejected.
    const long long count = value.get<long long>();
    if (count <= 0) {
        throw std::invalid_argument("'" + field_name + "' must be greater than zero");
    }

    return static_cast<std::size_t>(count);
}

double ReadPositiveRequiredDouble(const Json &value, const std::string &field_name) {
    if (!value.is_number()) {
        throw std::invalid_argument("'" + field_name + "' must be a positive scalar double");
    }

    // Read the scalar value and attempt to cast to double
    try {
        const double val = value.get<double>();
        if (val <= 0) {
            throw std::invalid_argument("'" + field_name + "' must be a positive double");
        }

        return val;

    } catch (const Json::parse_error &e) {
        throw std::invalid_argument("'" + field_name + "' must be a positive double" +
                                    std::string(e.what()));
    }
}

std::optional<double> ReadPositiveOptionalDouble(const Json &parent,
                                                 const std::string &field_name) {
    if (!parent.contains(field_name) || parent.at(field_name).is_null()) {
        return std::nullopt;
    }
    return ReadPositiveRequiredDouble(parent.at(field_name), field_name);
}

double ReadNNRequiredDouble(const Json &value, const std::string &field_name) {
    // if the field is present but malformed, complain
    if (!value.is_number()) {
        throw std::invalid_argument("'" + field_name + "' must be a double");
    }

    try {
        const double val = value.get<double>();
        if (val < 0.0) {
            throw std::invalid_argument("'" + field_name + "' must be a non-negative double");
        }

        return static_cast<double>(val);
    } catch (const Json::parse_error &e) {
        throw std::invalid_argument("'" + field_name + "' must be a non-negative double" +
                                    std::string(e.what()));
    }
}

/**
 * @brief internal parsing and validation for an expected double value
 * @param value the current parsed yaml node
 * @param field_name the name of the parsed field
 * @param default_value value in case the field is not present
 * Used as a fallback value for if the read file does not contain it
 * @return either the value written in the field or the default provided
 */
double ReadNNDoubleAgainstDefault(const Json &value, const std::string &field_name,
                                  const double default_value) {
    // if the field is not in the file, return the default
    if (value.is_null()) {
        return default_value;
    }
    // if the field is present but malformed, complain
    if (!value.is_number()) {
        throw std::invalid_argument("'" + field_name + "' must be a scalar");
    }

    try {
        const double val = value.get<double>();
        if (val < 0.0) {
            throw std::invalid_argument("'" + field_name + "' must be a non-negative double");
        }

        return static_cast<double>(val);
    } catch (const Json::parse_error &e) {
        throw std::invalid_argument("'" + field_name + "' must be a non-negative double" +
                                    std::string(e.what()));
    }
}

/**
 * @brief internal enum parsing and conversion method to avoid overloading ::convert
 * @param value the current parsed yaml node
 * @param field_name the name of the parsed field
 * @return the appropriate enum representing the behavior of that boundary face
 */
boundary::Condition ConvertFromScalar(const Json &value, const std::string &field_name) {
    if (!value.is_string()) {
        throw std::invalid_argument("'" + field_name + "' must be an appropriate string");
    }

    const auto cond = value.get<std::string>();

    if (cond == "outflow") {
        return boundary::Condition::kOutflow;
    } else if (cond == "reflecting") {
        return boundary::Condition::kReflecting;
    } else {
        throw std::invalid_argument("'" + field_name + "' must either be outflow or reflecting");
    }
}

boundary::FaceBoundaryConfiguration ReadBoundaryConditions(const Json &value,
                                                           const std::string &field_name) {
    constexpr std::array<std::string_view, 6> kBoundaryKeys = {"min_x", "max_x", "min_y",
                                                               "max_y", "min_z", "max_z"};

    std::array<boundary::Condition, 6> result;

    // check for too many or too few boundaries
    if (value.size() != kBoundaryKeys.size()) {
        throw std::invalid_argument("'" + field_name +
                                    "' wrong number of boundary face : condition pairs");
    }

    for (std::size_t i = 0; i < kBoundaryKeys.size(); ++i) {
        std::string key(kBoundaryKeys[i]);

        if (!value.contains(key)) {
            throw std::invalid_argument("'" + field_name + "' missing key from input file");
        }

        const auto node = value.at(std::string(kBoundaryKeys[i]));

        if (!node.is_string()) {
            throw std::invalid_argument("'" + field_name + "' must be an appropriate string");
        }

        result[i] = ConvertFromScalar(node, field_name + "." + key);
    }

    return {result};
}

ParticleCuboid ParseCuboid(const Json &cuboid) {
    const Vec3 origin = ReadVec3(cuboid.at("origin"), "origin");
    const Vec3 initial_velocity = ReadVec3(cuboid.at("initial_velocity"), "initial_velocity");

    const auto &counts = cuboid.at("particle_counts");
    if (!counts.is_array() || counts.size() != 3) {
        throw std::invalid_argument("'particle_counts' must be an array of exactly 3 integers");
    }
    const std::size_t n1 = ReadPositiveCount(counts[0], "particle_counts[0]");
    const std::size_t n2 = ReadPositiveCount(counts[1], "particle_counts[1]");
    const std::size_t n3 = ReadPositiveCount(counts[2], "particle_counts[2]");

    const double spacing = ReadPositiveRequiredDouble(cuboid.at("spacing"), "spacing");
    const double mass = ReadPositiveRequiredDouble(cuboid.at("mass"), "mass");
    const double sigma = ReadPositiveOptionalDouble(cuboid, "sigma").value_or(kDefaultSigma);
    const double epsilon = ReadPositiveOptionalDouble(cuboid, "epsilon").value_or(kDefaultEpsilon);
    const double brownian_velocity =
        ReadNNRequiredDouble(cuboid.at("brownian_velocity"), "brownian_velocity");

    SPDLOG_DEBUG("Cuboid at {}: {}x{}x{} particles, h = {}, m = {}", origin, n1, n2, n3, spacing,
                 mass);

    // initialize the particle cuboid and return
    if (cuboid.contains("brownian_dimensionality")) {
        const std::size_t dimensionality =
            ReadPositiveCount(cuboid.at("brownian_dimensionality"), "brownian_dimensionality");
        if ((dimensionality != 2) && (dimensionality != 3)) {
            throw std::invalid_argument("'dimensionality' must be 2 or 3");
        }
        return ParticleCuboid{
            origin,           {n1, n2, n3},      spacing,       {mass, sigma, epsilon},
            initial_velocity, brownian_velocity, dimensionality};

    } else {
        return ParticleCuboid{origin,           {n1, n2, n3},     spacing, {mass, sigma, epsilon},
                              initial_velocity, brownian_velocity};
    }
}

ParticleDisc ParseDisc(const Json &disc) {
    const Vec3 center = ReadVec3(disc.at("center"), "center");
    const Vec3 initial_velocity = ReadVec3(disc.at("initial_velocity"), "initial_velocity");

    const std::size_t radius = ReadPositiveCount(disc.at("radius"), "radius");
    const std::size_t height = ReadPositiveCount(disc.at("height"), "height");

    const double spacing = ReadPositiveRequiredDouble(disc.at("spacing"), "spacing");
    const double mass = ReadPositiveRequiredDouble(disc.at("mass"), "mass");
    const double sigma = ReadPositiveOptionalDouble(disc, "sigma").value_or(kDefaultSigma);
    const double epsilon = ReadPositiveOptionalDouble(disc, "epsilon").value_or(kDefaultEpsilon);
    const double brownian_velocity =
        ReadNNRequiredDouble(disc.at("brownian_velocity"), "brownian_velocity");

    SPDLOG_DEBUG("Disc centered at {}: radius {}, h = {}, m = {}", center, radius, spacing, mass);

    // initialize the particle cuboid and return
    if (disc.contains("brownian_dimensionality")) {
        const std::size_t dimensionality =
            ReadPositiveCount(disc.at("brownian_dimensionality"), "brownian_dimensionality");
        if ((dimensionality != 2) && (dimensionality != 3)) {
            throw std::invalid_argument("'dimensionality' must be 2 or 3");
        }
        return ParticleDisc{center,
                            radius,
                            height,
                            spacing,
                            {mass, sigma, epsilon},
                            initial_velocity,
                            brownian_velocity,
                            dimensionality};

    } else {
        return ParticleDisc{
            center,           radius,           height, spacing, {mass, sigma, epsilon},
            initial_velocity, brownian_velocity};
    }
}

OutputSettings ReadOutputSettings(const Json &output_node) {
    OutputSettings out{};

    if (output_node.contains("basename") && !output_node.at("basename").is_null()) {
        out.basename = output_node.at("basename").get<std::string>();
    }
    if (output_node.contains("write_every") && !output_node.at("write_every").is_null()) {
        out.write_every = static_cast<int>(
            ReadPositiveCount(output_node.at("write_every"), "output.write_every"));
    }
    if (output_node.contains("formats")) {
        const auto f = output_node.at("formats");
        if (!f.is_array()) throw std::invalid_argument("output.formats must be an array");
        std::vector<std::string> formats;
        for (const auto &fmt : f) {
            formats.push_back(fmt.get<std::string>());
        }
        out.formats = std::move(formats);
    }
    return out;
}

}  // namespace

GeneratorVector JsonReader::InitializeGenerators(const Json &value) {
    GeneratorVector generators;

    if (value.contains("cuboids")) {
        const auto &cuboids = value.at("cuboids");
        if (!cuboids.is_array()) {
            throw std::invalid_argument("'cuboids' must be an array");
        }

        SPDLOG_DEBUG("Reading {} cuboids from {}", cuboids.size(), file_path_);

        for (const auto &cuboid : cuboids) {
            generators.emplace_back(ParseCuboid(cuboid));
        }
    }

    if (value.contains("discs")) {
        const auto &discs = value.at("discs");
        if (!discs.is_array()) {
            throw std::invalid_argument("'discs' must be an array");
        }

        SPDLOG_DEBUG("Reading {} discs from {}", discs.size(), file_path_);

        for (const auto &disc : discs) {
            generators.emplace_back(ParseDisc(disc));
        }
    }

    return generators;
}

SimulationSpec JsonReader::Read(const SimulationSettings fallback) {
    std::ifstream input_file(file_path_);
    if (!input_file) {
        throw std::invalid_argument("Could not open file: " + file_path_);
    }

    const Json config = Json::parse(input_file);

    if (config.at("version").get<int>() != 1) {
        throw std::invalid_argument("Unsupported JSON config version");
    }

    // initialize generators for each molecule
    auto generators = InitializeGenerators(config);

    // read domain boundary behavior
    const auto behaviors =
        ReadBoundaryConditions(config.at("boundary_conditions"), "boundary_conditions");

    // read domain bounds and boundary conditions
    const Vec3 min_bounds = ReadVec3(config.at("bounds_minimum"), "bounds_minimum");
    const Vec3 max_bounds = ReadVec3(config.at("bounds_maximum"), "bounds_maximum");

    // read cutoff
    const double cutoff = ReadPositiveOptionalDouble(config, "cutoff").value_or(kF64Inf);

    // read simulation run configuration settings
    const double start =
        config.contains("start")
            ? ReadNNDoubleAgainstDefault(config.at("start"), "start", fallback.start_time)
            : fallback.start_time;
    const double end = config.contains("end")
                           ? ReadNNDoubleAgainstDefault(config.at("end"), "end", fallback.end_time)
                           : fallback.end_time;
    if (end <= 0 || end <= start) {
        throw std::invalid_argument("'end' must be a positive double greater than the start time");
    }
    const double delta_t =
        config.contains("delta_t")
            ? ReadNNDoubleAgainstDefault(config.at("delta_t"), "delta_t", fallback.delta_t)
            : fallback.delta_t;
    if (delta_t <= 0 || delta_t > end - start) {
        throw std::invalid_argument("'delta_t' must be <= the duration of the simulation");
    }

    const Vec3 gravity =
        config.contains("gravity") ? ReadVec3(config.at("gravity"), "gravity") : Vec3{};

    const auto out =
        config.contains("output") ? ReadOutputSettings(config.at("output")) : OutputSettings{};

    return SimulationSpec{SimulationSettings{start, end, delta_t},
                          DomainSettings{min_bounds, max_bounds, cutoff, behaviors, gravity},
                          std::move(generators), out};
}

}  // namespace file_reader
