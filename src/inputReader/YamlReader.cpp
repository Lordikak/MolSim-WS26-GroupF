#include "YamlReader.h"

#include <spdlog/fmt/ranges.h>
#include <spdlog/spdlog.h>
#include <yaml-cpp/yaml.h>

#include "ParticleContainer.h"
#include "SimulationSpec.h"
#include "utils/Boundary.h"

namespace file_reader {
namespace {

Vec3 ReadVec3(const YAML::Node &value, const std::string &field_name) {
    if (!value.IsSequence() || value.size() != 3) {
        throw std::invalid_argument("'" + field_name + "' must be an array of exactly 3 numbers");
    }

    Vec3 result{};
    for (std::size_t i = 0; i < 3; ++i) {
        result[i] = value[i].as<double>();
        if (!std::isfinite(result[i])) {
            throw std::invalid_argument("'" + field_name + "' values must be finite");
        }
    }

    return result;
}

std::size_t ReadPositiveCount(const YAML::Node &value, const std::string &field_name) {
    if (!value.IsScalar()) {
        throw std::invalid_argument("'" + field_name + "' must be a positive scalar integer");
    }

    // Read the scalar value and attempt to cast to integer
    try {
        const long long count = value.as<long long>();
        if (count <= 0) {
            throw std::invalid_argument("'" + field_name + "' must be greater than zero");
        }

        return static_cast<std::size_t>(count);
    } catch (const YAML::BadConversion &e) {
        throw std::invalid_argument("'" + field_name + "' must be a string" +
                                    std::string(e.what()));
    }
}

double ReadPositiveRequiredDouble(const YAML::Node &value, const std::string &field_name) {
    if (!value.IsScalar()) {
        throw std::invalid_argument("'" + field_name + "' must be a positive scalar double");
    }

    // Read the scalar value
    try {
        const double val = value.as<double>();
        if (val <= 0) {
            throw std::invalid_argument("'" + field_name + "' must be a positive double");
        }

        return val;

    } catch (const YAML::BadConversion &e) {
        throw std::invalid_argument("'" + field_name + "' must be a positive double" +
                                    std::string(e.what()));
    }
}

std::optional<double> ReadPositiveOptionalDouble(const YAML::Node &parent,
                                                 const std::string &field_name) {
    const auto node = parent[field_name];
    if (!node.IsDefined() || node.IsNull()) {
        return std::nullopt;
    }
    return ReadPositiveRequiredDouble(node, field_name);
}

double ReadNNRequiredDouble(const YAML::Node &value, const std::string &field_name) {
    // if the field is present but malformed, complain
    if (!value.IsScalar()) {
        throw std::invalid_argument("'" + field_name + "' must be a scalar");
    }

    try {
        const double val = value.as<double>();
        if (val < 0.0) {
            throw std::invalid_argument("'" + field_name + "' must be a non-negative double");
        }

        return static_cast<double>(val);
    } catch (const YAML::BadConversion &e) {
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
double ReadNNDoubleAgainstDefault(const YAML::Node &value, const std::string &field_name,
                                  const double default_value) {
    // if the field is not in the file, return the default
    if (!value.IsDefined() || value.IsNull()) {
        return default_value;
    }
    // if the field is present but malformed, complain
    if (!value.IsScalar()) {
        throw std::invalid_argument("'" + field_name + "' must be a scalar");
    }

    try {
        const double val = value.as<double>();
        if (val < 0.0) {
            throw std::invalid_argument("'" + field_name + "' must be a non-negative double");
        }

        return static_cast<double>(val);
    } catch (const YAML::BadConversion &e) {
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
boundary::Condition ConvertFromScalar(const YAML::Node &value, const std::string &field_name) {
    if (!value.IsScalar()) {
        throw std::invalid_argument("'" + field_name + "' must be an appropriate string");
    }

    const auto cond = value.as<std::string>();

    if (cond == "outflow") {
        return boundary::Condition::kOutflow;
    } else if (cond == "reflecting") {
        return boundary::Condition::kReflecting;
    } else {
        throw std::invalid_argument("'" + field_name + "' must either be outflow or reflecting");
    }
}

boundary::FaceBoundaryConfiguration ReadBoundaryConditions(const YAML::Node &value,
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
        const auto node = value[std::string(kBoundaryKeys[i])];
        std::string key(kBoundaryKeys[i]);

        if (!node.IsDefined() || node.IsNull()) {
            throw std::invalid_argument("'" + field_name + "' missing from input file");
        }

        if (!node.IsScalar()) {
            throw std::invalid_argument("'" + field_name + "' must be a scalar");
        }

        result[i] = ConvertFromScalar(node, field_name + "." + key);
    }

    return {result};
}

ParticleCuboid ParseCuboid(const YAML::Node &cuboid) {
    const Vec3 origin = ReadVec3(cuboid["origin"], "origin");
    const Vec3 initial_velocity = ReadVec3(cuboid["initial_velocity"], "initial_velocity");

    const auto &counts = cuboid["particle_counts"];
    if (!counts.IsSequence() || counts.size() != 3) {
        throw std::invalid_argument("'particle_counts' must be an array of exactly 3 integers");
    }
    const std::size_t n1 = ReadPositiveCount(counts[0], "particle_counts[0]");
    const std::size_t n2 = ReadPositiveCount(counts[1], "particle_counts[1]");
    const std::size_t n3 = ReadPositiveCount(counts[2], "particle_counts[2]");

    const double spacing = ReadPositiveRequiredDouble(cuboid["spacing"], "spacing");
    const double mass = ReadPositiveRequiredDouble(cuboid["mass"], "mass");
    const double sigma = ReadPositiveOptionalDouble(cuboid, "sigma").value_or(kDefaultSigma);
    const double epsilon = ReadPositiveOptionalDouble(cuboid, "epsilon").value_or(kDefaultEpsilon);
    const double brownian_velocity =
        ReadNNRequiredDouble(cuboid["brownian_velocity"], "brownian_velocity");

    SPDLOG_DEBUG("Cuboid at {}: {}x{}x{} particles, h = {}, m = {}", origin, n1, n2, n3, spacing,
                 mass);

    // initialize the particle cuboid and return
    if (cuboid["brownian_dimensionality"] && !cuboid["brownian_dimensionality"].IsNull()) {
        const std::size_t dimensionality =
            ReadPositiveCount(cuboid["brownian_dimensionality"], "brownian_dimensionality");
        if ((dimensionality != 2) && (dimensionality != 3)) {
            throw std::invalid_argument("brownian_dimensionality must be 2 or 3");
        }

        return ParticleCuboid{
            origin,           {n1, n2, n3},      spacing,       {mass, sigma, epsilon},
            initial_velocity, brownian_velocity, dimensionality};

    } else {
        return ParticleCuboid{origin,           {n1, n2, n3},     spacing, {mass, sigma, epsilon},
                              initial_velocity, brownian_velocity};
    }
}

ParticleDisc ParseDisc(const YAML::Node &disc) {
    const Vec3 center = ReadVec3(disc["center"], "center");

    const std::size_t radius = ReadPositiveCount(disc["radius"], "radius");
    const std::size_t height = ReadPositiveCount(disc["height"], "height");

    const double spacing = ReadPositiveRequiredDouble(disc["spacing"], "spacing");
    const double mass = ReadPositiveRequiredDouble(disc["mass"], "mass");
    const double sigma = ReadPositiveOptionalDouble(disc, "sigma").value_or(kDefaultSigma);
    const double epsilon = ReadPositiveOptionalDouble(disc, "epsilon").value_or(kDefaultEpsilon);

    const Vec3 initial_velocity = ReadVec3(disc["initial_velocity"], "initial_velocity");
    const double brownian_velocity =
        ReadNNRequiredDouble(disc["brownian_velocity"], "brownian_velocity");

    SPDLOG_DEBUG("Disc centered at {}: radius {}, h = {}, m = {}", center, radius, spacing, mass);

    if (disc["brownian_dimensionality"] && !disc["brownian_dimensionality"].IsNull()) {
        const std::size_t dimensionality =
            ReadPositiveCount(disc["brownian_dimensionality"], "brownian_dimensionality");
        if ((dimensionality != 2) && (dimensionality != 3)) {
            throw std::invalid_argument("brownian_dimensionality must be 2 or 3");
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

OutputSettings ReadOutputSettings(const YAML::Node &output_node) {
    OutputSettings out{};
    if (!output_node.IsDefined() || output_node.IsNull()) return out;
    if (!output_node.IsMap()) throw std::invalid_argument("output must be a map");

    if (const auto n = output_node["basename"]; n.IsDefined() && !n.IsNull()) {
        out.basename = n.as<std::string>();
    }
    if (const auto n = output_node["write_every"]; n.IsDefined() && !n.IsNull()) {
        out.write_every = static_cast<int>(ReadPositiveCount(n, "output.write_every"));
    }
    if (const auto n = output_node["formats"]; n.IsDefined() && !n.IsNull()) {
        if (!n.IsSequence()) throw std::invalid_argument("output.formats must be a sequence");
        std::vector<std::string> formats;
        for (const auto &fmt : n) {
            formats.push_back(fmt.as<std::string>());
        }
        out.formats = std::move(formats);
    }
    return out;
}

}  // namespace

GeneratorVector YamlReader::InitializeGenerators(const YAML::Node &value) {
    GeneratorVector generators;

    const auto &cuboids = value["cuboids"];
    const auto &discs = value["discs"];

    if (cuboids.IsDefined()) {
        if (!cuboids.IsSequence()) {
            throw std::invalid_argument("'cuboids' must be a sequence");
        }

        SPDLOG_DEBUG("Reading {} cuboids from {}", cuboids.size(), file_path_);

        for (const auto &cuboid : cuboids) {
            generators.emplace_back(ParseCuboid(cuboid));
        }
    }

    if (discs.IsDefined()) {
        if (!discs.IsSequence()) {
            throw std::invalid_argument("'discs' must be a sequence");
        }

        SPDLOG_DEBUG("Reading {} discs from {}", discs.size(), file_path_);

        for (const auto &disc : discs) {
            generators.emplace_back(ParseDisc(disc));
        }
    }

    return generators;
}

SimulationSpec YamlReader::Read(const SimulationSettings fallback) {
    const YAML::Node config = YAML::LoadFile(file_path_);

    if (config["version"].as<int>() != 1) {
        throw std::invalid_argument("Unsupported YAML config version");
    }

    // initialize generators for each molecule
    auto generators = InitializeGenerators(config);

    // read domain boundary behavior
    const auto behaviors =
        ReadBoundaryConditions(config["boundary_conditions"], "boundary_conditions");

    // read domain bounds and boundary conditions
    const Vec3 min_bounds = ReadVec3(config["bounds_minimum"], "bounds_minimum");
    const Vec3 max_bounds = ReadVec3(config["bounds_maximum"], "bounds_maximum");

    // read cutoff
    const double cutoff = ReadPositiveOptionalDouble(config, "cutoff").value_or(kF64Inf);

    // read simulation run configuration settings
    const double start = ReadNNDoubleAgainstDefault(config["start"], "start", fallback.start_time);
    const double end = ReadNNDoubleAgainstDefault(config["end"], "end", fallback.end_time);
    if (end <= 0 || end <= start) {
        throw std::invalid_argument("'end' must be a positive double greater than the start time");
    }
    const double delta_t =
        ReadNNDoubleAgainstDefault(config["delta_t"], "delta_t", fallback.delta_t);
    if (delta_t <= 0 || delta_t > (end - start)) {
        throw std::invalid_argument(
            "'delta_t' must be a positive double <= the duration of the simulation");
    }
    const Vec3 gravity = (config["gravity"] && !config["gravity"].IsNull())
                             ? ReadVec3(config["gravity"], "gravity")
                             : Vec3{};
    const auto out = ReadOutputSettings(config["output"]);

    return SimulationSpec{SimulationSettings{start, end, delta_t},
                          DomainSettings{min_bounds, max_bounds, cutoff, behaviors, gravity},
                          std::move(generators), out};
}
}  // namespace file_reader
