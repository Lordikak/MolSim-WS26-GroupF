#pragma once

#include <spdlog/fmt/ranges.h>
#include <spdlog/spdlog.h>

#include <cmath>
#include <concepts>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>

#include "ParticleContainer.h"
#include "SimulationSpec.h"

namespace file_reader {

template <typename N>
concept ConfigNode =
    requires(const N node, std::string_view key, std::size_t idx, std::string_view field) {
        { node.IsMissingOrNull() } -> std::same_as<bool>;
        { node.IsMap() } -> std::same_as<bool>;
        { node.IsSequence() } -> std::same_as<bool>;
        { node.Size() } -> std::same_as<std::size_t>;

        { node.Child(key) } -> std::same_as<N>;
        { node.At(idx) } -> std::same_as<N>;
        { node.begin() };
        { node.end() };

        // Throws invalid argument when wrong type
        { node.AsDouble(field) } -> std::same_as<double>;
        { node.AsInt64(field) } -> std::same_as<long long>;
        { node.AsString(field) } -> std::same_as<std::string>;
    };

template <typename N>
class SequenceIterator {
    const N *seq_;
    std::size_t i_;

   public:
    SequenceIterator(const N *seq, std::size_t idx) : seq_(seq), i_(idx) {}

    N operator*() const { return seq_->At(i_); }
    SequenceIterator &operator++() {
        ++i_;
        return *this;
    }
    bool operator==(const SequenceIterator &other) const = default;
};

namespace detail {
template <ConfigNode N>
Vec3 ReadVec3(const N &value, const std::string_view field_name) {
    if (!value.IsSequence() || value.Size() != 3) {
        throw std::invalid_argument("'" + std::string(field_name) +
                                    "' must be an array of exactly 3 numbers");
    }

    Vec3 result{};
    for (std::size_t i = 0; i < 3; ++i) {
        result[i] = value.At(i).AsDouble(field_name);
        if (!std::isfinite(result[i])) {
            throw std::invalid_argument("'" + std::string(field_name) + "' values must be finite");
        }
    }

    return result;
}
template <ConfigNode N>
std::size_t ReadPositiveCount(const N &value, const std::string_view field_name) {
    // Read as a signed value first so negative counts are rejected.
    const long long count = value.AsInt64(field_name);
    if (count <= 0) {
        throw std::invalid_argument("'" + std::string(field_name) + "' must be greater than zero");
    }

    return static_cast<std::size_t>(count);
}

template <ConfigNode N>
double ReadPositiveRequiredDouble(const N &value, std::string_view field_name) {
    const double val = value.AsDouble(field_name);
    if (!std::isfinite(val) || val <= 0.0) {
        throw std::invalid_argument("'" + std::string(field_name) +
                                    "' must be a finite positive double");
    }
    return val;
}

template <ConfigNode N>
std::optional<double> ReadPositiveOptionalDouble(const N &parent, std::string_view field_name) {
    const N child = parent.Child(field_name);
    if (child.IsMissingOrNull()) {
        return std::nullopt;
    }
    return ReadPositiveRequiredDouble(child, field_name);
}

template <ConfigNode N>
double ReadNNRequiredDouble(const N &value, std::string_view field_name) {
    const double val = value.AsDouble(field_name);
    if (!std::isfinite(val) || val < 0.0) {
        throw std::invalid_argument("'" + std::string(field_name) +
                                    "' must be a finite non-negative double");
    }
    return val;
}

/**
 * @brief internal parsing and validation for an expected double value
 * @param value the current parsed yaml node
 * @param field_name the name of the parsed field
 * @param default_value value in case the field is not present
 * Used as a fallback value for if the read file does not contain it
 * @return either the value written in the field or the default provided
 */
template <ConfigNode N>
double ReadNNDoubleAgainstDefault(const N &value, std::string_view field_name,
                                  double default_value) {
    if (value.IsMissingOrNull()) {
        return default_value;
    }
    return ReadNNRequiredDouble(value, field_name);
}

template <ConfigNode N>
boundary::Condition ReadBoundaryCondition(const N &value, std::string_view field_name) {
    const std::string cond = value.AsString(field_name);
    if (cond == "outflow") {
        return boundary::Condition::kOutflow;
    }
    if (cond == "reflecting") {
        return boundary::Condition::kReflecting;
    }
    throw std::invalid_argument("'" + std::string(field_name) +
                                "' must be either 'outflow' or 'reflecting'");
}

template <ConfigNode N>
boundary::FaceBoundaryConfiguration ReadBoundaryConditions(const N &value,
                                                           std::string_view field_name) {
    if (!value.IsMap()) {
        throw std::invalid_argument("'" + std::string(field_name) + "' must be a map/object");
    }
    if (value.Size() != boundary::kAllFaces.size()) {
        throw std::invalid_argument("'" + std::string(field_name) +
                                    "' wrong number of boundary face : condition pairs");
    }

    boundary::FaceBoundaryConfiguration result{};
    for (const boundary::Face face : boundary::kAllFaces) {
        const std::string_view key = face.Name();
        const std::string full_name = std::string(field_name) + "." + std::string(key);
        const N node = value.Child(key);
        if (node.IsMissingOrNull()) {
            throw std::invalid_argument("'" + full_name + "' is missing");
        }
        result.by_face[face.Index()] = ReadBoundaryCondition(node, full_name);
    }
    return result;
}

template <ConfigNode N>
ParticleCuboid ParseCuboid(const N &cuboid) {
    const Vec3 origin = ReadVec3(cuboid.Child("origin"), "origin");
    const Vec3 initial_velocity = ReadVec3(cuboid.Child("initial_velocity"), "initial_velocity");

    const auto &counts = cuboid.Child("particle_counts");
    if (!counts.IsSequence() || counts.Size() != 3) {
        throw std::invalid_argument("'particle_counts' must be an array of exactly 3 integers");
    }
    const std::size_t n1 = ReadPositiveCount(counts.At(0), "particle_counts[0]");
    const std::size_t n2 = ReadPositiveCount(counts.At(1), "particle_counts[1]");
    const std::size_t n3 = ReadPositiveCount(counts.At(2), "particle_counts[2]");

    const double spacing = ReadPositiveRequiredDouble(cuboid.Child("spacing"), "spacing");
    const double mass = ReadPositiveRequiredDouble(cuboid.Child("mass"), "mass");
    const double sigma = ReadPositiveOptionalDouble(cuboid, "sigma").value_or(kDefaultSigma);
    const double epsilon = ReadPositiveOptionalDouble(cuboid, "epsilon").value_or(kDefaultEpsilon);
    const double brownian_velocity =
        ReadNNRequiredDouble(cuboid.Child("brownian_velocity"), "brownian_velocity");

    SPDLOG_DEBUG("Cuboid at {}: {}x{}x{} particles, h = {}, m = {}", origin, n1, n2, n3, spacing,
                 mass);

    // initialize the particle cuboid and return
    if (!cuboid.Child("brownian_dimensionality").IsMissingOrNull()) {
        const std::size_t dimensionality =
            ReadPositiveCount(cuboid.Child("brownian_dimensionality"), "brownian_dimensionality");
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

template <ConfigNode N>
ParticleDisc ParseDisc(const N &disc) {
    const Vec3 center = ReadVec3(disc.Child("center"), "center");
    const Vec3 initial_velocity = ReadVec3(disc.Child("initial_velocity"), "initial_velocity");

    const std::size_t radius = ReadPositiveCount(disc.Child("radius"), "radius");
    const std::size_t height = ReadPositiveCount(disc.Child("height"), "height");

    const double spacing = ReadPositiveRequiredDouble(disc.Child("spacing"), "spacing");
    const double mass = ReadPositiveRequiredDouble(disc.Child("mass"), "mass");
    const double sigma = ReadPositiveOptionalDouble(disc, "sigma").value_or(kDefaultSigma);
    const double epsilon = ReadPositiveOptionalDouble(disc, "epsilon").value_or(kDefaultEpsilon);
    const double brownian_velocity =
        ReadNNRequiredDouble(disc.Child("brownian_velocity"), "brownian_velocity");

    SPDLOG_DEBUG("Disc centered at {}: radius {}, h = {}, m = {}", center, radius, spacing, mass);

    // initialize the particle cuboid and return
    if (!disc.Child("brownian_dimensionality").IsMissingOrNull()) {
        const std::size_t dimensionality =
            ReadPositiveCount(disc.Child("brownian_dimensionality"), "brownian_dimensionality");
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

template <ConfigNode N>
OutputSettings ReadOutputSettings(const N &output_node) {
    OutputSettings out{};
    if (output_node.IsMissingOrNull()) return out;
    if (!output_node.IsMap()) throw std::invalid_argument("output must be a map");

    if (const auto n = output_node.Child("basename"); !n.IsMissingOrNull()) {
        out.basename = n.AsString("output.basename");
    }
    if (const auto n = output_node.Child("write_every"); !n.IsMissingOrNull()) {
        out.write_every = static_cast<int>(ReadPositiveCount(n, "output.write_every"));
    }
    if (const auto n = output_node.Child("formats"); !n.IsMissingOrNull()) {
        if (!n.IsSequence()) throw std::invalid_argument("output.formats must be a sequence");
        std::vector<std::string> formats;
        for (const auto &fmt : n) {
            formats.push_back(fmt.AsString("output.formats"));
        }
        out.formats = std::move(formats);
    }
    return out;
}

template <ConfigNode N>
GeneratorVector InitializeGenerators(const N &value,
                                     [[maybe_unused]] std::string_view source_name) {
    GeneratorVector generators;

    const auto cuboids = value.Child("cuboids");
    const auto discs = value.Child("discs");

    if (!cuboids.IsMissingOrNull()) {
        if (!cuboids.IsSequence()) {
            throw std::invalid_argument("'cuboids' must be a sequence");
        }

        SPDLOG_DEBUG("Reading {} cuboids from {}", cuboids.Size(), source_name);

        for (const auto &cuboid : cuboids) {
            generators.emplace_back(ParseCuboid(cuboid));
        }
    }

    if (!discs.IsMissingOrNull()) {
        if (!discs.IsSequence()) {
            throw std::invalid_argument("'discs' must be a sequence");
        }

        SPDLOG_DEBUG("Reading {} discs from {}", discs.Size(), source_name);

        for (const auto &disc : discs) {
            generators.emplace_back(ParseDisc(disc));
        }
    }

    return generators;
}
}  // namespace detail

template <ConfigNode N>
SimulationSpec ParseSimulationSpec(const N &config, const SimulationSettings fallback,
                                   std::string_view source_name = "") {
    if (!config.IsMap()) {
        throw std::invalid_argument("Root config must be a map/object");
    }
    if (config.Child("version").AsInt64("version") != 1) {
        throw std::invalid_argument("Unsupported config version");
    }

    auto generators = detail::InitializeGenerators(config, source_name);

    const auto behaviors =
        detail::ReadBoundaryConditions(config.Child("boundary_conditions"), "boundary_conditions");

    const Vec3 min_bounds = detail::ReadVec3(config.Child("bounds_minimum"), "bounds_minimum");
    const Vec3 max_bounds = detail::ReadVec3(config.Child("bounds_maximum"), "bounds_maximum");

    const double cutoff = detail::ReadPositiveOptionalDouble(config, "cutoff").value_or(kF64Inf);

    const double start =
        detail::ReadNNDoubleAgainstDefault(config.Child("start"), "start", fallback.start_time);
    const double end =
        detail::ReadNNDoubleAgainstDefault(config.Child("end"), "end", fallback.end_time);
    if (end <= 0 || end <= start) {
        throw std::invalid_argument("'end' must be a positive double greater than the start time");
    }

    const double delta_t =
        detail::ReadNNDoubleAgainstDefault(config.Child("delta_t"), "delta_t", fallback.delta_t);
    if (delta_t <= 0 || delta_t > (end - start)) {
        throw std::invalid_argument(
            "'delta_t' must be a positive double <= the duration of the simulation");
    }

    const Vec3 gravity = !config.Child("gravity").IsMissingOrNull()
                             ? detail::ReadVec3(config.Child("gravity"), "gravity")
                             : Vec3{};
    const auto out = detail::ReadOutputSettings(config.Child("output"));

    return SimulationSpec{SimulationSettings{start, end, delta_t},
                          DomainSettings{min_bounds, max_bounds, cutoff, behaviors, gravity},
                          std::move(generators), out};
}

}  // namespace file_reader
