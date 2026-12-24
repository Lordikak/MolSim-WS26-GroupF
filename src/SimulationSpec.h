#pragma once

#include <algorithm>
#include <cmath>
#include <optional>
#include <string>
#include <vector>

#include "ParticleGenerator.h"
#include "utils/Boundary.h"
#include "utils/Vec3.h"

/**
 * @brief configuration settings related to the form of the domain
 *
 * contains the lower left and upper right most positions in the domain
 * the cutoff value for the simulation, and the boundary condition of each face
 */
struct DomainSettings {
    Vec3 min;                                                   ///< Lower domain corner
    Vec3 max;                                                   ///< Upper domain corner
    double cutoff{3.0};                                         ///< Pairwise interaction cutoff
    boundary::FaceBoundaryConfiguration boundary_conditions{};  ///< Per face boundary behaviour
    Vec3 gravity{0, 0, 0};                                      ///< Constant acceleration
};

/**
 * @brief configuration settings related to how the simulation runs
 *
 * defines start time, end time, and time step
 */
struct SimulationSettings {
    double start_time;  ///< Simulation start time
    double end_time;    ///< Simulation end time
    double delta_t;     ///< Time step per iteration
};

/**
 * @brief configuration on how the file will be written
 */
struct OutputSettings {
    std::optional<int> write_every;
    std::optional<std::string> basename;
    std::optional<std::vector<std::string>> formats;
};

/**
 * @brief configuration of a single target temperatures
 * @param target_temperature the temperature the particle ensamble approaches
 * @param time the time, from which onward this specific setting will be persued
 * @param iteration Precomputed iteration number, calculated when
 * \ref SimulationSpec::calculateTemperatureTargetIterations() is called,
 * as `round(target.time / delta_t)`.
 * @param delta_temperature_per_second temperatrue change per second in the system. If this variable
 * is set, \ref detla_temperature_per_update will be set accordingly when
 * \ref SimulationSpec::calculateTemperatureTargetIterations() is called
 * @param detla_temperature_per_update the maximum amout the temperatures chages at each update (The
 * update frequency is specified by \ref TemperatureSettings::set_temperature_every.)
 * If it is not set, it is considered infinite.
 */
struct TemperatureTargetSetting {
    double target_temperature;
    double time;
    int iteration = 0;
    std::optional<double> delta_temperature_per_second = std::nullopt;
    std::optional<double> detla_temperature_per_update = std::nullopt;
};

/**
 * @brief configuration on how often temperatures are updated, initial temperature and list of
 * target temperatures (the persuited target temperature is the one with the smallest @p iteration
 * bigger the the current iteration loop index)
 */
struct TemperatureSettings {
    std::optional<int> initial_temperature;
    int set_temperature_every;
    std::optional<std::vector<TemperatureTargetSetting>> target_temperatures;
};

/**
 * @brief configuration settings for simulation and domain and generators for particle shapes
 */
struct SimulationSpec {
    SimulationSettings settings;                              ///< Set how the simulator runs
    std::optional<DomainSettings> domain;                     ///< Optional bounded domain settings
    GeneratorVector generators;                               ///< Initial particle generators
    OutputSettings output_settings{};                         ///< Output writer configuration
    std::optional<TemperatureSettings> temperature_settings;  ///< Optional temperature settings

    // precomputes, from which iteration a new target temperature is persued and
    // detla_temperature_per_update
    void CalculateTemperatureTargetVariables() {
        if (!temperature_settings || !temperature_settings->target_temperatures) {
            return;
        }

        const double delta_t = settings.delta_t;

        const int update_every = temperature_settings->set_temperature_every;

        auto &targets = *temperature_settings->target_temperatures;

        for (auto &target : targets) {
            target.iteration = static_cast<int>(std::round(target.time / delta_t));

            if (target.delta_temperature_per_second) {
                target.detla_temperature_per_update =
                    *target.delta_temperature_per_second * delta_t * update_every;
            }
        }

        // sort by ascending iteration number
        std::sort(targets.begin(), targets.end(),
                  [](const auto &a, const auto &b) { return a.iteration < b.iteration; });

        for (std::size_t i = 1; i < targets.size(); ++i) {
            if (targets[i - 1].iteration == targets[i].iteration) {
                throw std::invalid_argument(
                    "Temperature target times " + std::to_string(targets[i - 1].time) + " and " +
                    std::to_string(targets[i].time) + " map to the same onset iteration.");
            }
        }
    }
};
