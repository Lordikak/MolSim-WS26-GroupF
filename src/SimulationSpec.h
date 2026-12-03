#pragma once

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
 * @brief configuration settings for simulation and domain and generators for particle shapes
 */
struct SimulationSpec {
    SimulationSettings settings;           ///< Set how the simulator runs
    std::optional<DomainSettings> domain;  ///< Optional bounded domain settings
    GeneratorVector generators;            ///< Initial particle generators
    OutputSettings output_settings{};      ///< Output writer configuration
};
