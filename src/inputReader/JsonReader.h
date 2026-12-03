#pragma once

#include <fstream>
#include <string>

#include "FileReader.h"
#include "ParticleContainer.h"
#include "SimulationSpec.h"
#include "nlohmann/json.hpp"

namespace file_reader {

/**
 * @brief Reads particle data from a JSON file.
 *
 * The input file path is supplied when the reader is constructed.
 *
 * fields marked *REQUIRED must be provided by the input file
 *
 * subfields marked ** are required for initialization of its parent field.
 * subfields without marking are optional, even if part of a required field
 *
 * fields without explicit marking are optional
 *
 * Format:
 *  - `version`: format version *REQUIRED
 *  - `cuboids`: array of cuboids, each one generating a 3D grid of particles
 *    - `origin`: The min min min corner `[x, y, z]` **
 *    - `particle_counts`: number of particles in dimensions `[N1, N2, N3]`, all > 0 **
 *    - `spacing`: distance between neighboring particles > 0 **
 *    - `mass`: mass of each particle > 0 **
 *    - `initial_velocity`: velocity of the whole cuboid `[vx, vy, vz]` **
 *    - `brownian_velocity`: mean vel of the brownian motion, >= 0 **
 *    - `brownian_dimensionality`: dimensional spread of the random brownian velocity. Value either
 * two or three
 *
 *  - `discs`: array of cylinders, each one generating a 3D grid of particles
 *    - `center`: The center of the lower face `[x, y, z]` **
 *    - `radius`: number of particles along the radius of the lower face **
 *    - `height`: The number of particles between the lower and upper face inclusive >= 0 **
 *    - `spacing`: distance between neighboring particles > 0 **
 *    - `mass`: mass of each particle > 0 **
 *    - `initial_velocity`: velocity of the whole cylinder `[vx, vy, vz]` **
 *    - `brownian_velocity`: mean vel of the brownian motion, >= 0 **
 *    - `brownian_dimensionality`: dimensional spread of the random brownian velocity. Value either
 * two or three
 *
 *  - `bounds_minimum` : position of the min min min bound of the domain *REQUIRED
 *  - `bounds_maximum` : position of the max max max bound of the domain *REQUIRED
 *  - `cutoff` : value of the cutoff radius of the lennard jones forces
 *
 *  - `boundary_conditions` : mapping of six domain faces to their boundary behavior *REQUIRED
 *    - `min_x` : reflecting || outflow **
 *    - `max_x` ... **
 *    - `min_y` **
 *    - `max_y` **
 *    - `min_z` **
 *    - `max_z` **
 *
 *    note : subfields of boundary_condition to be provided in the above order
 *
 *  - `start` : non-negative double start time of the simulation
 *  - `end` : positive double end time of the simulation > start
 *  - `delta_t` : positive double timestep of the simulation < end-start
 *  - `gravity` : vector of constant acceleration
 *
 *  - `output` : configuration for output file format and writing
 *      - `basename` : base name of the output files
 *      - `write_every` : write output data every n iterations
 *
 * Example in input/eingabe-2bodies-lennard-jones.json
 */
class JsonReader final : public FileReader {
    const std::string file_path_;

    /**
     * @brief initialize the particle generators based on yaml intialization data
     * @param value the cuboid or disc to be defined
     * @return a vector of ParticleCuboids and ParticleDiscs to initialize molecules later
     */
    GeneratorVector InitializeGenerators(const nlohmann::json &value);

   public:
    /**
     * @brief Constructs a reader for the specified JSON file.
     * @param file_path Path to the input JSON file.
     */
    explicit JsonReader(std::string file_path) : file_path_(std::move(file_path)) {}

    /**
     * @brief Adds particles read from the JSON file to the container.
     * @param fallback simulation config settings in the case
     * that the parsed file does not contain them
     * @return
     */
    SimulationSpec Read(SimulationSettings fallback) override;
};

}  // namespace file_reader
