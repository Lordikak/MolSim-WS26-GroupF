#include <gtest/gtest.h>

#include <cmath>
#include <optional>
#include <utility>
#include <vector>

#include "../src/LennardJones.h"
#include "../src/ParticleContainer.h"
#include "../src/Simulation.h"
#include "../src/utils/Vec3.h"

namespace {

constexpr int kParticleCount = 10;
constexpr int kDimensions = 3;
constexpr int kUpdateEvery = 5;
constexpr int kSimulationIterations = 20;
constexpr double kDeltaT = 10;
constexpr double kInitialTemperature = 100.0;
constexpr double kTemperatureStep = 10.0;
constexpr double kTolerance =
    1e-3;  // big tolerance, because particle interaction in the potentials chages the temperature

/**
 * @brief Creates particles with a deterministic starting temperature.
 *
 * Each velocity component is set so the computed kinetic temperature equals
 * kInitialTemperature. Particles are spaced far apart to keep Lennard–Jones
 * interactions negligible during the test. Alternating velocity signs give
 * zero net momentum when kParticleCount is even.
 *
 * @return A particle container initialized for the temperature test.
 */
ParticleContainer MakeParticlesAtTemperature() {
    ParticleContainer particles;

    constexpr double kMass = 1.0;
    const double component_velocity = std::sqrt(kInitialTemperature / kMass);

    for (int i = 0; i < kParticleCount; ++i) {
        const Vec3 position{10.0 * i + 50.0, 50, 50};

        // Alternating signs keep total momentum zero when particle count is even.
        const double sign = (i % 2 == 0) ? 1.0 : -1.0;
        const Vec3 velocity{sign * component_velocity, sign * component_velocity,
                            sign * component_velocity};

        particles.add(position, velocity, kMass);
    }

    return particles;
}

/**
 * @brief Tests thermostat behavior for a specified target temperature.
 *
 * Runs the simulation for 25 iterations and checks the measured temperature
 * after each thermostat update. The expected temperature moves toward the
 * target by at most kTemperatureStep per update.
 *
 * @param target_temperature The temperature the thermostat should approach.
 */
void RunTemperatureTest(double target_temperature) {
    auto particles = MakeParticlesAtTemperature();

    // Use the actual temperature of this random sample as the starting point.
    const double initial_temperature = simulation::thermostats::ComputeTemperature(particles);
    EXPECT_NEAR(initial_temperature, kInitialTemperature, kTolerance);

    TemperatureSettings temperature_settings;
    temperature_settings.set_temperature_every = kUpdateEvery;
    temperature_settings.target_temperatures = std::vector<TemperatureTargetSetting>{
        {target_temperature, 0.0, 0, std::nullopt, kTemperatureStep}};

    const SimulationSettings settings{0.0, kSimulationIterations * kDeltaT + 1, kDeltaT};
    const LennardJones kernel{};

    // Assumes this constructor accepts TemperatureSettings as its fourth argument.
    SimulationSpec spec;
    spec.settings = settings;
    spec.temperature_settings = temperature_settings;
    spec.CalculateTemperatureTargetVariables();

    const SimulationSettings settings_arg = spec.settings;
    const TemperatureSettings temperature_arg = *spec.temperature_settings;

    simulation::Simulation sim{std::move(particles), settings_arg, temperature_arg, kernel};

    int update_count = 0;

    const auto post_iter = [&](const ParticleContainer &pc, const int iteration,
                               const double /*time*/) {
        std::cout << iteration << ": "
                  << simulation::thermostats::ComputeTemperature(
                         const_cast<ParticleContainer &>(pc))
                  << "\n";
        if (iteration == 0 || iteration % kUpdateEvery != 0) {
            return;
        }

        // The thermostat has applied one update at each multiple of 5.
        ++update_count;

        const double actual_temperature =
            simulation::thermostats::ComputeTemperature(const_cast<ParticleContainer &>(pc));

        const double max_change = kTemperatureStep * static_cast<double>(update_count);
        const double signed_change =
            std::copysign(std::min(std::abs(target_temperature - initial_temperature), max_change),
                          target_temperature - initial_temperature);
        const double expected_temperature = initial_temperature + signed_change;

        EXPECT_NEAR(actual_temperature, expected_temperature, kTolerance)
            << "iteration " << iteration << ", initial temperature " << initial_temperature
            << ", target temperature " << target_temperature;
    };

    sim.Run(post_iter);

    EXPECT_EQ(update_count, kSimulationIterations / kUpdateEvery);
}

}  // namespace

/** @brief Tests that the thermostat raises the temperature toward a higher target. */
TEST(SimulationTemperatureTest, HeatsTowardHigherTarget) { RunTemperatureTest(130); }

/** @brief Tests that the thermostat lowers the temperature toward a lower target. */
TEST(SimulationTemperatureTest, CoolsTowardLowerTarget) { RunTemperatureTest(70); }

/** @brief Tests that the thermostat maintains the starting temperature. */
TEST(SimulationTemperatureTest, HoldsAtStartingTemperature) { RunTemperatureTest(100); }
