#include <gtest/gtest.h>
#include <spdlog/spdlog.h>

#include <ranges>

#include "../src/LennardJones.h"
#include "../src/ParticleContainer.h"
#include "../src/Simulation.h"
#include "../src/utils/Vec3.h"

constexpr double kErrorEpsilon = 1e-4;
constexpr double kDeltaT = 0.0002;
constexpr double kEndTime = 10000 * kDeltaT;

/**
 *@brief Test whether the system conserves energy
 *
 *Computes summed kinetic and potential energy for each particle in the system against original
 *value. Error scales with delta_t ^ 2
 *
 *Runs a reduced duration simulation querying every ten iterations
 */
TEST(SimulationTest, EnergyConserved) {
    constexpr int kCheckEvery = 10;  // run a check every ten iterations

    ParticleContainer particles{};
    Vec3 x_one{0.0, 0.0, 0.0}, x_two{0.0, 2.0, 0.0};
    Vec3 v_one{0.0, 0.0, 0.0}, v_two{0.0, -.5, 0.0};
    double m_one = 1, m_two = 1;

    particles.add(x_one, v_one, {m_one});
    particles.add(x_two, v_two, {m_two});

    LennardJones lj{};
    const double original_energy = particles.CalculateEnergy(lj);

    simulation::Simulation sim{std::move(particles), {0, kEndTime, kDeltaT}, lj};

    const auto post_iter = [&lj, original_energy](const ParticleContainer &p, const int iteration,
                                                  const double /*time*/) {
        if (iteration % kCheckEvery == 0) {
            const double current_energy = p.CalculateEnergy(lj);
            EXPECT_NEAR(original_energy, current_energy, 2000.0 * kDeltaT * kDeltaT);
        }
    };

    sim.Run(post_iter);
}

/**
 * @brief Test whether the system conserves linear momentum
 *
 * Computes net linear momentum of an iteration against an original value
 *
 * Runs a reduced duration simulation querying every ten iterations
 */
TEST(SimulationTest, MomentumConserved) {
    constexpr int kCheckEvery = 10;  // run a check every ten iterations

    ParticleContainer particles{};
    Vec3 x_one{0.0, 0.0, 0.0}, x_two{0.0, 2.0, 0.0}, x_three{2.0, 0.0, 0.0}, x_four{-1.5, 0.0, 0.0},
        x_five{-3.0, -3.0, 0.0};
    Vec3 v_one{0.0, 0.0, 0.0}, v_two{0.0, -0.5, 0.0}, v_three{0.0, -0.5, 0.0},
        v_four{0.5, 0.5, 0.0}, v_five{0.25, 0.25, 0.0};
    double m_one = 1, m_two = 1, m_three = 3, m_four = 0.5, m_five = 2.0;

    particles.add(x_one, v_one, {m_one});
    particles.add(x_two, v_two, {m_two});
    particles.add(x_three, v_three, {m_three});
    particles.add(x_four, v_four, {m_four});
    particles.add(x_five, v_five, {m_five});

    Vec3 original_momentum = {0.0, 0.0, 0.0};

    LennardJones lj{};

    // caculate original net linear momentum
    for (auto p : particles) {
        original_momentum = original_momentum + p.m() * p.v();
    }

    simulation::Simulation sim{std::move(particles), {0, kEndTime, kDeltaT}, lj};

    const auto post_iter = [original_momentum](const ParticleContainer &pc, const int iteration,
                                               const double /*time*/) {
        if (iteration % kCheckEvery == 0) {
            // calculate momentum of each iteration
            Vec3 current_momentum = {0.0, 0.0, 0.0};

            for (auto p : pc) {
                current_momentum = current_momentum + p.m() * p.v();
            }
            // check each component of the momentum against each other
            EXPECT_NEAR(current_momentum[0], original_momentum[0], kErrorEpsilon);
            EXPECT_NEAR(current_momentum[1], original_momentum[1], kErrorEpsilon);
            // Should always be 0.0 in 2D simulations
            EXPECT_NEAR(current_momentum[2], original_momentum[2], kErrorEpsilon);
        }
    };

    sim.Run(post_iter);
}

namespace {
struct ParticleState {
    Vec3 x;
    Vec3 v;
};
}  // namespace

TEST(SimulationTest, LinkedCellsMatchesSingleCell) {
    constexpr double kCutoff = 3.0;
    constexpr SimulationSettings kSettings{0.0, .4, .0005};

    const ParticleCuboid c1{{8.0, 8.0, 5.0}, {4, 4, 2}, 1.1225, {1.0}, {0.0, 0.0, 0.0}, 0.0};
    const ParticleCuboid c2{{14.0, 8.0, 5.0}, {4, 4, 2}, 1.1225, {1.0}, {-5.0, 0.0, 0.0}, 0.0};

    constexpr Vec3 kDomainMin = {0.0, 0.0, 0.0};
    constexpr Vec3 kDomainMax = {30.0, 30.0, 15.0};
    ParticleContainer linked{CellGrid{kDomainMin, kDomainMax, kCutoff}};
    ParticleContainer single{};
    for (const auto &cuboid : {c1, c2}) {
        cuboid.ForEach([&](const ParticleData &pd) {
            linked.add(pd);
            single.add(pd);
        });
    }

    const LennardJones kernel{.r_cutoff = kCutoff};
    simulation::Simulation sim_linked{std::move(linked), kSettings, kernel};
    const int steps = sim_linked.IterationCount();
    std::vector<ParticleState> linked_parts;
    sim_linked.Run([&](const ParticleContainer &pc, const int iter, const double) {
        if (iter == steps) {
            for (auto p : pc) {
                linked_parts.push_back({p.x(), p.v()});
            }
        }
    });

    simulation::Simulation sim_single{std::move(single), kSettings, kernel};
    std::vector<ParticleState> single_parts;
    sim_single.Run([&](const ParticleContainer &pc, const int iter, const double) {
        if (iter == steps) {
            for (auto p : pc) {
                single_parts.push_back({p.x(), p.v()});
            }
        }
    });

    ASSERT_EQ(linked_parts.size(), single_parts.size());

    std::vector<bool> matched(linked_parts.size(), false);

    for (auto &[x, v] : single_parts) {
        double closest_dist = std::numeric_limits<double>::infinity();
        ParticleState closest_particle;
        std::size_t closest_idx = 0;
        for (const auto i : std::views::iota(std::size_t{0}, linked_parts.size())) {
            auto &[x2, v2] = linked_parts[i];
            const double dist = ArrayUtils::L2Norm(x - x2);
            if (dist < closest_dist) {
                closest_dist = dist;
                closest_idx = i;
                closest_particle = {x2, v2};
            }
        }
        for (std::size_t d = 0; d < 3; ++d) {
            EXPECT_NEAR(x[d], closest_particle.x[d], 1e-9);
            EXPECT_NEAR(v[d], closest_particle.v[d], 1e-9);
        }
        EXPECT_FALSE(matched[closest_idx]);
        matched[closest_idx] = true;
    }
}
