#include <gtest/gtest.h>

#include <string>

#include "../src/LennardJones.h"
#include "../src/ParticleContainer.h"
#include "../src/Simulation.h"
#include "../src/utils/Boundary.h"

namespace {
constexpr Vec3 kDomainMin{0.0, 0.0, 0.0};
constexpr Vec3 kDomainMax{10.0, 10.0, 10.0};
constexpr double kCutoff = 3.0;
}  // namespace

class BoundaryFaceTest : public ::testing::TestWithParam<boundary::Face> {};

TEST_P(BoundaryFaceTest, ReflectingWallReverseNormalVelocity) {
    const boundary::Face face = GetParam();
    const std::size_t axis = face.Axis();
    const std::size_t tan = (axis + 1) % 3;
    boundary::FaceBoundaryConfiguration bc{};
    bc.by_face[face.Index()] = boundary::Condition::kReflecting;

    ParticleContainer particles{CellGrid{kDomainMin, kDomainMax, kCutoff, bc}};
    Vec3 x{5.0, 5.0, 5.0};
    x[axis] = face.IsMax() ? 9.0 : 1.0;
    Vec3 v{0.0, 0.0, 0.0};
    v[axis] = face.IsMax() ? 5.0 : -5.0;
    v[tan] = 1.0;
    particles.add(x, v, {1.0});

    constexpr SimulationSettings kSimulationSettings = {0.0, 0.4, 0.0005};
    simulation::Simulation sim{std::move(particles), kSimulationSettings,
                               LennardJones{.r_cutoff = kCutoff}};

    const int steps = sim.IterationCount();
    Vec3 final_v{};
    sim.Run([&](const ParticleContainer &pc, const int iter, const double) {
        ASSERT_EQ(pc.size(), 1u);
        for (std::size_t d = 0; d < 3; ++d) {
            EXPECT_GE(pc.x(0)[d], kDomainMin[d]);
            EXPECT_LE(pc.x(0)[d], kDomainMax[d]);
        }
        if (iter == steps) final_v = pc.v(0);
    });
    // In the timeframe the particle should be away from the wall again.
    EXPECT_NEAR(final_v[axis], -v[axis], 1e-2);
    EXPECT_NEAR(final_v[tan], v[tan], 1e-12);
}

TEST_P(BoundaryFaceTest, OutflowDropsParticle) {
    const boundary::Face face = GetParam();
    const std::size_t axis = face.Axis();

    ParticleContainer particles{CellGrid{kDomainMin, kDomainMax, kCutoff}};
    Vec3 x{5.0, 5.0, 5.0};
    x[axis] = face.IsMax() ? 9.0 : 1.0;
    Vec3 v{0.0, 0.0, 0.0};
    v[axis] = face.IsMax() ? 5.0 : -5.0;
    particles.add(x, v, {1.0});

    simulation::Simulation sim{
        std::move(particles), {0.0, 0.3, 0.001}, LennardJones{.r_cutoff = kCutoff}};
    const int steps = sim.IterationCount();
    std::size_t final_count = 1;
    sim.Run([&](const ParticleContainer &p, const int iter, const double) {
        if (iter == steps) final_count = p.size();
    });

    EXPECT_EQ(final_count, 0u);
}

INSTANTIATE_TEST_SUITE_P(AllFaces, BoundaryFaceTest, ::testing::ValuesIn(boundary::kAllFaces),
                         [](const auto &info) { return std::string{info.param.Name()}; });

class BoundaryCornerTest : public ::testing::TestWithParam<std::tuple<bool, bool, bool>> {};

TEST_P(BoundaryCornerTest, ReflectingCornerReverseNormalVelocity) {
    const auto [dx, dy, dz] = GetParam();
    const std::array<bool, 3> directions{dx, dy, dz};
    boundary::FaceBoundaryConfiguration bc{};
    bc.by_face.fill(boundary::Condition::kReflecting);

    Vec3 x{};
    for (std::size_t d = 0; d < 3; ++d) {
        x[d] = directions[d] ? 9. : 1.;
    }
    Vec3 v{};
    for (std::size_t d = 0; d < 3; ++d) {
        v[d] = directions[d] ? 5. : -5.;
    }

    ParticleContainer particles{CellGrid{kDomainMin, kDomainMax, kCutoff, bc}};
    particles.add(x, v, {1.0});

    constexpr SimulationSettings kSimulationSettings = {0.0, 0.4, 0.0005};
    simulation::Simulation sim{std::move(particles), kSimulationSettings,
                               LennardJones{.r_cutoff = kCutoff}};

    const int steps = sim.IterationCount();
    Vec3 final_v{};
    sim.Run([&](const ParticleContainer &pc, const int iter, const double) {
        ASSERT_EQ(pc.size(), 1u);
        for (std::size_t d = 0; d < 3; ++d) {
            EXPECT_GE(pc.x(0)[d], kDomainMin[d]);
            EXPECT_LE(pc.x(0)[d], kDomainMax[d]);
        }
        if (iter == steps) final_v = pc.v(0);
    });
    // In the timeframe the particle should be away from the wall again.
    for (std::size_t d = 0; d < 3; ++d) {
        EXPECT_NEAR(final_v[d], -v[d], 1e-2);
    }
}

static std::string CornerName(const testing::TestParamInfo<std::tuple<bool, bool, bool>> &info) {
    const auto [x, y, z] = info.param;
    return std::string(x ? "maxX_" : "minX_") + (y ? "maxY_" : "minY_") + (z ? "maxZ" : "minZ");
}

INSTANTIATE_TEST_SUITE_P(AllCorners, BoundaryCornerTest,
                         ::testing::Combine(::testing::Bool(), ::testing::Bool(),
                                            ::testing::Bool()),
                         CornerName);
