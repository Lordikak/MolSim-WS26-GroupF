#include <gtest/gtest.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <ranges>
#include <vector>

#include "../src/LennardJones.h"
#include "../src/ParticleContainer.h"
#include "../src/Simulation.h"
#include "../src/inputReader/YamlReader.h"

namespace {
struct ParticleState {
    Vec3 x;
    Vec3 v;
};

std::vector<ParticleState> RunFromFile(const std::filesystem::path &input_path) {
    file_reader::YamlReader reader{input_path.string()};
    SimulationSpec spec = reader.Read(SimulationSettings{});

    LennardJones kernel{};
    if (spec.domain) {
        kernel.r_cutoff = spec.domain->cutoff;
    }

    simulation::Simulation sim{std::move(spec), kernel};
    const int steps = sim.IterationCount();
    std::vector<ParticleState> result;
    sim.Run([&](const ParticleContainer &pc, const int iter, const double) {
        if (iter == steps) {
            result.reserve(pc.size());
            for (const auto p : pc) {
                result.push_back({p.x(), p.v()});
            }
        }
    });
    return result;
}

std::vector<ParticleState> ReadFromFile(const std::filesystem::path &path) {
    std::ifstream in(path);
    std::vector<ParticleState> parts;
    ParticleState p{};
    while (in >> p.x[0] >> p.x[1] >> p.x[2] >> p.v[0] >> p.v[1] >> p.v[2]) {
        parts.push_back(p);
    }
    return parts;
}
}  // namespace

// Regenerate after INTENDED physics changes by setting UPDATE_GOLDEN=1
TEST(RegressionTest, MatchesGoldenOutput) {
    const std::filesystem::path data_dir{TEST_DATA_DIR};
    const auto input_path = data_dir / "regression.yaml";
    const auto golden_path = data_dir / "regression_expected.txt";

    const auto actual = RunFromFile(input_path);
    ASSERT_FALSE(actual.empty());

    if (std::getenv("UPDATE_GOLDEN") != nullptr) {
        std::ofstream out(golden_path);
        ASSERT_TRUE(out.is_open()) << "Could not write golden file: " << golden_path;

        out << std::setprecision(15);

        for (const auto &[x, v] : actual) {
            out << x[0] << ' ' << x[1] << ' ' << x[2] << ' ' << v[0] << ' ' << v[1] << ' ' << v[2]
                << '\n';
        }
        GTEST_SKIP() << "Updated golden file: " << golden_path;
    }

    auto expected = ReadFromFile(golden_path);

    ASSERT_EQ(actual.size(), expected.size());
    std::vector<bool> matched(expected.size(), false);
    for (const auto &[x, v] : actual) {
        double closest_dist = std::numeric_limits<double>::infinity();
        std::size_t closest_idx = 0;
        for (const auto i : std::views::iota(std::size_t{0}, expected.size())) {
            const double dist = ArrayUtils::L2Norm(x - expected[i].x);
            if (dist < closest_dist) {
                closest_dist = dist;
                closest_idx = i;
            }
        }
        for (std::size_t d = 0; d < 3; ++d) {
            EXPECT_NEAR(x[d], expected[closest_idx].x[d], 1e-7);
            EXPECT_NEAR(v[d], expected[closest_idx].v[d], 1e-7);
        }
        EXPECT_FALSE(matched[closest_idx]);
        matched[closest_idx] = true;
    }
}
