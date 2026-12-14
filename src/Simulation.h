#pragma once
#include <cmath>
#include <functional>

#include "LennardJones.h"
#include "ParticleContainer.h"
#include "SimulationSpec.h"
#include "spdlog/spdlog.h"
#include "utils/ArrayUtils.h"
#include "utils/CompilerHints.h"

namespace simulation {

namespace detail {
inline void CalculateX(ParticleContainer &particles, const double delta_t) {
    const auto n = static_cast<std::int64_t>(particles.size());
#pragma omp parallel for schedule(static)
    INDEPENDENT_OMP_ITERATIONS
    for (std::int64_t i = 0; i < n; ++i) {
        ParticleRef p(particles, i);
        p.SetX(p.x() + delta_t * p.v() + (delta_t * delta_t / (2 * p.m())) * p.f());
    }
}

inline void CalculateV(ParticleContainer &particles, const double delta_t) {
    const auto n = static_cast<std::int64_t>(particles.size());
#pragma omp parallel for schedule(static)
    INDEPENDENT_OMP_ITERATIONS
    for (std::int64_t i = 0; i < n; ++i) {
        ParticleRef p(particles, i);
        p.SetV(p.v() + delta_t * (p.f() + p.old_f()) / (2 * p.m()));
    }
}

inline void CalculateEnergy(ParticleContainer &particles) {
    double total_kinetic_energy = 0;
    const auto n = static_cast<std::int64_t>(particles.size());
#pragma omp parallel for schedule(static)
    INDEPENDENT_OMP_ITERATIONS
    for (std::int64_t i = 0; i < n; ++i) {
        ParticleRef p(particles, i);
        total_kinetic_energy += 1 / 2 * p.m() + ArrayUtils::L2NormSquared(p.v());
    }
}
}  // namespace detail

/**
 * @brief Molecular dynamic simulation
 */
template <PairKernel Kernel = LennardJones>
class Simulation {
    ParticleContainer particles_;
    SimulationSettings settings_;
    Kernel kernel_;
    Vec3 gravity_{};

    /**
     * @brief Computes LJ for each particle pair
     *
     * computed once per pair and then applies to both using newtons third law: F_ij = - F_ji
     */
    void CalculateF();

   public:
    /// @brief Constructs a simulation from a parsed @p spec and pair force @p kernel.
    explicit Simulation(SimulationSpec spec, Kernel kernel = {})
        : particles_{spec.domain ? ParticleContainer{CellGrid{spec.domain->min, spec.domain->max,
                                                              spec.domain->cutoff,
                                                              spec.domain->boundary_conditions}}
                                 : ParticleContainer{}},
          settings_(spec.settings),
          kernel_(std::move(kernel)),
          gravity_(spec.domain ? spec.domain->gravity : Vec3{}) {
        auto cb = [&](const ParticleData &particle) { particles_.add(particle); };
        for (auto &gen : spec.generators) {
            std::visit([&](const auto &g) { g.ForEach(cb); }, gen);
        }
    }
    /// @brief Constructs a simulation directly from an initialized container @p pc, @p settings,
    /// and @p kernel
    explicit Simulation(ParticleContainer pc, const SimulationSettings &settings,
                        Kernel kernel = {})
        : particles_{std::move(pc)}, settings_(settings), kernel_(std::move(kernel)) {}
    /**
     * @brief Calculates each iteration of a simulation run
     *
     * calculates forces, positions, and velocities for each particle each iteration
     * beginning at settings.start_time until settings.end_time, with a step size
     * settings.delta_t
     * @param post_iteration callback invoked after each iteration and once before the first one
     *          Arguments-
     *          current state
     *          iteration count
     *          current time
     */
    void Run(const std::function<void(const ParticleContainer &, int, double)> &post_iteration);

    /**
     * @brief The number of iterations with the current `SimulationSettings`
     */
    int IterationCount() const;
};

template <PairKernel Kernel>
void Simulation<Kernel>::CalculateF() {
    particles_.Rebuild();
    particles_.ResetForces();

    particles_.ApplyPairForces(kernel_);
    particles_.ApplyBoundaryForces(kernel_);

    if (gravity_[0] == 0.0 && gravity_[1] == 0.0 && gravity_[2] == 0.0) {
        return;
    }
    particles_.ApplyExternalForces(gravity_);
}

template <PairKernel Kernel>
void Simulation<Kernel>::Run(
    const std::function<void(const ParticleContainer &, int, double)> &post_iteration) {
    const int iteration_count = IterationCount();

    if (particles_.size() == 0) {
        SPDLOG_WARN("No particles to simulate");
    }

    SPDLOG_DEBUG("Starting simulation: t = {} .. {}, dt = {}, {} iterations, {} particles",
                 settings_.start_time, settings_.end_time, settings_.delta_t, iteration_count,
                 particles_.size());

    CalculateF();

    post_iteration(particles_, 0, settings_.start_time);

    // for this loop, we assume: current x, current f and current v are known
    for (int iteration = 1; iteration <= iteration_count; ++iteration) {
        detail::CalculateX(particles_, settings_.delta_t);
        CalculateF();

        detail::CalculateV(particles_, settings_.delta_t);

        detail::CalculateEnergy(particles_);

        const double cur_time = settings_.start_time + settings_.delta_t * iteration;
        SPDLOG_TRACE("Iteration {} completed; t = {}", iteration, cur_time);

        post_iteration(particles_, iteration, cur_time);
    }
    SPDLOG_DEBUG("Simulation done");
}

template <PairKernel Kernel>
int Simulation<Kernel>::IterationCount() const {
    return static_cast<int>(
        std::llround((settings_.end_time - settings_.start_time) / settings_.delta_t));
}

}  // namespace simulation
