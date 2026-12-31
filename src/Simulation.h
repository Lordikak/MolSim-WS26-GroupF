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
}  // namespace detail

namespace thermostats {
inline double ComputeTemperature(const ParticleContainer &particles) {
    double total_kinetic_energy = 0;

    const auto n = static_cast<std::int64_t>(particles.size());
    if (n == 0) return 0.0;
#pragma omp parallel for schedule(static) reduction(+ : total_kinetic_energy)
    INDEPENDENT_OMP_ITERATIONS
    for (std::int64_t i = 0; i < n; ++i) {
        ParticleRef p(particles, i);
        total_kinetic_energy += 0.5 * p.m() * ArrayUtils::L2NormSquared(p.v());
    }
    // TODO implenet correct dimension handling
    constexpr int kDimensions = 3;

    return 2.0 * total_kinetic_energy / (kDimensions * static_cast<double>(n));  // k_B = 1
}

inline void RescaleVelocities(ParticleContainer &particles, const double scaling_factor) {
    const auto n = static_cast<std::int64_t>(particles.size());
#pragma omp parallel for schedule(static)
    INDEPENDENT_OMP_ITERATIONS
    for (std::int64_t i = 0; i < n; ++i) {
        ParticleRef p(particles, i);
        p.SetV(scaling_factor * p.v());
    }
}

inline void HandleTemperature(ParticleContainer &particles, int iteration,
                              const std::optional<TemperatureSettings> &temperature_settings) {
    if (!temperature_settings || iteration % temperature_settings->set_temperature_every != 0 ||
        temperature_settings->target_temperatures.empty() || particles.size() == 0) {
        return;
    }

    const auto &targets = temperature_settings->target_temperatures;
    auto it =
        std::ranges::upper_bound(targets, iteration, {}, &TemperatureTargetSetting::iteration);
    if (it == targets.begin()) {
        return;
    }
    const auto &current_target = *std::prev(it);

    const double current_temperature = ComputeTemperature(particles);
    const double target_temperature = current_target.target_temperature;

    double new_temp;

    if (!current_target.delta_temperature_per_update) {
        // if delta_temperature_per_update is not set, assume it is infinite.
        new_temp = target_temperature;
    } else {
        const double delta_temperature_per_update = *current_target.delta_temperature_per_update;

        // move toward the target by at most delta_temperature_per_update.
        if (std::abs(target_temperature - current_temperature) > delta_temperature_per_update) {
            new_temp =
                current_temperature + std::copysign(delta_temperature_per_update,
                                                    target_temperature - current_temperature);
        } else {
            new_temp = target_temperature;
        }
    }

    if (current_temperature == 0) return;
    const double scaling_factor = std::sqrt(new_temp / current_temperature);

    RescaleVelocities(particles, scaling_factor);
}
}  // namespace thermostats

/**
 * @brief Molecular dynamic simulation
 */
template <PairKernel Kernel = LennardJones>
class Simulation {
    ParticleContainer particles_;
    SimulationSettings settings_;
    std::optional<TemperatureSettings> temperature_settings_;
    Kernel kernel_;
    Vec3 gravity_{};

    /**
     * @brief Computes LJ for each particle pair
     *
     * computed once per pair and then applies to both using newtons third law: F_ij = - F_ji
     */
    void CalculateF();

    static SimulationSpec PrepareSpec(SimulationSpec spec) {
        spec.CalculateTemperatureTargetVariables();
        return spec;
    }

    static SimulationSpec PrepareSpec(SimulationSettings settings,
                                      TemperatureSettings temperature_settings) {
        SimulationSpec spec;
        spec.settings = std::move(settings);
        spec.temperature_settings = std::move(temperature_settings);
        spec.CalculateTemperatureTargetVariables();
        return spec;
    }

   public:
    /// @brief Constructs a simulation from @p spec and pair force @p kernel.
    explicit Simulation(SimulationSpec spec, Kernel kernel = {})
        : Simulation(PrepareSpec(std::move(spec)), std::move(kernel), PreparedTag{}) {}

    /// @brief Constructs a simulation direclty from an initialized container @p pc, @p settings,
    /// and @p kernel
    explicit Simulation(ParticleContainer pc, const SimulationSettings &settings,
                        Kernel kernel = {})
        : particles_{std::move(pc)}, settings_(settings), kernel_(std::move(kernel)) {}

    /// @brief Constructs a simulation direclty from an initialized container @p pc, @p settings,
    /// @p temperature_settings and @p kernel
    explicit Simulation(ParticleContainer pc, const SimulationSettings &settings,
                        const TemperatureSettings &temperature_settings, Kernel kernel = {})
        : Simulation(std::move(pc),
                     PrepareSpec(std::move(settings), std::move(temperature_settings)),
                     std::move(kernel), PreparedTag{}) {}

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

   private:
    struct PreparedTag {};

    Simulation(SimulationSpec spec, Kernel kernel, PreparedTag)
        : particles_{spec.domain ? ParticleContainer{CellGrid{spec.domain->min, spec.domain->max,
                                                              spec.domain->cutoff,
                                                              spec.domain->boundary_conditions}}
                                 : ParticleContainer{}},
          settings_(spec.settings),
          temperature_settings_(spec.temperature_settings),
          kernel_(std::move(kernel)),
          gravity_(spec.domain ? spec.domain->gravity : Vec3{}) {
        auto cb = [&](const ParticleData &particle) { particles_.add(particle); };
        for (auto &gen : spec.generators) {
            std::visit([&](const auto &g) { g.ForEach(cb); }, gen);
        }
    }

    Simulation(ParticleContainer pc, SimulationSpec spec, Kernel kernel, PreparedTag)
        : particles_{std::move(pc)},
          settings_(spec.settings),
          temperature_settings_(spec.temperature_settings),
          kernel_(std::move(kernel)) {}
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

        thermostats::HandleTemperature(particles_, iteration, temperature_settings_);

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
