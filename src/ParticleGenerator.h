#pragma once

#include <functional>
#include <memory>

#include "utils/MaxwellBoltzmannDistribution.h"
#include "utils/ParticleData.h"
#include "utils/Vec3.h"

class ParticleGenerator {
   public:
    virtual ~ParticleGenerator() = default;
    virtual void ForEach(const std::function<void(const ParticleData &)> &call_back) const = 0;
};

using GeneratorVector = std::vector<std::unique_ptr<ParticleGenerator>>;

/**
 * @brief initialize a molecule cuboid
 *
 * contains the lower left most particle and each dimension, as well as
 * the space between each particle
 *
 * overloads an iterator with callback for particle initialization
 */
class ParticleCuboid final : public ParticleGenerator {
   private:
    Vec3 min_;
    std::array<std::size_t, 3> particle_counts_;
    double spacing_;
    double mass_;
    Vec3 initial_velocity_;
    double brownian_velocity_;
    std::size_t brownian_v_dimensionality_{3};  // either two or three

   public:
    ParticleCuboid(const Vec3 &min, const std::array<std::size_t, 3> &particle_counts,
                   const double spacing, const double mass, const Vec3 &initial_velocity,
                   const double brownian_velocity)
        : min_(min),
          particle_counts_(particle_counts),
          spacing_(spacing),
          mass_(mass),
          initial_velocity_(initial_velocity),
          brownian_velocity_(brownian_velocity) {}

    ParticleCuboid(const Vec3 &min, const std::array<std::size_t, 3> &particle_counts,
                   const double spacing, const double mass, const Vec3 &initial_velocity,
                   const double brownian_velocity, const std::size_t dimensionality)
        : ParticleCuboid{min, particle_counts, spacing, mass, initial_velocity, brownian_velocity} {
        brownian_v_dimensionality_ = dimensionality;
    }

    void ForEach(const std::function<void(const ParticleData &)> &call_back) const override {
        for (std::size_t i = 0; i < particle_counts_[0]; ++i) {
            for (std::size_t j = 0; j < particle_counts_[1]; ++j) {
                for (std::size_t k = 0; k < particle_counts_[2]; ++k) {
                    const Vec3 position{min_[0] + static_cast<double>(i) * spacing_,
                                        min_[1] + static_cast<double>(j) * spacing_,
                                        min_[2] + static_cast<double>(k) * spacing_};

                    auto random_velocity = maxwellBoltzmannDistributedVelocity(
                        brownian_velocity_, brownian_v_dimensionality_);

                    const Vec3 velocity = initial_velocity_ + random_velocity;

                    call_back(ParticleData{position, velocity, mass_});
                }
            }
        }
    }
};

/**
 * @brief initialize a cylindrical molecule
 *
 * contains the location of the center of the lower round face, its radius, height
 * as well as the velocity of the whole cylinder and the spacing between and mass of each particle
 * contains the mean value of the brownian velocity
 */
class ParticleDisc final : public ParticleGenerator {
   private:
    Vec3 center_;
    std::size_t radius_;
    std::size_t height_;
    double spacing_;
    double mass_;
    Vec3 initial_velocity_;
    double brownian_velocity_;
    std::size_t brownian_v_dimensionality_{3};  // either two or three

   public:
    ParticleDisc(const Vec3 &center, const std::size_t radius, const std::size_t height,
                 const double spacing, const double mass, const Vec3 &initial_velocity,
                 const double brownian_velocity)
        : center_(center),
          radius_(radius),
          height_(height),
          spacing_(spacing),
          mass_(mass),
          initial_velocity_(initial_velocity),
          brownian_velocity_(brownian_velocity) {}

    ParticleDisc(const Vec3 &center, const std::size_t radius, const std::size_t height,
                 const double spacing, const double mass, const Vec3 &initial_velocity,
                 const double brownian_velocity, const std::size_t dimensionality)
        : ParticleDisc{center, radius, height, spacing, mass, initial_velocity, brownian_velocity} {
        brownian_v_dimensionality_ = dimensionality;
    }

    void ForEach(const std::function<void(const ParticleData &)> &call_back) const override {
        // calculate and save the radius squared distance
        const int r = static_cast<int>(radius_);
        const int r2 = r * r;

        // consider a square of length 2 * radius
        for (int i = -r; i <= r; ++i) {
            for (int j = -r; j <= r; ++j) {
                for (std::size_t k = 0; k < height_; ++k) {
                    // if distance from center leq to radius, initialize
                    // avoid sqrt
                    if (i * i + j * j <= r2) {
                        const Vec3 position{center_[0] + static_cast<double>(i) * spacing_,
                                            center_[1] + static_cast<double>(j) * spacing_,
                                            center_[2] + static_cast<double>(k) * spacing_};

                        auto random_velocity = maxwellBoltzmannDistributedVelocity(
                            brownian_velocity_, brownian_v_dimensionality_);

                        const Vec3 velocity = initial_velocity_ + random_velocity;

                        call_back(ParticleData{position, velocity, mass_});
                    }
                }
            }
        }
    }
};

/**
 * @brief compatibility method to support single particle initialization from txt file
 *
 * generates a single particle with a position, velocity, and mass
 */
class ParticleSingleton final : public ParticleGenerator {
   private:
    ParticleData pd_;

   public:
    explicit ParticleSingleton(const ParticleData &pd) : pd_(pd) {}

    void ForEach(const std::function<void(const ParticleData &)> &call_back) const override {
        call_back(pd_);
    }
};
