#pragma once
#include "Vec3.h"

constexpr double kDefaultSigma = 1.0;
constexpr double kDefaultEpsilon = 5.0;

struct Material {
    double mass;  ///< Particle mass
    double sigma = kDefaultSigma;
    double epsilon = kDefaultEpsilon;
};

/// @brief Initial properties of a single particle emitted by a generator
struct ParticleData {
    Vec3 position;  ///< Initial position
    Vec3 velocity;  ///< Initial velocity
    Material material;
    int type = 0;
};
