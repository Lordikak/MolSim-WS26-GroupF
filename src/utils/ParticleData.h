#pragma once
#include "Vec3.h"

/// @brief Initial properties of a single particle emitted by a generator
struct ParticleData {
    Vec3 position;  ///< Initial position
    Vec3 velocity;  ///< Initial velocity
    double mass;    ///< Particle mass
};
