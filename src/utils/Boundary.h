#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

/// @brief Domain boundary face identifiers and per-face boundary conditions.
namespace boundary {
/**
 * @brief Identifies one of the six axis-aligned faces of a 3D AABB simulation domain.
 *
 * Enumeration order encodes both axis (`value / 2`) and side (`value % 2 == 1` for max).
 */
struct Face {
    /// @brief Underlying face enum.
    enum Value : std::uint8_t { kXMin = 0, kXMax, kYMin, kYMax, kZMin, kZMax };

    Value value;  ///< Active face enum

    /// @brief Implicitly constructs a Face from its enumerator.
    constexpr Face(const Value v) : value(v) {}
    /// @return Normal axis index (`0` = X, `1` = Y, `2` = Z)
    [[nodiscard]] constexpr std::size_t Axis() const { return static_cast<std::size_t>(value) / 2; }
    /// @return `true` for max faces (`kXMax`/`kYMax`/`kZMax`), `false` for min faces
    [[nodiscard]] constexpr bool IsMax() const { return static_cast<std::size_t>(value) % 2 == 1; }
    /// @return Dense index in `[0, 6)` matching `FaceBoundaryConfiguration::by_face`
    [[nodiscard]] constexpr std::size_t Index() const { return value; }
    /// @return Config key name (`"min_x"` .. `"max_z"`)
    [[nodiscard]] constexpr std::string_view Name() const {
        constexpr std::array<std::string_view, 6> kNames{"min_x", "max_x", "min_y",
                                                         "max_y", "min_z", "max_z"};
        return kNames[Index()];
    }
    constexpr bool operator==(const Face &) const = default;
};

/// @brief All six domain faces in index order
constexpr std::array<Face, 6> kAllFaces{Face::kXMin, Face::kXMax, Face::kYMin,
                                        Face::kYMax, Face::kZMin, Face::kZMax};

/// @brief Boundary behavior applied at a domain face
enum class Condition : std::uint8_t {
    kOutflow,     ///< Particles entering the halo are removed
    kReflecting,  ///< Particles experience repulsive ghost-particle forces from the wall
};

/// @brief Per-face boundary condition
struct FaceBoundaryConfiguration {
    /// @brief Boundary conditions indexed by `Face::Index()`
    std::array<Condition, 6> by_face{
        Condition::kOutflow,  // kXMin
        Condition::kOutflow,  // kXMax
        Condition::kOutflow,  // kYMin
        Condition::kOutflow,  // kYMax
        Condition::kOutflow,  // kZMin
        Condition::kOutflow   // kZMax
    };

    /// @return Configured boundary condition for @p face
    [[nodiscard]] Condition For(const Face face) const { return by_face[face.Index()]; }
};
}  // namespace boundary
