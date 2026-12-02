#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace boundary {
struct Face {
    enum Value : std::uint8_t { kXMin = 0, kXMax, kYMin, kYMax, kZMin, kZMax };

    Value value;

    constexpr Face(const Value v) : value(v) {}
    [[nodiscard]] constexpr std::size_t Axis() const { return static_cast<std::size_t>(value) / 2; }
    [[nodiscard]] constexpr bool IsMax() const { return static_cast<std::size_t>(value) % 2 == 1; }
    [[nodiscard]] constexpr std::size_t Index() const { return value; }
    [[nodiscard]] constexpr std::string_view Name() const {
        constexpr std::array<std::string_view, 6> kNames{"min_x", "max_x", "min_y",
                                                         "max_y", "min_z", "max_z"};
        return kNames[Index()];
    }
    constexpr bool operator==(const Face &) const = default;
};

constexpr std::array<Face, 6> kAllFaces{Face::kXMin, Face::kXMax, Face::kYMin,
                                        Face::kYMax, Face::kZMin, Face::kZMax};

enum class Condition : std::uint8_t { kOutflow, kReflecting };
struct FaceBoundaryConfiguration {
    std::array<Condition, 6> by_face{
        Condition::kOutflow,  // kXMin
        Condition::kOutflow,  // kXMax
        Condition::kOutflow,  // kYMin
        Condition::kOutflow,  // kYMax
        Condition::kOutflow,  // kZMin
        Condition::kOutflow   // kZMax
    };

    [[nodiscard]] Condition For(const Face face) const { return by_face[face.Index()]; }
};
}  // namespace boundary
