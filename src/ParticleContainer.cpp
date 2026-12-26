#include "ParticleContainer.h"

#include <spdlog/spdlog.h>

#include <algorithm>
#include <cmath>
#include <span>
#include <stdexcept>

#include "utils/VectorUtils.h"

CellGrid::CellGrid(Vec3 min, Vec3 max, const double r_cutoff,
                   const boundary::FaceBoundaryConfiguration boundaries)
    : domain_min_(std::move(min)), domain_max_(std::move(max)), boundaries_(boundaries) {
    if (!(r_cutoff > 0.0)) throw std::invalid_argument("r_cutoff must be > 0");
    const Vec3 size = domain_max_ - domain_min_;
    for (int d = 0; d < 3; d++) {
        if (!(size[d] > 0.0))
            throw std::invalid_argument("domain size must be > 0 in every dimension");
        const double ratio = size[d] / r_cutoff;
        const Index n = std::max<Index>(1, static_cast<Index>(ratio));
        cell_size_[d] = size[d] / n;
        inv_cell_size_[d] = 1 / cell_size_[d];
        count_[d] = n + 2;
    }
    cell_count_ = count_[0] * count_[1] * count_[2];
}

CellCoords CellGrid::CellOf(const Vec3 &x) const {
    const auto axis = [&](const std::size_t d) -> Index {
        const double rel = (x[d] - domain_min_[d]) * inv_cell_size_[d];
        return rel < 0.0
                   ? Index{0}
                   : static_cast<Index>(std::min(rel + 1.0, static_cast<double>(count_[d] - 1)));
    };
    return {axis(0), axis(1), axis(2)};
}
CellCoords CellGrid::VecIndex(const Index c) const {
    const Index x = c % count_[0];
    const Index yz = c / count_[0];
    return {x, yz % count_[1], yz / count_[1]};
}
bool CellGrid::IsHalo(const Index c) const { return IsHalo(VecIndex(c)); }
bool CellGrid::IsHalo(const CellCoords &c) const {
    const auto outside = [&](const std::size_t d) { return c[d] == 0 || c[d] == count_[d] - 1; };
    return outside(0) || outside(1) || outside(2);
}

constexpr Index kDropped = std::numeric_limits<Index>::max();

void ParticleContainer::Rebuild() {
    bool moved = keys_.size() != size();
    keys_.resize(size());
    // For some reason it only vectorizes for signed, f**** stupid compiler
    const auto n = static_cast<std::int64_t>(size());
#pragma omp parallel for schedule(static) reduction(|| : moved)
    INDEPENDENT_OMP_ITERATIONS
    for (std::int64_t i = 0; i < n; ++i) {
        const CellCoords index_vec = grid_.CellOf(x(i));
        const Index index = grid_.IsHalo(index_vec) ? kDropped : grid_.LinearIndex(index_vec);
        moved |= index != keys_[i];
        keys_[i] = index;
    }

    if (!moved) {
        return;
    }

    cell_particle_count_.assign(grid_.CellCount(), 0);
    for (const Index key : keys_) {
        if (key != kDropped) ++cell_particle_count_[key];
    }

    Index prefix_sum = 0;

    for (std::size_t i = 0; i < cell_particle_count_.size(); i++) {
        const Index current_count = cell_particle_count_[i];
        cell_particle_count_[i] = prefix_sum;
        prefix_sum += current_count;
    }

    // Copy sum
    cell_start_ = cell_particle_count_;
    cell_start_.push_back(prefix_sum);
    perm_.resize(prefix_sum);

    // Build backward map
    for (Index i = 0; i < n; ++i) {
        if (keys_[i] == kDropped) continue;
        perm_[cell_particle_count_[keys_[i]]++] = i;
    }

#if SPDLOG_ACTIVE_LEVEL <= SPDLOG_LEVEL_DEBUG
    Index shifted = 0;
    for (Index j = 0; j < prefix_sum; ++j) shifted += perm_[j] != j;
    SPDLOG_DEBUG("Rebuild: {} of {} slots shifted", shifted, prefix_sum);
#endif

    x_.Permutate(perm_, scratch_double_);
    v_.Permutate(perm_, scratch_double_);
    f_.Permutate(perm_, scratch_double_);
    vector_utils::Permutate(m_, perm_, scratch_double_);
    vector_utils::Permutate(type_, perm_, scratch_int_);
    vector_utils::Permutate(half_sigma_, perm_, scratch_double_);
    vector_utils::Permutate(sqrt_24_epsilon_, perm_, scratch_double_);

    keys_.resize(prefix_sum);
    for (Index c = 0; c < grid_.CellCount(); ++c) {
        std::fill(keys_.begin() + cell_start_[c], keys_.begin() + cell_start_[c + 1], c);
    }
}

void ParticleContainer::add(const Vec3 &x, const Vec3 &v, const Material material, const int type) {
    x_.push_back(x);
    v_.push_back(v);
    f_.push_back(Vec3{});
    old_f_.push_back(Vec3{});
    m_.push_back(material.mass);
    type_.push_back(type);
    half_sigma_.push_back(material.sigma / 2.0);
    sqrt_24_epsilon_.push_back(std::sqrt(24.0 * material.epsilon));
}

void ParticleContainer::reserve(const std::size_t n) {
    x_.reserve(n);
    v_.reserve(n);
    f_.reserve(n);
    old_f_.reserve(n);
    m_.reserve(n);
    type_.reserve(n);
    half_sigma_.reserve(n);
    sqrt_24_epsilon_.reserve(n);
}
