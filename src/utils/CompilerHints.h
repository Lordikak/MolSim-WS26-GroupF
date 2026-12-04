#pragma once

/**
 * @brief Promises the compiler that iterations in the loop are independent from each other
 *
 * Place it directly before a loop, it allows vectorizing loops the compiler cant prove independent
 * iterations for.
 *
 * Also allows reordering of floating point sums inside the loop when using clang.
 */
#if defined(__INTEL_LLVM_COMPILER)
#define INDEPENDENT_ITERATIONS _Pragma("ivdep")
#elif defined(__clang__)
#define INDEPENDENT_ITERATIONS _Pragma("clang loop vectorize(assume_safety)")
// Maybe "clang loop vectorize(assume_safety) vectorize_predicate(enable) interleave_count(1)" (So
// it doesnt have the remainder loop)
#elif defined(__GNUC__)
#define INDEPENDENT_ITERATIONS _Pragma("GCC ivdep")
#else
#define INDEPENDENT_ITERATIONS
#endif

/**
 * @brief Same as INDEPENDENT_ITERATIONS but works with omp and GCC
 *
 * INDEPENDENT_ITERATIONS Fails when OpenMP and GCC is used so add this
 */
#if defined(__GNUC__) && !defined(__clang__) && defined(_OPENMP)
#define INDEPENDENT_OMP_ITERATIONS
#else
#define INDEPENDENT_OMP_ITERATIONS INDEPENDENT_ITERATIONS
#endif

/**
 * @brief Forces inlining of a function
 *
 * Place in front of the function
 */
#if defined(__GNUC__) || defined(__clang__)
#define FORCE_INLINE [[gnu::always_inline]] inline
#else
#define FORCE_INLINE inline
#endif
