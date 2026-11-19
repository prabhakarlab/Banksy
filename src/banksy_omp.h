#ifndef BANKSY_OMP_H
#define BANKSY_OMP_H

#include <cstdlib>

// ── OpenMP work threshold ───────────────────────────────────────────────────
// Team creation costs more than a small region saves, and the solver issues
// many tiny regions (lanczos_reorth opens 4*ncols per call). Regions below
// this iteration count run serially; above it they parallelize as before.
// Override with BANKSY_OMP_MIN_WORK; 0 disables the guard.
inline long long omp_min_work() {
    static const long long v = [] {
        const char* e = std::getenv("BANKSY_OMP_MIN_WORK");
        if (e == nullptr || *e == '\0') return 50000LL;
        return std::atoll(e);
    }();
    return v;
}

#endif
