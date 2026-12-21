#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// Extracted from convect_diff.cpp at 7398b89. The console and server share
// the same Power_law::acof and corrected Dif::solve passes. Indices are [x][y].
namespace power {
using Grid = std::vector<std::vector<double>>;

inline double acof(double D, double F) {
    return D == 0 ? 0 : std::max(0., std::pow(1. - .1 * std::abs(F / D), 5));
}

// Power_law::neighbor_coeff, F positive into the cell.
inline double neighbor(double D, double F) {
    return D * acof(D, F) + std::max(0., F);
}

// One Thomas step for either axis. Do not hide a zero pivot with an epsilon.
inline bool advance(int k, double minus, double diagonal, double plus, double rhs,
                    std::vector<double>& PT, std::vector<double>& QT) {
    const double denom = diagonal - PT[k - 1] * minus;
    if (!(denom > 0) || !std::isfinite(denom))
        return false;
    PT[k] = plus / denom;
    QT[k] = (rhs + minus * QT[k - 1]) / denom;
    return true;
}

struct Sweeps {
    int L2, M2;
    Grid &T, &TEMPS;
    const Grid &B, &AP, &AIM, &AIP, &AJM, &AJP;
    std::vector<std::vector<double>>& PT, &QT;
    const int workers;

    void run(bool along_x = true, bool along_y = true) {
        int invalid = 0;
#ifdef _OPENMP
        #pragma omp parallel if(workers > 1) num_threads(workers) reduction(|:invalid)
#endif
        {
#ifdef _OPENMP
            const int tid = omp_get_thread_num();
#else
            const int tid = 0;
#endif
            auto& pt = PT[tid];
            auto& qt = QT[tid];
            // Every thread takes the same branches. The implicit barriers
            // finish each right-hand side and pass before the next one.
            if (along_x) {
#ifdef _OPENMP
                #pragma omp for schedule(static)
#endif
                for (int j = 1; j < M2; ++j)
                    for (int i = 1; i < L2; ++i)
                        TEMPS[i][j] = B[i][j] + AJM[i][j] * T[i][j - 1] + AJP[i][j] * T[i][j + 1];

#ifdef _OPENMP
                #pragma omp for schedule(static)
#endif
                for (int j = 1; j < M2; ++j) {
                    pt[0] = 0;
                    qt[0] = T[0][j];
                    bool ok = true;
                    for (int i = 1; i < L2 && ok; ++i)
                        ok = advance(i, AIM[i][j], AP[i][j], AIP[i][j], TEMPS[i][j], pt, qt);
                    if (!ok) { invalid = 1; continue; }
                    for (int i = L2 - 1; i >= 1; --i)
                        T[i][j] = T[i + 1][j] * pt[i] + qt[i];
                }
            }
            if (along_y) {
#ifdef _OPENMP
                #pragma omp for schedule(static)
#endif
                for (int j = 1; j < M2; ++j)
                    for (int i = 1; i < L2; ++i)
                        TEMPS[i][j] = B[i][j] + AIM[i][j] * T[i - 1][j] + AIP[i][j] * T[i + 1][j];

#ifdef _OPENMP
                #pragma omp for schedule(static)
#endif
                for (int i = 1; i < L2; ++i) {
                    pt[0] = 0;
                    qt[0] = T[i][0];
                    bool ok = true;
                    for (int j = 1; j < M2 && ok; ++j)
                        ok = advance(j, AJM[i][j], AP[i][j], AJP[i][j], TEMPS[i][j], pt, qt);
                    if (!ok) { invalid = 1; continue; }
                    for (int j = M2 - 1; j >= 1; --j)
                        T[i][j] = T[i][j + 1] * pt[j] + qt[j];
                }
            }
        }
        // Never allow an exception to cross an OpenMP parallel region.
        if (invalid) throw std::runtime_error("Invalid PowerLaw pivot");
    }
};
} // namespace power
