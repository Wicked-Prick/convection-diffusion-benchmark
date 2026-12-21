#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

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
inline void advance(int k, double minus, double diagonal, double plus, double rhs,
                    std::vector<double>& PT, std::vector<double>& QT) {
    const double denom = diagonal - PT[k - 1] * minus;
    if (!(denom > 0) || !std::isfinite(denom))
        throw std::runtime_error("Invalid PowerLaw pivot");
    PT[k] = plus / denom;
    QT[k] = (rhs + minus * QT[k - 1]) / denom;
}

struct Sweeps {
    int L2, M2;
    Grid &T, &TEMPS;
    const Grid &B, &AP, &AIM, &AIP, &AJM, &AJP;
    std::vector<double> &PT, &QT;

    void x() {
        for (int j = 1; j < M2; ++j)
            for (int i = 1; i < L2; ++i)
                TEMPS[i][j] = B[i][j] + AJM[i][j] * T[i][j - 1] + AJP[i][j] * T[i][j + 1];

        for (int j = 1; j < M2; ++j) {
            PT[0] = 0;
            QT[0] = T[0][j];
            for (int i = 1; i < L2; ++i)
                advance(i, AIM[i][j], AP[i][j], AIP[i][j], TEMPS[i][j], PT, QT);
            for (int i = L2 - 1; i >= 1; --i)
                T[i][j] = T[i + 1][j] * PT[i] + QT[i];
        }
    }

    void y() {
        for (int j = 1; j < M2; ++j)
            for (int i = 1; i < L2; ++i)
                TEMPS[i][j] = B[i][j] + AIM[i][j] * T[i - 1][j] + AIP[i][j] * T[i + 1][j];

        for (int i = 1; i < L2; ++i) {
            PT[0] = 0;
            QT[0] = T[i][0];
            for (int j = 1; j < M2; ++j)
                advance(j, AJM[i][j], AP[i][j], AJP[i][j], TEMPS[i][j], PT, QT);
            for (int j = M2 - 1; j >= 1; --j)
                T[i][j] = T[i][j + 1] * PT[j] + QT[j];
        }
    }
};
} // namespace power
