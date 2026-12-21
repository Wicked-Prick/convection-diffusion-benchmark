#pragma once

namespace power {
constexpr double tolerance = 1e-13;
struct Diagnostics {
    double residual = 0;
    int max_iterations = 0;
};

// Caller owns n*n doubles for the steady step, or steps*n*n for transport.
// The boundary and initial data are fixed by the selected benchmark.
Diagnostics step(int n, double* field);
Diagnostics transport(int n, double dt, int steps, double* frames);
}
