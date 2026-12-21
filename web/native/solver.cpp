#include "solver.hpp"
#include "power_law.hpp"

namespace power {

// §3.1: both inflows are 2h. The zero-diffusion matrix is triangular in
// y-major order, so forward substitution solves it without outer iterations.
Diagnostics step(int n, double* field) {
    const double flux = 2. / n;
    const double weight = neighbor(0, flux) / (2 * flux);
    double residual = 0;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const int p = j * n + i;
            const double west = i ? field[p - 1] : 100;
            const double south = j ? field[p - n] : 0;
            field[p] = weight * (west + south);
            residual = std::max(residual, flux * std::abs(2 * field[p] - west - south));
        }
    return {residual, 1};
}

// §3.2: specialise coeff_of_conduct, neighbor_coeff and gamsor for the
// cell-centred web problem. No var.h state survives a request.
struct Transport {
    const int n;
    const double h, mass;
    Grid grid() const { return Grid(n + 2, std::vector<double>(n + 2)); }
    Grid T = grid(), tmp = grid(), B = grid(), AP = grid();
    Grid AIM = grid(), AIP = grid(), AJM = grid(), AJP = grid();
    Grid source = grid(), slope = grid();
    std::vector<double> PT, QT;

    Transport(int size, double dt)
        : n(size), h(1. / n), mass(h * h / dt), PT(n + 1), QT(n + 1) {
        for (int j = 1; j <= n; ++j)
            for (int i = 1; i <= n; ++i)
                assemble(i, j);
    }

    void assemble(int i, int j) {
        const double x = (i - .5) * h, y = (j - .5) * h;
        const double Fx = y * h, Fy = x * h;
        T[i][j] = x*x - y*y;
        const double west = neighbor(i == 1 ? 2 : 1, Fx);
        const double south = neighbor(j == 1 ? 2 : 1, Fy);
        AIM[i][j] = i == 1 ? 0 : west;
        AJM[i][j] = j == 1 ? 0 : south;
        AIP[i][j] = i == n ? 0 : neighbor(1, -Fx);
        AJP[i][j] = j == n ? 0 : neighbor(1, -Fy);
        // Net advective flux is zero. Dirichlet faces are half a cell away.
        AP[i][j] = mass + west + south + AIP[i][j] + AJP[i][j];
        source[i][j] = -h*h;
        if (i == 1) { source[i][j] -= west*y*y; slope[i][j] -= west; }
        if (j == 1) { source[i][j] += south*x*x; slope[i][j] -= south; }
        // Neumann: extrapolate the advected value to the face by h*q/2.
        if (i == n) source[i][j] += 2*h*(1 - Fx/2);
        if (j == n) source[i][j] -= 2*h*(1 - Fy/2);
    }

    void rhs(double time) {
        for (int j = 1; j <= n; ++j)
            for (int i = 1; i <= n; ++i)
                B[i][j] = mass*T[i][j] + source[i][j] + time*slope[i][j];
    }

    double residual() const {
        double norm = 0;
        for (int j = 1; j <= n; ++j)
            for (int i = 1; i <= n; ++i) {
                const double r = AP[i][j]*T[i][j] - B[i][j]
                    - AIM[i][j]*T[i-1][j] - AIP[i][j]*T[i+1][j]
                    - AJM[i][j]*T[i][j-1] - AJP[i][j]*T[i][j+1];
                if (!std::isfinite(r)) throw std::runtime_error("Non-finite PowerLaw residual");
                norm = std::max(norm, std::abs(r));
            }
        return norm;
    }

    Diagnostics solve() {
        Sweeps lines{n+1, n+1, T, tmp, B, AP, AIM, AIP, AJM, AJP, PT, QT};
        for (int k = 1; k <= 4096; ++k) {
            lines.x();
            lines.y();
            const double r = residual();
            if (r <= tolerance) return {r, k};
        }
        throw std::runtime_error("PowerLaw did not converge");
    }
};

Diagnostics transport(int n, double dt, int steps, double* frames) {
    Transport system(n, dt);
    Diagnostics worst;
    for (int k = 1; k <= steps; ++k) {
        system.rhs(k * dt);
        const auto stats = system.solve();
        worst.residual = std::max(worst.residual, stats.residual);
        worst.max_iterations = std::max(worst.max_iterations, stats.max_iterations);
        for (int j = 1; j <= n; ++j)
            for (int i = 1; i <= n; ++i)
                *frames++ = system.T[i][j];
    }
    return worst;
}
} // namespace power
