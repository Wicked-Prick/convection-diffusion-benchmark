// Check each half-sweep against its line equations, including boundaries.
// An asymmetric stencil distinguishes AJP from AIP and catches a swapped axis.
#include "power_law.hpp"
#include <cassert>
#include <iostream>

using power::Grid;

void check(int nx, int ny) {
    const auto grid = [&](double value) {
        return Grid(nx + 2, std::vector<double>(ny + 2, value));
    };
    auto u = grid(0), tmp = grid(0), rhs = grid(0), diag = grid(12);
    auto west = grid(1), east = grid(2), south = grid(3), north = grid(4);
    for (int i = 0; i <= nx + 1; ++i)
        for (int j = 0; j <= ny + 1; ++j) {
            u[i][j] = .3*i - .7*j;
            rhs[i][j] = i + .2*j;
        }
#ifdef _OPENMP
    const int workers = omp_get_max_threads();
#else
    const int workers = 1;
#endif
    std::vector<std::vector<double>> p(workers, std::vector<double>(std::max(nx, ny) + 1)), q = p;
    power::Sweeps lines{nx+1, ny+1, u, tmp, rhs, diag, west, east, south, north, p, q, workers};
    for (bool x : {true, false}) {
        const Grid previous = u;
        lines.run(x, !x);
        const auto& horizontal = x ? u : previous;
        const auto& vertical = x ? previous : u;
        for (int i = 1; i <= nx; ++i)
            for (int j = 1; j <= ny; ++j) {
                const double r = 12*u[i][j] - rhs[i][j]
                    - horizontal[i-1][j] - 2*horizontal[i+1][j]
                    - 3*vertical[i][j-1] - 4*vertical[i][j+1];
                assert(std::abs(r) < 1e-13);
            }
    }
    std::cout << nx << 'x' << ny << " X/Y OK\n";
}

int main() {
    check(1, 1);
    check(2, 3);
    check(4, 5);
}

