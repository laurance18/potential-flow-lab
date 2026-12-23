#include "core/linear_solve.hpp"

#include "core/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace pfl {
namespace {

constexpr std::size_t k_grainWork = 60'000; // multiplications that are worth handing to another thread

} // namespace

std::vector<double> solveDense(std::vector<double> a, std::vector<double> b, std::size_t m) {
    const std::size_t n = m > 0 ? b.size() / m : 0;
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t pivot = col;
        for (std::size_t row = col + 1; row < n; ++row) {
            if (std::abs(a[row * n + col]) > std::abs(a[pivot * n + col])) pivot = row;
        }
        if (pivot != col) {
            for (std::size_t k = 0; k < n; ++k) std::swap(a[col * n + k], a[pivot * n + k]);
            for (std::size_t r = 0; r < m; ++r) std::swap(b[col * m + r], b[pivot * m + r]);
        }
        const double diagonal = a[col * n + col];
        if (diagonal == 0.0) continue; // singular: leave that unknown at 0
        parallelFor(n - col - 1, k_grainWork / (n - col) + 1, [&](std::size_t begin, std::size_t end) {
            for (std::size_t row = col + 1 + begin; row < col + 1 + end; ++row) {
                const double f = a[row * n + col] / diagonal;
                if (f == 0.0) continue;
                for (std::size_t k = col; k < n; ++k) a[row * n + k] -= f * a[col * n + k];
                for (std::size_t r = 0; r < m; ++r) b[row * m + r] -= f * b[col * m + r];
            }
        });
    }
    std::vector<double> x(n * m, 0.0);
    for (std::size_t i = n; i-- > 0;) {
        const double diagonal = a[i * n + i];
        for (std::size_t r = 0; r < m; ++r) {
            double sum = b[i * m + r];
            for (std::size_t k = i + 1; k < n; ++k) sum -= a[i * n + k] * x[k * m + r];
            x[i * m + r] = diagonal != 0.0 ? sum / diagonal : 0.0;
        }
    }
    return x;
}

} // namespace pfl
