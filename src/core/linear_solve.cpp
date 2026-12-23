#include "core/linear_solve.hpp"

#include "core/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace pfl {
namespace {

constexpr std::size_t k_grainWork = 60'000; // multiplications that are worth handing to another thread
constexpr std::size_t k_mostIterations = 80;
constexpr double k_residual = 1e-13; // relative to the right-hand side

double dotProduct(const std::vector<double>& a, const std::vector<double>& b) {
    double sum = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) sum += a[i] * b[i];
    return sum;
}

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

std::vector<double> multiply(const std::vector<double>& a, const std::vector<double>& x) {
    const std::size_t n = x.size();
    std::vector<double> y(n > 0 ? a.size() / n : 0);
    parallelFor(y.size(), k_grainWork / std::max<std::size_t>(n, 1) + 1, [&](std::size_t begin, std::size_t end) {
        for (std::size_t row = begin; row < end; ++row) {
            double sum = 0.0;
            for (std::size_t j = 0; j < n; ++j) sum += a[row * n + j] * x[j];
            y[row] = sum;
        }
    });
    return y;
}

std::vector<double> solveIteratively(const std::function<std::vector<double>(const std::vector<double>&)>& product, const std::vector<double>& b) {
    const std::size_t n = b.size();
    const double size = std::sqrt(dotProduct(b, b));
    if (size == 0.0) return std::vector<double>(n, 0.0);
    if (!std::isfinite(size)) return {};
    std::vector<std::vector<double>> basis(1, b); // orthonormal, from b, a b, a a b, ...
    for (double& v : basis[0]) v /= size;
    std::vector<std::vector<double>> columns;        // of the triangular matrix that is left of a on that basis
    std::vector<std::pair<double, double>> turns;    // the rotations that made it triangular: cosine and sine
    std::vector<double> right = {size};
    while (std::abs(right.back()) > k_residual * size) {
        const std::size_t k = columns.size();
        if (k == k_mostIterations) return {};
        std::vector<double> next = product(basis[k]);
        std::vector<double> column;
        for (const std::vector<double>& v : basis) {
            const double part = dotProduct(next, v);
            for (std::size_t i = 0; i < n; ++i) next[i] -= part * v[i];
            column.push_back(part);
        }
        const double rest = std::sqrt(dotProduct(next, next));
        for (std::size_t i = 0; i < k; ++i) {
            const auto [c, s] = turns[i];
            const double upper = c * column[i] + s * column[i + 1];
            column[i + 1] = c * column[i + 1] - s * column[i];
            column[i] = upper;
        }
        const double diagonal = std::hypot(column[k], rest);
        if (!(diagonal > 0.0) || !std::isfinite(diagonal)) return {};
        turns.emplace_back(column[k] / diagonal, rest / diagonal);
        column[k] = diagonal;
        right.push_back(-turns[k].second * right[k]);
        right[k] *= turns[k].first;
        columns.push_back(std::move(column));
        if (rest > 0.0) {
            for (double& v : next) v /= rest;
        }
        basis.push_back(std::move(next));
    }
    std::vector<double> x(n, 0.0);
    for (std::size_t i = columns.size(); i-- > 0;) {
        const double y = right[i] / columns[i][i];
        for (std::size_t j = 0; j < i; ++j) right[j] -= y * columns[i][j];
        for (std::size_t j = 0; j < n; ++j) x[j] += y * basis[i][j];
    }
    return x;
}

} // namespace pfl
