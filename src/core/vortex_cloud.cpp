#include "core/vortex_cloud.hpp"

#include "core/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <utility>

namespace pfl {
namespace {

using std::numbers::pi;

constexpr std::size_t k_leafSize = 16;
constexpr double k_farRatio = 2.0; // a group is a series beyond this many of its radii
constexpr double k_coincident = 1e-9;
constexpr double k_maxExponent = 300.0; // of |E|, so that |E|^2 does not overflow

// Plain complex arithmetic: std::complex checks every product for infinities.
Complex times(Complex a, Complex b) {
    return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()};
}

Complex inverse(Complex a) {
    const double n = std::norm(a);
    return {a.real() / n, -a.imag() / n};
}

// (1 - (1 - s)^3) / r^2 with s = r^2 / core^2 < 1.
double smoothed(double s, double core2) { return (3.0 - s * (3.0 - s)) / core2; }

// coth w - 1 / w, smooth at 0.
Complex cothRemainder(Complex w) {
    if (std::norm(w) < 1e-3) {
        const Complex w2 = times(w, w);
        return times(w, 1.0 / 3.0 - w2 * (1.0 / 45.0 - w2 * (2.0 / 945.0 - w2 / 4725.0)));
    }
    return 1.0 / std::tanh(w) - inverse(w);
}

Complex timesIOver2Pi(Complex w) { return {-w.imag() / (2.0 * pi), w.real() / (2.0 * pi)}; }

} // namespace

VortexCloud::VortexCloud(std::vector<CloudVortex> vortices, ImageGroup images)
    : m_vortices(std::move(vortices)), m_images(std::move(images)) {
    if (m_vortices.empty()) return;
    if (m_images.period) {
        m_k = times({0.0, pi}, inverse(toComplex(*m_images.period)));
        for (const CloudVortex& v : m_vortices) m_origin += v.position / static_cast<double>(m_vortices.size());
    }
    std::vector<std::size_t> order(m_vortices.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    m_nodes.reserve(4 * m_vortices.size() / k_leafSize + 4);
    m_sorted.resize(m_vortices.size());
    m_poles.resize(m_vortices.size());
    build(0, order.size(), order);
}

Complex VortexCloud::plane(Vec2 p) const {
    if (!m_images.period) return toComplex(p);
    const Complex e = times(2.0 * m_k, toComplex(p - m_origin));
    return std::polar(std::exp(std::clamp(e.real(), -k_maxExponent, k_maxExponent)), e.imag());
}

Vec2 VortexCloud::nearest(Vec2 d) const {
    if (!m_images.period) return d;
    const Vec2 period = *m_images.period;
    return d - period * std::round(dot(d, period) / lengthSquared(period));
}

void VortexCloud::build(std::size_t begin, std::size_t end, std::vector<std::size_t>& order) {
    const std::size_t index = m_nodes.size();
    m_nodes.push_back({.begin = begin, .end = end});
    const auto first = order.begin() + static_cast<std::ptrdiff_t>(begin);
    const auto last = order.begin() + static_cast<std::ptrdiff_t>(end);
    if (end - begin > k_leafSize) {
        Rect box{m_vortices[*first].position, m_vortices[*first].position};
        for (auto i = first; i != last; ++i) {
            const Vec2 p = m_vortices[*i].position;
            box.min = {std::min(box.min.x, p.x), std::min(box.min.y, p.y)};
            box.max = {std::max(box.max.x, p.x), std::max(box.max.y, p.y)};
        }
        const auto middle = first + (last - first) / 2;
        const double Vec2::*axis = box.size().x > box.size().y ? &Vec2::x : &Vec2::y;
        std::nth_element(first, middle, last, [&](std::size_t a, std::size_t b) {
            const double x = m_vortices[a].position.*axis;
            const double y = m_vortices[b].position.*axis;
            return x < y || (x == y && a < b);
        });
        build(begin, begin + (end - begin) / 2, order);
        const std::size_t right = m_nodes.size();
        build(begin + (end - begin) / 2, end, order);
        m_nodes[index].right = right;
    } else {
        for (std::size_t i = begin; i < end; ++i) {
            m_sorted[i] = m_vortices[order[i]];
            m_poles[i] = plane(m_sorted[i].position);
        }
    }

    Node& node = m_nodes[index];
    const double n = static_cast<double>(end - begin);
    for (std::size_t i = begin; i < end; ++i) node.centre += m_poles[i] / n;
    for (std::size_t i = begin; i < end; ++i) {
        node.radius = std::max(node.radius, std::abs(m_poles[i] - node.centre));
        node.core = std::max(node.core, m_sorted[i].core);
        node.circulation += m_sorted[i].circulation;
    }
    const double scale = node.radius > 0.0 ? 1.0 / node.radius : 0.0;
    for (std::size_t i = begin; i < end; ++i) {
        const Complex d = (m_poles[i] - node.centre) * scale;
        Complex term = m_images.period ? m_sorted[i].circulation * m_poles[i] : Complex{m_sorted[i].circulation, 0.0};
        for (Complex& moment : node.moments) {
            moment += term;
            term = times(term, d);
        }
    }
}

double VortexCloud::reach(const Node& node, double core) const {
    const double widest = std::max(node.core, core);
    if (!m_images.period) return node.radius + widest;
    // |E / E0 - 1| <= exp(2 |k| a) - 1 within a of the vortex at E0.
    return node.radius + (std::abs(node.centre) + node.radius) * std::expm1(2.0 * std::abs(m_k) * widest);
}

Complex VortexCloud::ownVelocity(Vec2 p, double core) const {
    if (m_nodes.empty()) return {};
    const bool channel = m_images.period.has_value();
    const Complex at = plane(p);
    const double target2 = core * core;
    Complex direct{}; // sum Gamma / zeta over the vortices taken one by one
    Complex poles{};  // sum of the poles' strengths / (z - pole) over the groups, and in a channel over the rest
    double constant = 0.0; // circulation of the terms in `poles`, in a channel
    std::array<std::size_t, 64> stack;
    std::size_t depth = 0;
    stack[depth++] = 0;
    while (depth > 0) {
        const std::size_t index = stack[--depth];
        const Node& node = m_nodes[index];
        const Complex d = at - node.centre;
        const double d2 = std::norm(d);
        const double far = std::max(k_farRatio * node.radius, reach(node, core));
        if (d2 > far * far) {
            // The terms fall as (radius / distance)^k: as many as it takes for about 1e-6.
            const double ratio2 = node.radius * node.radius / d2;
            const int terms = ratio2 < 1.0 / 64.0 ? 7 : ratio2 < 1.0 / 16.0 ? 11 : k_order;
            const Complex inv = inverse(d);
            const Complex u = inv * node.radius;
            Complex sum = node.moments[static_cast<std::size_t>(terms - 1)];
            for (int k = terms - 2; k >= 0; --k) sum = times(sum, u) + node.moments[static_cast<std::size_t>(k)];
            poles += times(sum, inv);
            constant += node.circulation;
            continue;
        }
        if (node.right != 0) {
            stack[depth++] = node.right;
            stack[depth++] = index + 1;
            continue;
        }
        for (std::size_t i = node.begin; i < node.end; ++i) {
            const CloudVortex& v = m_sorted[i];
            const Vec2 r = nearest(p - v.position);
            const double r2 = lengthSquared(r);
            const double core2 = std::max(v.core * v.core, target2);
            if (channel && r2 >= core2 && r2 > k_coincident * k_coincident) {
                poles += times(v.circulation * m_poles[i], inverse(at - m_poles[i]));
                constant += v.circulation;
                continue;
            }
            double g = 0.0;
            if (r2 < core2) g = smoothed(r2 / core2, core2);
            else if (r2 > k_coincident * k_coincident) g = 1.0 / r2;
            direct += Complex{r.x, -r.y} * (v.circulation * g);
            if (channel) direct += times(m_k, cothRemainder(times(m_k, toComplex(r)))) * v.circulation;
        }
    }
    if (channel) return timesIOver2Pi(direct + m_k * constant + 2.0 * times(m_k, poles));
    return timesIOver2Pi(direct + poles);
}

Complex VortexCloud::complexVelocity(Vec2 p, double core) const {
    Complex w = ownVelocity(p, core);
    for (const Isometry& image : m_images.images) w += image.carryW(ownVelocity(image.inverse(p), core));
    return w;
}

Complex VortexCloud::complexPotential(Vec2 p) const {
    const auto own = [this](Vec2 q) {
        Complex f{};
        for (const CloudVortex& v : m_vortices) {
            Vec2 r = nearest(q - v.position);
            // At the very centre: the limit, from next to it.
            if (v.core > 0.0 && length(r) < 1e-9 * v.core) r = {1e-9 * v.core, 0.0};
            if (r == Vec2{}) continue;
            const Vortex vortex{.circulation = v.circulation};
            f += m_images.period ? pfl::complexPotential(PeriodicRow{.element = vortex, .period = *m_images.period}, r)
                                 : pfl::complexPotential(FlowElement{vortex}, r);
            const double s = lengthSquared(r) / (v.core * v.core);
            if (s < 1.0) {
                // psi of the core, joined on at r = a, in place of (Gamma / 2 pi) ln r.
                const double psi = 0.5 * s * (3.0 - s * (1.5 - s / 3.0)) - 11.0 / 12.0 - 0.5 * std::log(s);
                f += Complex{0.0, v.circulation / (2.0 * pi) * psi};
            }
        }
        return f;
    };
    Complex f = own(p);
    for (const Isometry& image : m_images.images) {
        const Complex g = own(image.inverse(p));
        f += image.mirrored ? std::conj(g) : g;
    }
    if (rotational(p)) f = {std::numeric_limits<double>::quiet_NaN(), f.imag()};
    return f;
}

bool VortexCloud::ownRotational(Vec2 p) const {
    if (m_nodes.empty()) return false;
    const Complex at = plane(p);
    std::array<std::size_t, 64> stack;
    std::size_t depth = 0;
    stack[depth++] = 0;
    while (depth > 0) {
        const std::size_t index = stack[--depth];
        const Node& node = m_nodes[index];
        if (std::abs(at - node.centre) > reach(node, 0.0)) continue;
        if (node.right != 0) {
            stack[depth++] = node.right;
            stack[depth++] = index + 1;
            continue;
        }
        for (std::size_t i = node.begin; i < node.end; ++i) {
            const CloudVortex& v = m_sorted[i];
            if (lengthSquared(nearest(p - v.position)) < v.core * v.core) return true;
        }
    }
    return false;
}

bool VortexCloud::rotational(Vec2 p) const {
    return ownRotational(p) || std::ranges::any_of(m_images.images, [&](const Isometry& image) {
               return ownRotational(image.inverse(p));
           });
}

CloudGrid::CloudGrid(const VortexCloud& cloud, const Rect& bounds) : m_bounds(bounds) {
    // Cells of a third of the smallest core follow the vorticity, if the view is not too large for that.
    constexpr double maxCells = 192.0; // across the longer side
    const Vec2 size = bounds.size();
    double cell = std::max(size.x, size.y) / 48.0;
    for (const CloudVortex& v : cloud.vortices()) {
        if (v.core > 0.0) cell = std::min(cell, v.core / 3.0);
    }
    cell = std::max(cell, std::max(size.x, size.y) / maxCells);
    const int across = std::max(1, static_cast<int>(std::ceil(size.x / cell)));
    const int up = std::max(1, static_cast<int>(std::ceil(size.y / cell)));
    m_cell = {size.x / across, size.y / up};
    m_columns = across + 3;
    m_rows = up + 3;
    m_values.resize(static_cast<std::size_t>(m_columns) * static_cast<std::size_t>(m_rows));
    parallelFor(static_cast<std::size_t>(m_rows), 4, [&](std::size_t begin, std::size_t end) {
        for (std::size_t j = begin; j < end; ++j) {
            for (int i = 0; i < m_columns; ++i) {
                m_values[j * static_cast<std::size_t>(m_columns) + static_cast<std::size_t>(i)] =
                    cloud.velocity(bounds.min + Vec2{(i - 1) * m_cell.x, (static_cast<double>(j) - 1.0) * m_cell.y});
            }
        }
    });
}

Vec2 CloudGrid::velocity(Vec2 p) const {
    const double x = (p.x - m_bounds.min.x) / m_cell.x;
    const double y = (p.y - m_bounds.min.y) / m_cell.y;
    const int i = std::clamp(static_cast<int>(x), 0, m_columns - 4);
    const int j = std::clamp(static_cast<int>(y), 0, m_rows - 4);
    const auto weights = [](double t) {
        return std::array<double, 4>{0.5 * t * (t * (2.0 - t) - 1.0), 0.5 * (t * t * (3.0 * t - 5.0) + 2.0),
                                     0.5 * t * (t * (4.0 - 3.0 * t) + 1.0), 0.5 * t * t * (t - 1.0)};
    };
    const std::array<double, 4> wx = weights(x - i);
    const std::array<double, 4> wy = weights(y - j);
    Vec2 v;
    for (int b = 0; b < 4; ++b) {
        const Vec2* row = &m_values[static_cast<std::size_t>(j + b) * static_cast<std::size_t>(m_columns) + static_cast<std::size_t>(i)];
        v += (row[0] * wx[0] + row[1] * wx[1] + row[2] * wx[2] + row[3] * wx[3]) * wy[static_cast<std::size_t>(b)];
    }
    return v;
}

} // namespace pfl
