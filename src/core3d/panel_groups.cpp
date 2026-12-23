#include "core3d/panel_groups.hpp"

#include "core3d/panel_method.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace pfl::flow3d {
namespace {

constexpr double k_fourPi = 4.0 * std::numbers::pi;
constexpr double k_groupError = 1e-5; // of the velocity of one group, relative to the typical strength
constexpr double k_closest = 1.6;     // radii: never nearer than this, where the series barely converges

using Moments = std::array<double, 6>; // xx, yy, zz, xy, xz, yz

void addOuter(Moments& m, Vec3 v, double weight) {
    m[0] += weight * v.x * v.x;
    m[1] += weight * v.y * v.y;
    m[2] += weight * v.z * v.z;
    m[3] += weight * v.x * v.y;
    m[4] += weight * v.x * v.z;
    m[5] += weight * v.y * v.z;
}

// int s s dA over a panel, s from its centre: of a triangle with corners a, b, c it is
// A / 12 (a a + b b + c c + (a + b + c)(a + b + c)).
Moments secondMoments(const SourcePanel& panel) {
    Moments m{};
    const std::array<Vec3, 4>& c = panel.corners;
    for (const std::size_t k : {std::size_t{1}, std::size_t{2}}) {
        const Vec3 p = c[0] - panel.centre;
        const Vec3 q = c[k] - panel.centre;
        const Vec3 r = c[k + 1] - panel.centre;
        const double weight = 0.5 * dot(cross(q - p, r - p), panel.normal) / 12.0;
        for (const Vec3 v : {p, q, r, p + q + r}) addOuter(m, v, weight);
    }
    return m;
}

class Builder {
public:
    explicit Builder(const SourcePanels& body) : m_body(body) {
        double sum = 0.0;
        for (std::size_t j = 0; j < body.panels.size(); ++j) {
            m_second.push_back(secondMoments(body.panels[j]));
            sum += body.strengths[j] * body.strengths[j] * body.panels[j].area;
        }
        m_typical = std::sqrt(sum / std::max(body.area(), 1e-300));
        m_groups.reserve(2 * body.panels.size());
    }

    std::vector<PanelGroup> build() {
        if (!m_body.panels.empty()) add(0, m_body.grid.rows, 0, m_body.grid.columns);
        return std::move(m_groups);
    }

private:
    // The panels are named as in the body itself, whatever mirrors there are in between.
    std::size_t panel(std::size_t row, std::size_t column) const { return m_body.unknown(m_body.grid.panel(row, column)); }
    Vec3 at(std::size_t row, std::size_t column) const { return m_body.panels[panel(row, column)].centre; }

    void add(std::size_t row0, std::size_t row1, std::size_t column0, std::size_t column1) {
        const std::size_t index = m_groups.size();
        m_groups.emplace_back();
        PanelGroup g;
        double area = 0.0;
        for (std::size_t i = row0; i < row1; ++i) {
            for (std::size_t j = column0; j < column1; ++j) {
                const SourcePanel& p = m_body.panels[panel(i, j)];
                g.centre += p.centre * p.area;
                area += p.area;
            }
        }
        if (area > 0.0) g.centre = g.centre / area;
        Moments second{};
        double third = 0.0;
        double radius = 0.0;
        for (std::size_t i = row0; i < row1; ++i) {
            for (std::size_t j = column0; j < column1; ++j) {
                const std::size_t k = panel(i, j);
                const SourcePanel& p = m_body.panels[k];
                const double sigma = m_body.strengths[k];
                const Vec3 s = p.centre - g.centre;
                g.charge += sigma * p.area;
                g.dipole += s * (sigma * p.area);
                for (std::size_t m = 0; m < 6; ++m) second[m] += sigma * m_second[k][m];
                addOuter(second, s, sigma * p.area);
                third += std::abs(sigma) * p.area * std::pow(lengthSquared(s) + (m_second[k][0] + m_second[k][1] + m_second[k][2]) / std::max(p.area, 1e-300), 1.5);
                for (const Vec3 c : p.corners) radius = std::max(radius, length(c - g.centre));
            }
        }
        const double trace = second[0] + second[1] + second[2];
        for (std::size_t m = 0; m < 6; ++m) g.quadrupole[m] = 3.0 * second[m] - (m < 3 ? trace : 0.0);
        const double far = m_typical > 0.0 ? std::pow(third / (std::numbers::pi * k_groupError * m_typical), 0.2) : 0.0;
        g.near2 = std::pow(std::max(far, k_closest * radius), 2.0);

        const std::size_t rows = row1 - row0;
        const std::size_t columns = column1 - column0;
        if (rows == 1 && columns == 1) {
            g.panel = static_cast<std::uint32_t>(panel(row0, column0));
        } else {
            double down = 0.0;
            double round = 0.0;
            for (std::size_t i = row0; i + 1 < row1; ++i) down += length(at(i + 1, (column0 + column1) / 2) - at(i, (column0 + column1) / 2));
            for (std::size_t j = column0; j + 1 < column1; ++j) round += length(at((row0 + row1) / 2, j + 1) - at((row0 + row1) / 2, j));
            if (columns == 1 || (rows > 1 && down >= round)) {
                const std::size_t middle = row0 + rows / 2;
                add(row0, middle, column0, column1);
                add(middle, row1, column0, column1);
            } else {
                const std::size_t middle = column0 + columns / 2;
                add(row0, row1, column0, middle);
                add(row0, row1, middle, column1);
            }
        }
        g.next = static_cast<std::uint32_t>(m_groups.size());
        m_groups[index] = g;
    }

    const SourcePanels& m_body;
    std::vector<Moments> m_second;
    double m_typical = 0.0;
    std::vector<PanelGroup> m_groups;
};

Vec3 times(const Moments& q, Vec3 r) {
    return {q[0] * r.x + q[3] * r.y + q[4] * r.z, q[3] * r.x + q[1] * r.y + q[5] * r.z, q[4] * r.x + q[5] * r.y + q[2] * r.z};
}

} // namespace

std::vector<PanelGroup> groupPanels(const SourcePanels& body) { return Builder(body).build(); }

Vec3 velocity(const PanelGroup& g, Vec3 r) {
    const double i2 = 1.0 / lengthSquared(r);
    const double i3 = i2 * std::sqrt(i2) / k_fourPi;
    const Vec3 qr = times(g.quadrupole, r);
    const double along = g.charge + i2 * (3.0 * dot(g.dipole, r) + 2.5 * i2 * dot(r, qr));
    return r * (i3 * along) - (g.dipole + qr * i2) * i3;
}

double potential(const PanelGroup& g, Vec3 r) {
    const double i2 = 1.0 / lengthSquared(r);
    return -std::sqrt(i2) / k_fourPi * (g.charge + i2 * (dot(g.dipole, r) + 0.5 * i2 * dot(r, times(g.quadrupole, r))));
}

Gradient velocityGradient(const PanelGroup& g, Vec3 r) {
    const double i2 = 1.0 / lengthSquared(r);
    const double i3 = i2 * std::sqrt(i2) / k_fourPi;
    const double i5 = i3 * i2;
    const Vec3 qr = times(g.quadrupole, r);
    const double dr = dot(g.dipole, r);
    const double rqr = dot(r, qr) * i2;
    // V = along r / (4 pi r^3) - (D + Q r / r^2) / (4 pi r^3), differentiated: a multiple of I, one of r r, and
    // u r + r u with u from D and Q r.
    const double diagonal = i3 * g.charge + i5 * (3.0 * dr + 2.5 * rqr);
    const double outer = -i5 * (3.0 * g.charge + i2 * (15.0 * dr + 17.5 * rqr));
    const Vec3 u = (g.dipole * 3.0 + qr * (5.0 * i2)) * i5;
    const std::array<double, 6>& q = g.quadrupole;
    return {diagonal + outer * r.x * r.x + 2.0 * u.x * r.x - q[0] * i5,
            diagonal + outer * r.y * r.y + 2.0 * u.y * r.y - q[1] * i5,
            diagonal + outer * r.z * r.z + 2.0 * u.z * r.z - q[2] * i5,
            outer * r.x * r.y + u.x * r.y + u.y * r.x - q[3] * i5,
            outer * r.x * r.z + u.x * r.z + u.z * r.x - q[4] * i5,
            outer * r.y * r.z + u.y * r.z + u.z * r.y - q[5] * i5};
}

} // namespace pfl::flow3d
