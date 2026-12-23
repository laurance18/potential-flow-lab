#include "core3d/surface_solver.hpp"

#include "core/linear_solve.hpp"
#include "core/parallel.hpp"

#include <algorithm>
#include <utility>

namespace pfl::flow3d {
namespace {

constexpr std::size_t k_grain = 4; // control points per range of the parallel loops

struct ControlPoint {
    Vec3 position;
    Vec3 normal;
};

// The two blocks of the equations of some control points, row by row, and their right-hand sides.
struct Equations {
    std::vector<double> byWings;
    std::vector<double> byBodies;
    std::vector<double> rhs;
};

std::vector<double> minus(std::vector<double> a, const std::vector<double>& b) {
    for (std::size_t i = 0; i < a.size(); ++i) a[i] -= b[i];
    return a;
}

} // namespace

void solveSurfaces(std::vector<VortexLattice>& lattices, std::size_t wings, std::vector<SourcePanels>& surfaces, std::size_t bodies,
                   const std::function<Vec3(Vec3)>& others) {
    // Where the unknowns of each wing and body start.
    std::vector<std::size_t> firstRing(wings + 1, 0);
    std::vector<std::size_t> firstPanel(bodies + 1, 0);
    std::vector<ControlPoint> onWings;
    std::vector<ControlPoint> onBodies;
    for (std::size_t w = 0; w < wings; ++w) {
        const VortexLattice& l = lattices[w];
        for (std::size_t k = 0; k < l.controlPoints.size(); ++k) onWings.push_back({l.controlPoints[k], l.normals[k]});
        firstRing[w + 1] = onWings.size();
    }
    for (std::size_t b = 0; b < bodies; ++b) {
        for (const SourcePanel& panel : surfaces[b].panels) onBodies.push_back({panel.centre, panel.normal});
        firstPanel[b + 1] = onBodies.size();
    }
    const std::size_t rings = onWings.size();
    const std::size_t panels = onBodies.size();

    const auto equations = [&](const std::vector<ControlPoint>& points) {
        Equations e{.byWings = std::vector<double>(points.size() * rings, 0.0),
                    .byBodies = std::vector<double>(points.size() * panels, 0.0),
                    .rhs = std::vector<double>(points.size(), 0.0)};
        parallelFor(points.size(), k_grain, [&](std::size_t begin, std::size_t end) {
            for (std::size_t i = begin; i < end; ++i) {
                const auto& [p, n] = points[i];
                double* ringRow = e.byWings.data() + i * rings;
                double* panelRow = e.byBodies.data() + i * panels;
                for (const VortexLattice& l : lattices) addInfluence(l, p, n, ringRow + firstRing[l.wing]);
                for (const SourcePanels& s : surfaces) {
                    for (std::size_t j = 0; j < s.panels.size(); ++j) panelRow[firstPanel[s.body] + s.unknown(j)] += dot(s.panels[j].velocity(p), n);
                }
                e.rhs[i] = -dot(others(p), n);
            }
        });
        return e;
    };

    std::vector<double> circulations;
    std::vector<double> strengths;
    std::vector<double> forLoads;
    if (panels == 0) {
        Equations wing = equations(onWings);
        circulations = solveDense(std::move(wing.byWings), std::move(wing.rhs), 1);
    } else {
        Equations body = equations(onBodies);
        std::vector<double> alone;   // W^-1 g: the wings without the bodies ...
        std::vector<double> perBody; // ... and W^-1 B: what each source changes in them
        if (rings > 0) {
            Equations wing = equations(onWings);
            const std::size_t m = panels + 1;
            std::vector<double> right(rings * m);
            for (std::size_t i = 0; i < rings; ++i) {
                right[i * m] = wing.rhs[i];
                std::copy_n(wing.byBodies.begin() + static_cast<std::ptrdiff_t>(i * panels), panels, right.begin() + static_cast<std::ptrdiff_t>(i * m + 1));
            }
            const std::vector<double> x = solveDense(std::move(wing.byWings), std::move(right), m);
            alone.resize(rings);
            perBody.resize(rings * panels);
            for (std::size_t i = 0; i < rings; ++i) {
                alone[i] = x[i * m];
                std::copy_n(x.begin() + static_cast<std::ptrdiff_t>(i * m + 1), panels, perBody.begin() + static_cast<std::ptrdiff_t>(i * panels));
            }
            body.rhs = minus(std::move(body.rhs), multiply(body.byWings, alone));
        }
        // `extra` is added to the diagonal of D.
        const auto solve = [&](const std::vector<double>& extra) {
            const auto product = [&](const std::vector<double>& x) {
                std::vector<double> y = multiply(body.byBodies, x);
                for (std::size_t i = 0; i < panels; ++i) y[i] += extra[i] * x[i];
                return rings > 0 ? minus(std::move(y), multiply(body.byWings, multiply(perBody, x))) : y;
            };
            std::vector<double> x = solveIteratively(product, body.rhs);
            if (!x.empty()) return x;
            // Where bodies overlap, say.
            std::vector<double> matrix = body.byBodies;
            for (std::size_t i = 0; i < panels; ++i) matrix[i * panels + i] += extra[i];
            parallelFor(panels, k_grain, [&](std::size_t begin, std::size_t end) {
                for (std::size_t i = begin; i < end; ++i) {
                    for (std::size_t r = 0; r < rings; ++r) {
                        const double c = body.byWings[i * rings + r];
                        for (std::size_t j = 0; j < panels; ++j) matrix[i * panels + j] -= c * perBody[r * panels + j];
                    }
                }
            });
            return solveDense(std::move(matrix), body.rhs, 1);
        };
        strengths = solve(std::vector<double>(panels, 0.0));

        // All that a panel gives off must come out of the body, half of it from the panel itself. By the velocities at
        // the control points it is a little less, or more, and the panel's push on itself makes up for that.
        std::vector<double> lost(panels);
        for (std::size_t b = 0; b < bodies; ++b) {
            const std::vector<SourcePanel>& own = surfaces[b].panels;
            const std::size_t first = firstPanel[b];
            for (std::size_t j = 0; j < own.size(); ++j) {
                double out = 0.0;
                for (std::size_t i = 0; i < own.size(); ++i) out += own[i].area * body.byBodies[(first + i) * panels + first + j];
                lost[first + j] = 1.0 - out / own[j].area;
            }
        }
        forLoads = solve(lost);
        if (rings > 0) circulations = minus(std::move(alone), multiply(perBody, strengths));
    }

    for (VortexLattice& l : lattices) {
        const auto from = circulations.begin() + static_cast<std::ptrdiff_t>(firstRing[l.wing]);
        setStrengths(l, std::vector<double>(from, from + static_cast<std::ptrdiff_t>(l.rows * l.columns)));
    }
    for (SourcePanels& s : surfaces) {
        for (std::size_t j = 0; j < s.panels.size(); ++j) {
            s.strengths[j] = strengths[firstPanel[s.body] + s.unknown(j)];
            s.loadStrengths[j] = forLoads[firstPanel[s.body] + s.unknown(j)];
        }
        s.groups = groupPanels(s);
    }
}

} // namespace pfl::flow3d
