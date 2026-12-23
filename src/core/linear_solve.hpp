// linear_solve.hpp: dense linear systems, for the panel methods (2D) and the vortex lattice (3D).
#pragma once

#include <cstddef>
#include <vector>

namespace pfl {

// Solves the dense system a x = b (row-major n x n) for `m` right-hand sides at once (b row-major
// n x m) by Gaussian elimination with partial pivoting. Returns x, n x m. An unknown whose pivot is
// exactly 0 (a singular system, as overlapping bodies give) is left at 0.
//
// Large systems are eliminated on every core. Each row is worked out on its own, so the result does not
// depend on the number of threads.
std::vector<double> solveDense(std::vector<double> a, std::vector<double> b, std::size_t m);

} // namespace pfl
