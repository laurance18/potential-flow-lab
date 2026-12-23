// linear_solve.hpp: dense linear systems, for the panel methods (2D and 3D) and the vortex lattice (3D).
#pragma once

#include <cstddef>
#include <functional>
#include <vector>

namespace pfl {

// Solves the dense system a x = b (row-major n x n) for `m` right-hand sides at once (b row-major
// n x m) by Gaussian elimination with partial pivoting. Returns x, n x m. An unknown whose pivot is
// exactly 0 (a singular system, as overlapping bodies give) is left at 0.
//
// Large systems are eliminated on every core. Each row is worked out on its own, so the result does not
// depend on the number of threads.
std::vector<double> solveDense(std::vector<double> a, std::vector<double> b, std::size_t m);

// The solution x of one system by GMRES, from products a x alone, which `product` works out. A few are enough where
// the diagonal of `a` outweighs the rest, as in the 3D panel method. Empty if the residual is not down to about
// 1e-13 of b after 80 of them.
std::vector<double> solveIteratively(const std::function<std::vector<double>(const std::vector<double>&)>& product, const std::vector<double>& b);

// a x for a matrix `a` with as many columns as x has numbers.
std::vector<double> multiply(const std::vector<double>& a, const std::vector<double>& x);

} // namespace pfl
