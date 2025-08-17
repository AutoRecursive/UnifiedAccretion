#ifndef GRID_HPP
#define GRID_HPP

#include <vector>
#include <string>

namespace uaccr {

/**
 * Produce the 1D grids
 * 
 * Args:
 *     ini_gf: The minimum value of the grids
 *     end_gf: The maximum value of the grids
 *     num_gf: The number of grids
 *     method_gf: The distribution of grids, 'line', 'log' or 'dual_log'
 *     rev_gf: The logarithmic closest distant to the maximum value for 'dual_log' grids
 * 
 * Return:
 *     grid_gf: A vector recording the 1D grids
 */
std::vector<double> grid_fixed(double ini_gf, double end_gf, int num_gf, 
                               const std::string& method_gf, double rev_gf = 1e-15);

}  // namespace uaccr

#endif  // GRID_HPP
