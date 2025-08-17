#include "grid.hpp"
#include <cmath>
#include <algorithm>
#include <set>

namespace uaccr {

std::vector<double> grid_fixed(double ini_gf, double end_gf, int num_gf, 
                               const std::string& method_gf, double rev_gf) {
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
    std::vector<double> grid_gf;
    
    if (method_gf == "line") {
        // Linear spacing
        if (num_gf == 1) {
            grid_gf.push_back(ini_gf);
        } else {
            for (int i = 0; i < num_gf; ++i) {
                double val = ini_gf + (end_gf - ini_gf) * i / (num_gf - 1);
                grid_gf.push_back(val);
            }
        }
    } else if (method_gf == "dual_log") {
        // Dual logarithmic spacing
        std::set<double> grid_set;  // Use set to avoid duplicates
        
        // First half: from ini_gf to end_gf
        int half_num = num_gf / 2;
        for (int i = 0; i < half_num; ++i) {
            double log_val = std::log10(ini_gf) + (std::log10(end_gf) - std::log10(ini_gf)) * i / half_num;
            grid_set.insert(std::pow(10.0, log_val));
        }
        
        // Second half: from rev_gf to end_gf (reversed)
        for (int i = 0; i < half_num; ++i) {
            double log_val = std::log10(rev_gf) + (std::log10(end_gf) - std::log10(rev_gf)) * i / half_num;
            double order_gf = std::pow(10.0, log_val);
            grid_set.insert(end_gf - order_gf);
        }
        
        // Convert set to vector
        grid_gf.assign(grid_set.begin(), grid_set.end());
    } else {
        // Default: logarithmic spacing
        if (num_gf == 1) {
            grid_gf.push_back(ini_gf);
        } else {
            for (int i = 0; i < num_gf; ++i) {
                double log_val = std::log10(ini_gf) + (std::log10(end_gf) - std::log10(ini_gf)) * i / (num_gf - 1);
                grid_gf.push_back(std::pow(10.0, log_val));
            }
        }
    }
    
    return grid_gf;
}

}  // namespace uaccr
