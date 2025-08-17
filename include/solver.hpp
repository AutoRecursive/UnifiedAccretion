#ifndef SOLVER_HPP
#define SOLVER_HPP

#include <vector>
#include <string>
#include <tuple>

namespace uaccr {

// Forward declaration
class UniAcc;

// Error and numerical accuracy
extern const double er_x;      // The numerical accuracy of characteristic frequency (1e-7 ~ 1e-12 for 16-bit float)
extern const double er_t;      // The numerical accuracy of ion temperature search (1e-12 for 16-bit float)
extern const double er_z;      // The numerical accuracy of radiation pressure ratio search (1e-12 for 16-bit float)
extern const double er_f;      // The numerical accuracy of energy balance in solution search (1e-2 ~ 1e-3 for 16-bit float)
extern const double er_l;      // The numerical accuracy of luminosity search in condensation model

extern const int cal_max_d;    // The maximum iterations of dichotomy (>=50 for 16-bit float)
extern const int cal_max_f;    // The maximum iterations of f search (>=50 for 16-bit float)
extern const int cal_max_l;    // The maximum iterations of fixed point

/**
 * Compute the characteristic frequency
 * 
 * Args:
 *     T_e_fn: Electron temperature
 *     alpha_nu_cof_fn: The part of absorption coefficient
 *     tau_es_fn: Scattering optical depth
 *     H_fn: The (half) height of accretion flow
 *     goal_fn: 'nu_ff', 'nu_0', 'nu_t', 'nu_coh'
 * 
 * Return:
 *     The characteristic frequency
 */
double find_nu(double T_e_fn, double alpha_nu_cof_fn, double tau_es_fn, double H_fn, const std::string& goal_fn);

/**
 * Compute the solution branches
 * 
 * Args:
 *     class_ff: The name of the instance for the class UniAcc
 * 
 * Return:
 *     Tuple containing solution data
 */
std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>,
           std::vector<double>, std::vector<double>, std::vector<std::vector<double>>,
           std::vector<std::vector<double>>, std::vector<int>>
find_f(UniAcc& class_ff);

// Internal functions made public for testing and debugging
std::tuple<double, double, double> find_zeta(UniAcc& class_fz, double f_fz);
std::pair<double, double> find_t(UniAcc& class_ft);

/**
 * Compute the condensation model using Runge-Kutta method
 * 
 * Args:
 *     class_fm: The name of the instance for the class UniAcc
 *     r_fm: The radius scaled in Schwarzschild radius
 *     h_fm: The step size
 * 
 * Return:
 *     Tuple containing condensation results
 */
std::tuple<double, double, double, double, double, double, double, 
           std::vector<double>, std::vector<double>, int>
find_condensation(UniAcc& class_fm, double r_fm, double h_fm);

/**
 * Compute the luminosity of corona and disc in condensation model by fixed point
 * 
 * Args:
 *     class_fl: The name of the instance for the class UniAcc
 *     m_dot_c_fl: The total accretion rate scaled in Eddington accretion rate
 *     r_list_fl: A vector recording the radius scaled in Schwarzschild radius
 * 
 * Return:
 *     Tuple containing luminosity results
 */
std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>,
           std::vector<double>, std::vector<double>, std::vector<double>, 
           std::vector<std::vector<double>>, std::vector<std::vector<double>>, std::vector<int>>
find_luminosity(UniAcc& class_fl, double m_dot_c_fl, const std::vector<double>& r_list_fl);

}  // namespace uaccr

#endif  // SOLVER_HPP
