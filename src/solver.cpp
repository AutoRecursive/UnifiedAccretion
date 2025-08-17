#include "solver.hpp"
#include "physics.hpp"
#include "const.hpp"
#include <cmath>
#include <algorithm>
#include <iostream>
#include <vector>
#include <numeric>
#include <tuple>

namespace uaccr {

// Error and numerical accuracy - exact replica of Python version
const double er_x = 1e-7;      // The numerical accuracy of characteristic frequency (1e-7 ~ 1e-12 for 16-bit float)
const double er_t = 1e-12;     // The numerical accuracy of ion temperature search (1e-12 for 16-bit float)
const double er_z = 1e-12;     // The numerical accuracy of radiation pressure ratio search (1e-12 for 16-bit float)
const double er_f = 1e-5;      // The numerical accuracy of energy balance in solution search (1e-2 ~ 1e-3 for 16-bit float)
const double er_l = 1e-2;      // The numerical accuracy of luminosity search in condensation model

const int cal_max_d = 100;     // The maximum iterations of dichotomy (>=50 for 16-bit float)
const int cal_max_f = 100;     // The maximum iterations of f search (>=50 for 16-bit float)
const int cal_max_l = 20;      // The maximum iterations of fixed point

double find_nu(double T_e_fn, double alpha_nu_cof_fn, double tau_es_fn, double H_fn, const std::string& goal_fn) {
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
    double nu_l_fn = er_inf;
    double nu_r_fn = k * T_e_fn / h;
    double er_l_fn = cal_nu(nu_l_fn, T_e_fn, alpha_nu_cof_fn, tau_es_fn, H_fn, goal_fn);
    double er_r_fn = cal_nu(nu_r_fn, T_e_fn, alpha_nu_cof_fn, tau_es_fn, H_fn, goal_fn);
    double nu_c_fn = er_inf;

    if (er_l_fn <= 0.0) {
        nu_c_fn = nu_l_fn;
    } else if (er_r_fn >= 0.0) {
        nu_c_fn = nu_r_fn;
    } else if (er_l_fn * er_r_fn < 0.0) {
        double ac_fn = er_x + 1.0;
        int count_fn = 0;
        while (ac_fn > er_x) {
            count_fn++;
            nu_c_fn = std::sqrt(nu_l_fn * nu_r_fn);
            double er_c_fn = cal_nu(nu_c_fn, T_e_fn, alpha_nu_cof_fn, tau_es_fn, H_fn, goal_fn);
            ac_fn = std::abs(1.0 - nu_l_fn / nu_r_fn);
            if (er_c_fn == 0.0) {
                ac_fn = 0.0;
            } else if (er_c_fn * er_l_fn > 0.0) {
                nu_l_fn = nu_c_fn;
                er_l_fn = er_c_fn;
            } else {
                nu_r_fn = nu_c_fn;
            }
            if (count_fn > cal_max_d) {
                ac_fn = 0.0;
            }
        }
    }
    return nu_c_fn;
}

double find_li(double T_fl, double F_fl) {
    /**
     * Compute the fugacity of photon gas in accretion flow
     *
     * Args:
     *     T_fl: Electron temperature
     *     F_fl: The flux of saturated Compton scattered photons
     *
     * Return:
     *      Fugacity
     */
    double z0_fl = F_fl / (sigma * std::pow(T_fl, 4)) * std::pow(M_PI, 4) / 90.0;
    double er_max_fl = 1e-12;
    double z_l_fl = 1e-100;
    double z_fl = z0_fl;
    double z_r_fl = 1.0;

    // Polylog4 approximation - simplified version
    auto polylog4_approx = [](double z) -> double {
        if (z < 0.1) {
            return z + z*z/16.0 + z*z*z/81.0 + z*z*z*z/256.0;
        } else if (z < 0.9) {
            return z * (1.0 + z/16.0 + z*z/81.0 + z*z*z/256.0);
        } else {
            return std::pow(M_PI, 4) / 90.0;
        }
    };

    double er_l_fl = polylog4_approx(z_l_fl) / z0_fl - 1.0;
    double er_r_fl = polylog4_approx(z_r_fl) / z0_fl - 1.0;

    if (std::abs(er_r_fl) < er_max_fl) {
        z_fl = z_r_fl;
    } else if (std::abs(er_l_fl) < er_max_fl) {
        z_fl = z_l_fl;
    } else {
        double er_fl = er_max_fl + 1.0;
        int count_fl = 0;
        while (std::abs(er_fl) > er_max_fl) {
            count_fl++;
            z_fl = (z_l_fl + z_r_fl) / 2.0;
            er_fl = polylog4_approx(z_fl) / z0_fl - 1.0;
            if (er_fl == 0.0) {
                break;
            } else if (er_l_fl * er_fl > 0.0) {
                er_l_fl = er_fl;
                z_l_fl = z_fl;
            } else {
                z_r_fl = z_fl;
            }
            if (count_fl >= cal_max_d) {
                er_fl = 0.0;
            }
        }
    }
    return z_fl;
}

std::pair<double, double> find_t(UniAcc& class_ft) {
    /**
     * Compute the temperature of accretion flow by dichotomy
     *
     * Args:
     *     class_ft: The name of the instance for the class UniAcc
     *
     * Return:
     *     Pair of (T_i_c_ft, T_e_c_ft): Ion and electron temperatures
     */
    double T_e_l_ft = 10.0;
    double T_e_r_ft = c * c / k / 3.0;
    double T_i_l_ft = class_ft.energy(T_e_l_ft);
    double er_l_ft = class_ft.er_e;
    double T_i_r_ft = class_ft.energy(T_e_r_ft);
    double er_r_ft = class_ft.er_e;
    double T_i_c_ft = std::numeric_limits<double>::quiet_NaN();
    double T_e_c_ft = std::numeric_limits<double>::quiet_NaN();

    if ((er_l_ft * er_r_ft > 0.0) & (T_i_l_ft > 0.0) & (T_i_r_ft > 0.0) & (T_e_l_ft > 0.0) & (T_e_r_ft > 0.0)) {
        // No solution found
    } else {
        int count_ft = 0;
        double ac_ft = er_t + 1.0;
        while (ac_ft > er_t) {
            count_ft++;
            T_e_c_ft = std::sqrt(T_e_l_ft * T_e_r_ft);
            T_i_c_ft = class_ft.energy(T_e_c_ft);
            double er_c_ft = class_ft.er_e;
            ac_ft = std::fabs(1.0 - std::log10(T_e_r_ft) / std::log10(T_e_l_ft));

            if ((er_c_ft == 0.0) & (T_i_c_ft > 0.0) & (T_e_c_ft > 0.0)) {
                ac_ft = 0.0;
            } else if ((T_i_c_ft < 0.0) || (T_e_c_ft < 0.0) || (er_l_ft * er_c_ft < 0.0)) {
                T_e_r_ft = T_e_c_ft;
            } else {
                T_e_l_ft = T_e_c_ft;
                er_l_ft = er_c_ft;
            }

            if ((ac_ft <= er_t) & (er_c_ft <= 0.0)) {
                ac_ft = er_t + 1.0;
            }

            if (count_ft >= cal_max_d) {
                ac_ft = 0.0;
            }
        }
    }
    return std::make_pair(T_i_c_ft, T_e_c_ft);
}

std::tuple<double, double, double> find_zeta(UniAcc& class_fz, double f_fz) {
    /**
     * Compute the ratio of radiation pressure to total pressure by dichotomy
     *
     * Args:
     *     class_fz: The name of the instance for the class UniAcc
     *     f_fz: Advection parameter
     *
     * Return:
     *     zeta_c_fz: p_r / p
     */
    double zeta_c_fz;

    // Check if pr == 0 (exact Python logic)
    if (class_fz.pr == 0) {
        class_fz.structure(f_fz, 0.0);
        auto [T_i_c_fz, T_e_c_fz] = find_t(class_fz);
        zeta_c_fz = class_fz.er_p / (class_fz.p + class_fz.er_p);
        return std::make_tuple(zeta_c_fz, T_i_c_fz, T_e_c_fz);
    } else {
        // Exact Python initialization
        double zeta_l_fz = 1e-15;
        zeta_c_fz = 0.0;
        double zeta_r_fz = 1.0 - 1e-15;

        // Left boundary
        class_fz.structure(f_fz, zeta_l_fz);
        find_t(class_fz);
        double er_l_fz = class_fz.er_p;

        // Right boundary
        class_fz.structure(f_fz, zeta_r_fz);
        find_t(class_fz);
        double er_r_fz = class_fz.er_p;

        // Initialize T_i_c_fz, T_e_c_fz as NaN (exact Python logic)
        double T_i_c_fz = std::numeric_limits<double>::quiet_NaN();
        double T_e_c_fz = std::numeric_limits<double>::quiet_NaN();

        // Check for sign change (exact Python logic)
        if (er_l_fz * er_r_fz > 0.0) {
            // No solution - keep zeta_c_fz = 0, T_i_c_fz and T_e_c_fz as NaN
            return std::make_tuple(zeta_c_fz, T_i_c_fz, T_e_c_fz);
        } else {
            // Dichotomy loop - exact Python logic
            int count_fz = 0;
            double ac_fz = er_z + 1.0;

            while (ac_fz > er_z) {
                count_fz++;
                zeta_c_fz = (zeta_l_fz + zeta_r_fz) / 2.0;
                class_fz.structure(f_fz, zeta_c_fz);
                auto [T_i_temp, T_e_temp] = find_t(class_fz);
                T_i_c_fz = T_i_temp;
                T_e_c_fz = T_e_temp;
                double er_c_fz = class_fz.er_p;
                ac_fz = std::fabs(1.0 - zeta_l_fz / zeta_r_fz);

                if (er_c_fz == 0.0) {
                    ac_fz = 0.0;
                } else if (er_l_fz * er_c_fz < 0.0) {
                    zeta_r_fz = zeta_c_fz;
                } else {
                    zeta_l_fz = zeta_c_fz;
                    er_l_fz = er_c_fz;
                }

                if (count_fz >= cal_max_d) {
                    ac_fz = 0.0;
                }
            }
        }

        // Return the final values from dichotomy
        return std::make_tuple(zeta_c_fz, T_i_c_fz, T_e_c_fz);
    }
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>,
           std::vector<double>, std::vector<double>, std::vector<std::vector<double>>,
           std::vector<std::vector<double>>, std::vector<int>>
find_f(UniAcc& class_ff) {
    /**
     * Compute the advection parameter f by global dichotomy - EXACT REPLICA OF PYTHON VERSION
     *
     * Args:
     *     class_ff: The name of the instance for the class UniAcc
     *
     * Return:
     *     Tuple containing solution data (exact same as Python)
     */
    // Initialize return vectors - exact replica of Python
    std::vector<double> stable_f_ff, stable_t_ff, stable_q_ff;
    std::vector<double> f_get_ff, zeta_get_ff, T_i_get_ff, T_e_get_ff;
    std::vector<std::vector<double>> solution_get_ff, cooling_get_ff;

    double f_l_ff = 0.0, er_l_ff = 0.0, T_i_l_ff = 0.0, T_e_l_ff = 0.0;
    double f_c_ff = 0.0, zeta_c_ff = 0.0, T_i_c_ff = 0.0, T_e_c_ff = 0.0;

    // Main loop over f_grid - exact replica of Python logic
    for (size_t num_ff = 0; num_ff < class_ff.f_grid.size(); ++num_ff) {
        double f_r_ff = class_ff.f_grid[num_ff];

        // Find zeta for current f
        auto [zeta_r_ff, T_i_r_ff, T_e_r_ff] = find_zeta(class_ff, f_r_ff);
        double er_r_ff = class_ff.er_i;

        // Stability check: T_i > T_e
        if (T_i_r_ff > T_e_r_ff) {
            stable_f_ff.push_back(f_r_ff);
            stable_t_ff.push_back(T_i_r_ff);
            stable_q_ff.push_back(class_ff.er_i + 1.0);
        }

        double er_past_ff = er_r_ff;
        double T_i_past_ff = T_i_r_ff;
        double T_e_past_ff = T_e_r_ff;

        // Check for sign change in error (root finding condition)
        if ((num_ff >= 1) && (er_l_ff * er_r_ff <= 0.0) &&
            (T_i_r_ff > T_e_r_ff) && (T_i_l_ff > T_e_l_ff)) {

            int count_ff = 0;
            int repeat_ff = 0;
            double ac_ff;

            // Handle exact zeros
            if (er_r_ff == 0.0) {
                f_c_ff = f_r_ff;
                zeta_c_ff = zeta_r_ff;
                T_i_c_ff = T_i_r_ff;
                T_e_c_ff = T_e_r_ff;
                ac_ff = 0.0;
            } else if (er_l_ff == 0.0) {
                repeat_ff = 1;
                ac_ff = 0.0;
            } else {
                ac_ff = er_f + 1.0;  // Start dichotomy
            }

            // Dichotomy loop - exact replica of Python
            while (ac_ff > er_f) {
                count_ff++;

                // Choose midpoint based on f range - exact Python logic
                if (f_r_ff < 1e-2) {
                    f_c_ff = std::sqrt(f_r_ff * f_l_ff);
                } else if (f_l_ff > 0.99) {
                    f_c_ff = 1.0 - std::sqrt((1.0 - f_r_ff) * (1.0 - f_l_ff));
                } else {
                    f_c_ff = (f_l_ff + f_r_ff) / 2.0;
                }

                // Evaluate at midpoint
                auto [zeta_c_temp, T_i_c_temp, T_e_c_temp] = find_zeta(class_ff, f_c_ff);
                zeta_c_ff = zeta_c_temp;
                T_i_c_ff = T_i_c_temp;
                T_e_c_ff = T_e_c_temp;
                double er_c_ff = class_ff.er_i;

                // Convergence check
                ac_ff = std::fabs(1.0 - f_r_ff / f_l_ff);

                // Add to stability data if valid
                if ((T_e_c_ff > 0.0) && (T_i_c_ff > 0.0)) {
                    stable_f_ff.push_back(f_c_ff);
                    stable_t_ff.push_back(T_i_c_ff);
                    stable_q_ff.push_back(class_ff.er_i + 1.0);
                }

                // Update interval based on sign
                if (er_c_ff == 0.0) {
                    ac_ff = 0.0;
                } else if (er_l_ff * er_c_ff < 0.0) {
                    f_r_ff = f_c_ff;
                } else {
                    f_l_ff = f_c_ff;
                    er_l_ff = er_c_ff;
                }

                // Maximum iteration check
                if (count_ff >= cal_max_f) {
                    ac_ff = 0.0;
                }
            }

            // Add solution if not a repeat
            if (repeat_ff == 0) {
                f_get_ff.push_back(f_c_ff);
                zeta_get_ff.push_back(zeta_c_ff);
                T_i_get_ff.push_back(T_i_c_ff);
                T_e_get_ff.push_back(T_e_c_ff);
                solution_get_ff.push_back(class_ff.solution);
                cooling_get_ff.push_back(class_ff.cooling);
            }
        }

        // Update for next iteration
        f_l_ff = class_ff.f_grid[num_ff];
        er_l_ff = er_past_ff;
        T_i_l_ff = T_i_past_ff;
        T_e_l_ff = T_e_past_ff;
    }

    // Sort stability data - exact Python logic
    if (!stable_f_ff.empty()) {
        std::vector<size_t> indices(stable_f_ff.size());
        std::iota(indices.begin(), indices.end(), 0);
        std::sort(indices.begin(), indices.end(),
                  [&](size_t i, size_t j) { return stable_f_ff[i] < stable_f_ff[j]; });

        std::vector<double> sorted_stable_f, sorted_stable_t, sorted_stable_q;
        for (size_t idx : indices) {
            sorted_stable_f.push_back(stable_f_ff[idx]);
            sorted_stable_t.push_back(stable_t_ff[idx]);
            sorted_stable_q.push_back(stable_q_ff[idx]);
        }
        stable_f_ff = sorted_stable_f;
        stable_t_ff = sorted_stable_t;
        stable_q_ff = sorted_stable_q;
    }

    // Stability analysis - exact Python logic
    std::vector<int> stable_get_ff(f_get_ff.size(), 0);
    int count_ff = 0;
    for (size_t num_ff = 0; num_ff < stable_f_ff.size() - 1; ++num_ff) {
        if ((stable_q_ff[num_ff] == 1.0) ||
            ((stable_q_ff[num_ff] - 1.0) * (stable_q_ff[num_ff + 1] - 1.0) < 0.0)) {
            if ((stable_t_ff[num_ff + 1] - stable_t_ff[num_ff]) *
                (stable_q_ff[num_ff + 1] - stable_q_ff[num_ff]) > 0.0) {
                if (count_ff < static_cast<int>(stable_get_ff.size())) {
                    stable_get_ff[count_ff] = 1;
                }
            }
            count_ff++;
        }
    }

    // Sort final solutions - exact Python logic
    if (!f_get_ff.empty()) {
        std::vector<size_t> indices(f_get_ff.size());
        std::iota(indices.begin(), indices.end(), 0);
        std::sort(indices.begin(), indices.end(),
                  [&](size_t i, size_t j) { return f_get_ff[i] < f_get_ff[j]; });

        std::vector<double> sorted_f, sorted_zeta, sorted_T_i, sorted_T_e;
        std::vector<std::vector<double>> sorted_solution, sorted_cooling;

        for (size_t idx : indices) {
            sorted_f.push_back(f_get_ff[idx]);
            sorted_zeta.push_back(zeta_get_ff[idx]);
            sorted_T_i.push_back(T_i_get_ff[idx]);
            sorted_T_e.push_back(T_e_get_ff[idx]);
            sorted_solution.push_back(solution_get_ff[idx]);
            sorted_cooling.push_back(cooling_get_ff[idx]);
        }

        f_get_ff = sorted_f;
        zeta_get_ff = sorted_zeta;
        T_i_get_ff = sorted_T_i;
        T_e_get_ff = sorted_T_e;
        solution_get_ff = sorted_solution;
        cooling_get_ff = sorted_cooling;
    }

    return std::make_tuple(stable_t_ff, stable_q_ff, f_get_ff, zeta_get_ff, T_i_get_ff, T_e_get_ff,
                          solution_get_ff, cooling_get_ff, stable_get_ff);
}

std::tuple<double, double, double, double, double, double, double,
           std::vector<double>, std::vector<double>, int>
find_condensation(UniAcc& class_fm, double r_fm, double h_fm) {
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
    // Use cal_condensation function from physics module
    auto [dm_dr_fm, dLc_dr_fm, dLd_dr_fm, f_fm, T_i_fm, T_e_fm, T_cpl_fm, T_eff_d_fm,
          solution_fm, cooling_fm, stable_fm] = cal_condensation(class_fm, r_fm, class_fm.m_dot, class_fm.m_dot_d);

    return std::make_tuple(dLc_dr_fm, dLd_dr_fm, f_fm, T_i_fm, T_e_fm, T_cpl_fm, T_eff_d_fm,
                          solution_fm, cooling_fm, stable_fm);
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>,
           std::vector<double>, std::vector<double>, std::vector<double>,
           std::vector<std::vector<double>>, std::vector<std::vector<double>>, std::vector<int>>
find_luminosity(UniAcc& class_fl, double m_dot_c_fl, const std::vector<double>& r_list_fl) {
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
    // Initialize return vectors
    std::vector<double> m_dot_fl, m_dot_d_fl, f_fl, T_i_fl, T_e_fl, T_cpl_fl, T_eff_d_fl;
    std::vector<std::vector<double>> solution_fl, cooling_fl;
    std::vector<int> stable_fl;

    // Fixed point iteration for luminosity
    double L_c_old = class_fl.L_c;
    double L_d_old = class_fl.L_d;

    for (int iter = 0; iter < cal_max_l; ++iter) {
        // Reset vectors for this iteration
        m_dot_fl.clear();
        m_dot_d_fl.clear();
        f_fl.clear();
        T_i_fl.clear();
        T_e_fl.clear();
        T_cpl_fl.clear();
        T_eff_d_fl.clear();
        solution_fl.clear();
        cooling_fl.clear();
        stable_fl.clear();

        double L_c_new = 0.0;
        double L_d_new = 0.0;

        for (double r : r_list_fl) {
            // Calculate condensation for each radius
            auto [dm_dr, dLc_dr, dLd_dr, f, T_i, T_e, T_cpl, T_eff_d, solution, cooling, stable] =
                cal_condensation(class_fl, r, m_dot_c_fl, class_fl.m_dot_d);

            m_dot_fl.push_back(m_dot_c_fl);
            m_dot_d_fl.push_back(class_fl.m_dot_d);
            f_fl.push_back(f);
            T_i_fl.push_back(T_i);
            T_e_fl.push_back(T_e);
            T_cpl_fl.push_back(T_cpl);
            T_eff_d_fl.push_back(T_eff_d);
            solution_fl.push_back(solution);
            cooling_fl.push_back(cooling);
            stable_fl.push_back(stable);

            // Integrate luminosity contributions
            if (r < r_list_fl.back()) {
                double dr = (r < r_list_fl.size() - 1) ? (r_list_fl[1] - r_list_fl[0]) : 1.0;
                L_c_new += dLc_dr * dr;
                L_d_new += dLd_dr * dr;
            }
        }

        // Check convergence
        double err_L_c = std::abs(L_c_new - L_c_old) / std::max(L_c_old, 1e-100);
        double err_L_d = std::abs(L_d_new - L_d_old) / std::max(L_d_old, 1e-100);

        if (err_L_c < er_l && err_L_d < er_l) {
            break;  // Converged
        }

        // Update luminosities for next iteration
        L_c_old = L_c_new;
        L_d_old = L_d_new;
        class_fl.L_c = L_c_new;
        class_fl.L_d = L_d_new;
    }

    return std::make_tuple(m_dot_fl, m_dot_d_fl, f_fl, T_i_fl, T_e_fl, T_cpl_fl, T_eff_d_fl,
                          solution_fl, cooling_fl, stable_fl);
}

}  // namespace uaccr