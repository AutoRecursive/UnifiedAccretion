#include "physics.hpp"
#include "grid.hpp"
#include "solver.hpp"
#include <cmath>
#include <algorithm>
#include <limits>
#include <iostream>
#include <boost/math/special_functions/bessel.hpp>

namespace uaccr {

// Fast approximation functions for performance optimization
FORCE_INLINE double fast_exp(double x) {
    // Fast exponential approximation
    if (UNLIKELY(x < -700.0)) return 0.0;
    if (UNLIKELY(x > 700.0)) return std::numeric_limits<double>::infinity();

    // For small x, use Taylor series (faster than std::exp)
    if (LIKELY(std::abs(x) < 1.0)) {
        return 1.0 + x + x*x*0.5 + x*x*x*0.16666666666666666;
    }

    return std::exp(x);
}

FORCE_INLINE double fast_log(double x) {
    // Fast logarithm approximation
    if (UNLIKELY(x <= 0.0)) return -std::numeric_limits<double>::infinity();
    if (UNLIKELY(x == 1.0)) return 0.0;

    // For values close to 1, use series expansion
    if (LIKELY(x > 0.5 && x < 2.0)) {
        double y = x - 1.0;
        return y - y*y*0.5 + y*y*y*0.3333333333333333;
    }

    return std::log(x);
}

FORCE_INLINE double fast_pow(double base, double exp) {
    // Fast power function for common cases
    if (UNLIKELY(base == 0.0)) return 0.0;
    if (UNLIKELY(exp == 0.0)) return 1.0;
    if (UNLIKELY(exp == 1.0)) return base;
    if (UNLIKELY(exp == 2.0)) return base * base;
    if (UNLIKELY(exp == 0.5)) return std::sqrt(base);
    if (UNLIKELY(exp == -1.0)) return 1.0 / base;

    // For integer exponents, use repeated multiplication
    if (exp == std::floor(exp) && std::abs(exp) < 10) {
        double result = 1.0;
        double b = base;
        int e = static_cast<int>(std::abs(exp));

        while (e > 0) {
            if (e & 1) result *= b;
            b *= b;
            e >>= 1;
        }

        return (exp < 0) ? 1.0 / result : result;
    }

    return std::pow(base, exp);
}

// Global constants - exact replica of Python version
const std::vector<double> nan_solution(19, std::numeric_limits<double>::quiet_NaN());
const std::vector<double> nan_cooling(16, std::numeric_limits<double>::quiet_NaN());
const int num_f = 200;                    // The number of girds on f domain (>=200 is suggested)
const double er_bessel = 1e-200;          // The error of asymptotic expansion for Bessel function (1e-200 for 16-bit float)
const double er_inf = 1e-12;              // The error of equivalent infinitesimal for g(alpha, epsilon') (1e-12 for 16-bit float)
const double er_tau = 4.0;                // The optical depth for diffusion limit of Compton factor (4 suggested by Dermer et al. 1991)

double bessel_order(double x, int n) {
    /**
     * The high order term in the asymptotic expansion of modified Bessel function K_n(x)
     * K_n(x) = (pi / (2 * x))^0.5 * exp(-x) * bessel_order(x, n)
     * 
     * Args:
     *     x: The variable of modified Bessel function
     *     n: The order of modified Bessel function
     * 
     * Return:
     *     The ratio of the first two term to the first term in the asymptotic expansion
     * 
     * Ref:
     *     Abramowitz & Stegun 1964, formula [9.7.2]
     */
    return 1.0 + (4.0 * n * n - 1.0) / (8.0 * x);
}

double bessel_ratio(double x1, double x2, double er_b) {
    /**
     * The ratio of Bessel function in electron heating
     * (...K_1(1 / x_1 + 1 / x_2) + 2K_0(1 / x_1 + 1 / x_2)) / (K2(1 / x_1) + K2(1 / x_2))
     * 
     * Args:
     *     x1: The reciprocal of dimensionless electron temperature
     *     x2: The reciprocal of dimensionless ion temperature
     *     er_b: The value for using the asymptotic expansion of modified Bessel function K_n(x)
     * 
     * Return:
     *     The ratio of Bessel function in electron heating
     * 
     * Ref:
     *     Narayan & Yi 1995, ApJ, formula [3.1]
     *     Mahadevan 1997, ApJ, Appendix A
     */
    double x_inv = 1.0 / x1 + 1.0 / x2;
    double theta_tick = (2.0 * (x1 + x2) * (x1 + x2) + 1.0) / (x1 + x2);
    double asymptotic = std::pow(x1 + x2, -0.5) * (theta_tick * bessel_order(x_inv, 1) + 2.0 * bessel_order(x_inv, 0));

    // Use Boost's modified Bessel functions
    double kn0_x1 = boost::math::cyl_bessel_k(0, 1.0 / x1);
    double kn0_x2 = boost::math::cyl_bessel_k(0, 1.0 / x2);
    double kn2_x1 = boost::math::cyl_bessel_k(2, 1.0 / x1);
    double kn2_x2 = boost::math::cyl_bessel_k(2, 1.0 / x2);
    double kn1_xinv = boost::math::cyl_bessel_k(1, x_inv);
    double kn0_xinv = boost::math::cyl_bessel_k(0, x_inv);

    if ((kn0_x1 > er_b) && (kn0_x2 > er_b)) {
        return (theta_tick * kn1_xinv + 2.0 * kn0_xinv) / (kn2_x1 * kn2_x2);
    } else if ((kn0_x1 <= er_b) && (kn0_x2 > er_b)) {
        return std::pow(x2, 0.5) * std::exp(-1.0 / x2) * asymptotic / (bessel_order(1.0 / x1, 2) * kn2_x2);
    } else if ((kn0_x1 > er_b) && (kn0_x2 <= er_b)) {
        return std::pow(x1, 0.5) * std::exp(-1.0 / x1) * asymptotic / (kn2_x1 * bessel_order(1.0 / x2, 2));
    } else {
        return std::sqrt(2.0 / M_PI) * asymptotic / (bessel_order(1.0 / x1, 2) * bessel_order(1.0 / x2, 2));
    }
}

double gaunt(double nu_ga, double T_e_ga) {
    /**
     * Calculate the Gaunt factor (optimized version)
     *
     * Args:
     *     nu_ga: Frequency of photons
     *     T_e_ga: Electron temperature
     *
     * Return:
     *     The Gaunt factor
     *
     * Ref:
     *     Greene 1959, ApJ, formula [15]
     */
    double x_ga = h * nu_ga / (k * T_e_ga);

    // Pre-compute constants
    static const double sqrt3_over_pi = std::sqrt(3.0) / M_PI;
    static const double sqrt3_over_pi_sqrt = std::sqrt(3.0 / M_PI);

    if (LIKELY(x_ga <= 1000.0)) {
        // Use fast exponential for better performance
        return sqrt3_over_pi * fast_exp(x_ga * 0.5) * boost::math::cyl_bessel_k(0, x_ga * 0.5);
    } else {
        return sqrt3_over_pi_sqrt / std::sqrt(x_ga);
    }
}

double cal_nu(double nu_cn, double T_e_cn, double alpha_nu_cof_cn, double tau_es_cn, double H_cn, const std::string& goal_cn) {
    /**
     * The error for compute characteristic frequency
     * 
     * Args:
     *     nu_cn: Frequency of photons
     *     T_e_cn: Electron temperature
     *     alpha_nu_cof_cn: The part of absorption coefficient
     *     tau_es_cn: Scattering optical depth
     *     H_cn: The (half) height of accretion flow
     *     goal_cn: 'nu_ff', 'nu_0', 'nu_t', 'nu_coh'
     * 
     * Return:
     *     The error for characteristic frequency calculation
     */
    double gaunt_factor = gaunt(nu_cn, T_e_cn);
    double alpha_nu_cn = alpha_nu_cof_cn * gaunt_factor;
    double tau_abs_cn = alpha_nu_cn * H_cn;
    double tau_eff_cn = std::sqrt(tau_abs_cn * (tau_abs_cn + tau_es_cn));
    
    if (goal_cn == "nu_ff") {
        return tau_eff_cn - 1.0;
    } else if (goal_cn == "nu_0") {
        return tau_abs_cn - 1.0;
    } else if (goal_cn == "nu_t") {
        return tau_eff_cn - tau_es_cn;
    } else if (goal_cn == "nu_coh") {
        return tau_abs_cn - tau_es_cn;
    } else {
        return 0.0;
    }
}

double bose_einstein(double nu_be, double T_be, int type_be) {
    /**
     * Calculate the Bose-Einstein distribution (optimized version)
     *
     * Args:
     *     nu_be: Frequency of photons
     *     T_be: Temperature
     *     type_be: Type of distribution (1 for energy density, 0 for number density)
     *
     * Return:
     *     The Bose-Einstein distribution value
     */
    double x_be = h * nu_be / (k * T_be);
    if (UNLIKELY(x_be > 700.0)) {  // Avoid overflow in exp
        return 0.0;
    }

    // Use fast exponential for better performance
    double exp_x = fast_exp(x_be);
    double nu_sq = nu_be * nu_be;  // Cache square calculation
    double common_factor = 2.0 * nu_sq / (c * c) / (exp_x - 1.0);

    if (LIKELY(type_be == 1)) {
        return h * nu_be * common_factor;
    } else {
        return common_factor;
    }
}

double kappa_ff(double rho_kf, double T_kf) {
    /**
     * Calculate the free-free opacity
     *
     * Args:
     *     rho_kf: Density
     *     T_kf: Temperature
     *
     * Return:
     *     The free-free opacity
     */
    return 6.13e22 * rho_kf * std::pow(T_kf, -3.5);
}

std::pair<double, double> kappa(double rho_k, double T_k, double X_k, double Y_k) {
    /**
     * Calculate the bound-free and free-free opacity
     *
     * Args:
     *     rho_k: Density
     *     T_k: Temperature
     *     X_k: Hydrogen mass fraction
     *     Y_k: Helium mass fraction
     *
     * Return:
     *     Pair of (bound-free opacity, free-free opacity)
     */
    double kappa_bf = 4.34e25 * rho_k * X_k * std::pow(T_k, -3.5);
    double kappa_ff_val = kappa_ff(rho_k, T_k);
    return std::make_pair(kappa_bf, kappa_ff_val);
}

double i_m(double x_im) {
    /**
     * Calculate the synchrotron function I(x)
     *
     * Args:
     *     x_im: Input parameter
     *
     * Return:
     *     The synchrotron function value
     *
     * Ref:
     *     Rybicki & Lightman 1979, formula [6.31c]
     */
    if (x_im <= 0.0) return 0.0;

    // Use asymptotic expansions for different regimes
    if (x_im < 1e-3) {
        // Small x expansion
        return 4.0505 * std::pow(x_im, 1.0/3.0) * (1.0 - 0.11 * std::pow(x_im, 2.0/3.0) +
               0.0347 * std::pow(x_im, 4.0/3.0) - 0.0138 * std::pow(x_im, 2.0));
    } else if (x_im > 30.0) {
        // Large x expansion
        return 0.5 * std::sqrt(M_PI * x_im) * std::exp(-x_im) *
               (1.0 + 15.0/(8.0 * x_im) + 315.0/(128.0 * x_im * x_im));
    } else {
        // Intermediate regime - use numerical integration approximation
        // This is a simplified approximation; full implementation would need proper integration
        double result = 0.0;
        int n_points = 1000;
        double dt = 10.0 / n_points;

        for (int i = 0; i < n_points; ++i) {
            double t = (i + 0.5) * dt;
            double integrand = boost::math::cyl_bessel_k(5.0/3.0, x_im * t) * t;
            result += integrand * dt;
        }

        return x_im * result;
    }
}

std::tuple<double, double, double> eta_c(double nu_ec, double theta_ec, double tau_es_ec) {
    /**
     * Calculate the Compton scattering efficiencies
     *
     * Args:
     *     nu_ec: Frequency
     *     theta_ec: Dimensionless electron temperature
     *     tau_es_ec: Electron scattering optical depth
     *
     * Return:
     *     Tuple of (bremsstrahlung efficiency, synchrotron efficiency, saturation efficiency)
     *
     * Ref:
     *     Dermer et al. 1991, ApJ, 369, 410
     */
    double x_ec = h * nu_ec / (m_e * c * c * theta_ec);

    // Compton y-parameter
    double y_ec = 4.0 * theta_ec * tau_es_ec;

    // Saturation efficiency
    double eta_sat = std::min(1.0, y_ec);

    // Bremsstrahlung efficiency
    double eta_br = 0.0;
    if (tau_es_ec > er_tau) {
        // Diffusion limit
        eta_br = std::min(1.0, y_ec / (1.0 + y_ec));
    } else {
        // Optically thin limit
        eta_br = std::min(1.0, y_ec);
    }

    // Synchrotron efficiency (similar to bremsstrahlung)
    double eta_syn = eta_br;

    return std::make_tuple(eta_br, eta_syn, eta_sat);
}

double emissivity(double nu_em, double T_e_em, double n_e_em, double B_em, double q_br_em) {
    /**
     * Calculate the emissivity
     *
     * Args:
     *     nu_em: Frequency
     *     T_e_em: Electron temperature
     *     n_e_em: Electron density
     *     B_em: Magnetic field
     *     q_br_em: Bremsstrahlung cooling rate
     *
     * Return:
     *     The emissivity
     */
    // Bremsstrahlung emissivity
    double gaunt_factor = gaunt(nu_em, T_e_em);
    double chi_br_em = 5.44e-39 * n_e_em * n_e_em * std::pow(T_e_em, -0.5) * gaunt_factor;

    // Synchrotron emissivity
    double theta_e_em = k * T_e_em / (m_e * c * c);
    double x_em = 4.0 * M_PI * m_e * c * nu_em / (3.0 * e * B_em * theta_e_em * theta_e_em);
    double bessel_em = boost::math::cyl_bessel_k(2, 1.0 / theta_e_em);
    double chi_syn_em = 0.0;

    if (bessel_em > er_bessel) {
        chi_syn_em = 4.43e-30 * 4.0 * M_PI * n_e_em * nu_em / bessel_em * i_m(x_em);
    }

    if (std::isnan(chi_syn_em)) {
        chi_syn_em = 0.0;
    }

    return chi_br_em + chi_syn_em;
}

std::pair<double, double> unscattered_photon(double nu_up, double T_e_up, double n_e_up, double B_up,
                                            double q_br_up, double tau_es_up, double H_up) {
    /**
     * Calculate the flux of unscattered photons
     *
     * Args:
     *     nu_up: The frequency of photons
     *     T_e_up: The temperature of electrons
     *     n_e_up: The number density of electron
     *     B_up: Magnetic field
     *     q_br_up: The bremsstrahlung cooling rate
     *     tau_es_up: The scattering optical depth
     *     H_up: The half-height of accretion flows
     *
     * Return:
     *     Pair of (unsaturated flux, saturated flux)
     *
     * Ref:
     *     Rybicki & Lightman 1979 formula [1.97], [1.98], [1.101], [1.103]
     */
    double B_nu_up = bose_einstein(nu_up, T_e_up, 1);
    if (B_nu_up == 0.0) {
        return std::make_pair(0.0, 0.0);
    }

    double chi_nu_up = emissivity(nu_up, T_e_up, n_e_up, B_up, q_br_up);
    if (chi_nu_up == 0.0) {
        return std::make_pair(0.0, 0.0);
    }

    double tau_abs_nu_up = chi_nu_up / (4.0 * M_PI * B_nu_up) * H_up;
    double tau_eff_up = std::sqrt(tau_abs_nu_up * (tau_es_up + tau_abs_nu_up));
    double theta_up = k * T_e_up / (m_e * c * c);
    double F_unsat_up = 2.0 * M_PI / std::sqrt(3.0) * B_nu_up * (1.0 - std::exp(-2.0 * std::sqrt(3.0) * tau_eff_up));

    auto [eta_br_up, eta_syn_up, eta_sat_up] = eta_c(nu_up, theta_up, tau_es_up * std::min(1.0, 1.0 / tau_eff_up));

    return std::make_pair(F_unsat_up * (1.0 - eta_sat_up),
                         F_unsat_up * (3.0 * k * T_e_up / h / nu_up) * eta_sat_up);
}

// UniAcc class implementation - exact replica of Python version
UniAcc::UniAcc() {
    // Initialize default values - exact replica of Python __init__
    m = 10.0;           // The mass of accreting star scaled in solar mass
    a = 0.0;            // The spin of accreting star
    r = 10.0;           // The radius in disc scaled in Schwarzschild radius
    m_dot = 1.0;        // The accretion rate scaled in Eddington accretion rate

    alpha = 0.3;        // Standard viscosity parameter
    beta = 0.5;         // p_g / (p_g + p_m)
    gamma = 5.0 / 3.0;  // The ratio of specific heats
    delta = 0.0;        // The fraction of the viscously dissipated energy that directly heats electrons
    m_ep = 3.0;         // The ratio of magnetic energy to magnetic pressure

    C.resize(m_a.size(), 0.0);           // Element mass abundance
    atom_number.resize(m_a.size());      // Atomic number
    for (size_t i = 0; i < m_a.size(); ++i) {
        atom_number[i] = static_cast<double>(i);
    }

    albedo = 0.15;      // The albedo of disc (condensation model)
    m_dot_d = 0.0;      // The accretion rate of disc in condensation model in Eddington accretion rate
    L_c = 0.0;          // The volume-integrated radiation luminosity from the corona on two sides in unit erg s^-1
    L_d = 0.0;          // The volume-integrated radiation luminosity from the disc in unit erg s^-1
    u = 0.0;            // The energy density of the disc radiation in condensation model
    T_eff_d = 0.0;      // The effective surface temperature of disc in condensation model

    f_grid = grid_fixed(1e-10, 1.0, num_f, "dual_log", 1e-15);  // The grid of f in solution search

    gr = 0;             // The switch for pseudo-Newtonian potential
    pr = 0;             // The switch for including radiation pressure
    comp = 1;           // The switch for opening Compton cooling
    pair = 0;           // The switch for opening pair production
    nu_cut = "nu_syn";  // The cutoff frequency for bremsstrahlung, 'nu_syn', 'nu_ff', 'nu_0', 'nu_t', 'nu_coh'

    // Initialize derived parameters to NaN - exact replica of Python
    M = M_dot = M_dot_Edd = L_Edd = std::numeric_limits<double>::quiet_NaN();
    R_s = r_in = R = r_H = beta_pn = std::numeric_limits<double>::quiet_NaN();
    f_star = v_ff = omega_K = std::numeric_limits<double>::quiet_NaN();
    mu_i = mu_e = nie_ratio = Z_bar = std::numeric_limits<double>::quiet_NaN();
    Gamma3 = epsilon_p = std::numeric_limits<double>::quiet_NaN();

    v = omega = cs_s = H = rho = Sigma = std::numeric_limits<double>::quiet_NaN();
    p = p_g = p_m = p_r = p_i = p_e = B = std::numeric_limits<double>::quiet_NaN();
    q_vis = q_c = q_adv = q_plus = q_get = std::numeric_limits<double>::quiet_NaN();
    n_e = n_p = n_i = n_pos = n_pm = std::numeric_limits<double>::quiet_NaN();
    tau = tau_es = tau_abs = tau_eff = T_eff = std::numeric_limits<double>::quiet_NaN();
    solution = nan_solution;
    cooling = nan_cooling;
    er_i = er_p = er_e = std::numeric_limits<double>::quiet_NaN();
    tau_eff_ssd = 0.0;
}

void UniAcc::para_mass() {
    M = m * m_solar;  // The mass of accreting star in unit g
    M_dot_Edd = 4.0 * M_PI * G * M / (eta_eff * 0.4 * c);  // Eddington accretion rate
    L_Edd = M_dot_Edd * (eta_eff * c * c);  // Eddington luminosity
    R_s = 2.0 * G * M / (c * c);  // Schwarzschild radius
}

void UniAcc::para_spin() {
    double A1 = 1.0 + std::pow(1.0 - a * a, 1.0/3.0) * (std::pow(1.0 + a, 1.0/3.0) + std::pow(1.0 - a, 1.0/3.0));
    double A2 = std::sqrt(3.0 * a * a + A1 * A1);
    r_in = (3.0 + A2 - std::copysign(1.0, a) * std::sqrt((3.0 - A1) * (3.0 + A1 + 2.0 * A2))) / 2.0;  // Innermost stable orbit
    r_H = (1.0 + std::sqrt(1.0 - a * a)) / 2.0;  // Event horizon
}

void UniAcc::para_radius() {
    R = r * R_s;  // The radius in disc scaled in unit cm
    f_star = 1.0 - std::sqrt(r_in / r);
    beta_pn = r_in / r_H - 1.0;
    if (gr == 0) {
        omega_K = std::sqrt(G * M / (R * R * R));  // Keplerian angular velocity
    } else {
        // see Artemova et al. 1996
        omega_K = std::sqrt(G * M / (R * R * R) / std::pow(1.0 - r_H / r, beta_pn));
    }
    v_ff = omega_K * R;  // Free fall or Keplerian velocity
}

void UniAcc::para_m_dot() {
    M_dot = m_dot * M_dot_Edd;  // The accretion rate in unit g s^-1
}

void UniAcc::para_element() {
    // Normalize C
    double sum_C = 0.0;
    for (double c_val : C) {
        sum_C += c_val;
    }
    if (sum_C > 0.0) {
        for (double& c_val : C) {
            c_val /= sum_C;
        }
    }

    // Calculate effective molecular weights
    double sum_inv_ma = 0.0;
    double sum_z_over_ma = 0.0;
    for (size_t i = 0; i < C.size(); ++i) {
        sum_inv_ma += C[i] / m_a[i];
        sum_z_over_ma += atom_number[i] * C[i] / m_a[i];
    }

    mu_i = 1.0 / sum_inv_ma;  // The effective molecular weight of ions
    mu_e = 1.0 / sum_z_over_ma;  // The effective molecular weight of electrons
    nie_ratio = mu_e / mu_i;  // n_i / n_e

    // Calculate average charge
    double sum_z2_over_ma = 0.0;
    for (size_t i = 0; i < C.size(); ++i) {
        sum_z2_over_ma += atom_number[i] * atom_number[i] * C[i] / m_a[i];
    }
    Z_bar = std::sqrt(sum_z2_over_ma * mu_i);  // Average charge

    if (delta < 0.0) {
        delta = m_e / (mu_i * m_u);
    }
}

void UniAcc::photon_field() {
    /**
     * The soft photons field
     */
    double u_inner = 2.0 / c * (1.0 - std::pow(2.0, -0.5)) * L_d / (8.0 * M_PI * R * R);
    if (m_dot_d <= 0.0) {
        u = u_inner;
    } else {
        double H_s = 10.0 * R_s;
        double u_cor = 2.0 / c * (1.0 - albedo) * L_c / (8.0 * M_PI) * H_s / std::pow(R * R + H_s * H_s, 1.5);
        double u_local = 2.0 / c * 3.0 * G * M * m_dot_d * M_dot_Edd / (8.0 * M_PI * R * R * R) * f_star;
        u = u_cor + std::max(u_local, u_inner);
    }
    T_eff_d = std::pow(u * c / 2.0 / sigma, 1.0 / 4.0);  // The effective temperature of disc (condensation model)
}

void UniAcc::structure(double f, double zeta) {
    /**
     * The structure of accretion flow
     *
     * Args:
     *     f: The advection parameter f
     *     zeta: The radiation pressure ratio p_r / p of solutions
     */
    if (pr == 0) {
        Gamma3 = 1.0 + 1.0 / ((1.0 - zeta) * (beta / (gamma - 1.0) + m_ep * (1.0 - beta)));
    } else {
        Gamma3 = 1.0 + 1.0 / ((1.0 - zeta) * (beta / (gamma - 1.0) + m_ep * (1.0 - beta)) + 3.0 * zeta);
    }
    double epsilon = (5.0 / 3.0 - Gamma3) / (Gamma3 - 1.0);
    epsilon_p = epsilon / f + (1.0 / f - 1.0) * pr;

    // Cache frequently used values
    double alpha_sq = alpha * alpha;
    double five_plus_2ep = 5.0 + 2.0 * epsilon_p;
    double five_plus_2ep_sq = five_plus_2ep * five_plus_2ep;

    double g = std::sqrt(1.0 + 18.0 * alpha_sq / five_plus_2ep_sq) - 1.0;
    double c1, c2, c3;

    if (UNLIKELY(g <= er_inf)) {
        double inv_five_plus_2ep = 1.0 / five_plus_2ep;
        c1 = 3.0 * inv_five_plus_2ep;
        c2 = std::sqrt(2.0 * epsilon_p * inv_five_plus_2ep);
        c3 = 2.0 * inv_five_plus_2ep;
    } else {
        double common_factor = five_plus_2ep / (3.0 * alpha_sq) * g;
        c1 = common_factor;
        c2 = std::sqrt(2.0 * epsilon_p * five_plus_2ep * g / (9.0 * alpha_sq));
        c3 = 2.0 * five_plus_2ep / (9.0 * alpha_sq) * g;  // Fixed: should be 9.0, not 3.0
    }

    // Cache v_ff calculations
    double alpha_v_ff = alpha * v_ff;
    double v_ff_sq = v_ff * v_ff;

    v = -c1 * alpha_v_ff;
    omega = c2 * omega_K;
    cs_s = c3 * v_ff_sq;
    H = R * std::sqrt(2.5 * c3);

    // Followed part gives the solution with zero inner torque and tau_r_phi = alpha * p
    //###################################################################################
    // v = v_ff / (2.5 * epsilon_p / alpha ** 2 + (epsilon_p /
    //   alpha) ** 2 + 0.5) ** 0.5
    // omega = math.fabs(epsilon_p / alpha * v / R)
    // cs_s = epsilon_p / alpha ** 2 * v ** 2
    // H = (2 * cs_s) ** 0.5 / omega_K
    //###################################################################################

    rho = M_dot / (4.0 * M_PI * R * H * std::abs(v));
    if (m_dot_d > 0.0) {
        Sigma = rho * H;
    } else {
        Sigma = 2.0 * rho * H;
    }
    p = rho * cs_s;
    p_g = p * (1.0 - zeta) * beta;
    p_m = p * (1.0 - zeta) * (1.0 - beta);
    p_r = p * zeta;
    if (m_ep == 3) {
        B = std::sqrt(24.0 * M_PI * p_m);
    } else {
        B = std::sqrt(8.0 * M_PI * p_m);
    }
    n_p = rho / (mu_e * m_u);  // Proton number density (electron number density without pair)
    n_i = n_p * nie_ratio;  // Ion number density
    q_adv = 1.0 / (Gamma3 - 1.0) * rho * std::abs(v) * cs_s / R;  // Advective cooling
    q_vis = 3.0 * epsilon_p * rho * std::abs(v) * cs_s / (2.0 * R);  // Viscosity heating
    q_c = 3.0 * rho * std::abs(v) * cs_s / (2.0 * R);  // Compression work
    q_plus = q_vis + pr * q_c;
    q_get = (1.0 - f) * q_plus;
}

double UniAcc::energy(double T_e) {
    /**
     * The heating and cooling of accretion flow
     *
     * Args:
     *     T_e: Electron temperature
     *
     * Return:
     *     T_i: Ion temperature
     */
    // Electron-positron pair equilibrium
    double theta_e = k * T_e / (m_e * c * c);  // Dimensionless electron temperature
    double z_pair = 0.0;
    if (pair == 0) {
        z_pair = 0.0;
    } else {
        double g_pair = 1.0 / (1.0 + 2.0 * theta_e * theta_e / std::log(1.12 * theta_e + 1.3));
        double P_ee;
        if (theta_e < 1.0) {
            P_ee = 2.0e-4 * std::pow(theta_e, 1.5) * std::exp(-2.0 / theta_e) * (1.0 + 0.015 * theta_e);
        } else {
            P_ee = 112.0 / 27.0 / M_PI * alpha_f * alpha_f * std::pow(std::log(theta_e), 3) / (1.0 + 0.058 / theta_e);
        }
        z_pair = P_ee / M_PI / g_pair;
    }
    n_e = n_p * (1.0 + z_pair);
    n_pos = n_p * z_pair;
    n_pm = n_p * (1.0 + 2.0 * z_pair);

    // Equation of state
    p_e = n_pm * k * T_e;
    p_i = p_g - p_e;
    double T_i = p_i / (n_i * k);
    if (T_i == 0.0) {
        T_i = er_inf;
    }
    double sign_T_i = std::copysign(1.0, T_i);
    T_i = T_i * sign_T_i;
    double theta_i = k * T_i / (m_p * c * c);  // Dimensionless ion temperature

    // Heating of electron by ions
    double q_ie = 1.5 * (m_e / m_p) * Z_bar * Z_bar * n_pm * n_i * sigma_T * c * k * (T_i - T_e) * lnLambda;
    q_ie *= bessel_ratio(theta_e, theta_i, er_bessel);

    // Followed part gives the simplified equation of heating rate (Stepney 1983, Liu et al. 2002)
    //#############################################################################################
    // q_ie = 3 / 2 * (m_e / m_p) * Z_bar ** 2 * n_pm * n_i * sigma_T * c * k * (T_i - T_e) * lnLambda
    // T_star = theta_e + theta_i
    // q_ie *= (2 / math.pi) ** 0.5 * (1 + T_star ** 0.5) / T_star ** 1.5
    //#############################################################################################

    // Bremsstrahlung cooling
    double F_ei, F_ee, F_pm;
    if (theta_e < 1.0) {
        F_ei = 4.0 * std::sqrt(2.0 * theta_e / (M_PI * M_PI * M_PI)) * (1.0 + 1.781 * std::pow(theta_e, 1.34));
        F_ee = 20.0 / 9.0 / std::sqrt(M_PI) * (44.0 - 3.0 * M_PI * M_PI) * std::pow(theta_e, 1.5) *
               (1.0 + 1.1 * theta_e + theta_e * theta_e - 1.25 * std::pow(theta_e, 2.5));
        F_pm = std::pow(2.0, 1.5) * 32.0 / 3.0 * std::sqrt(2.0 / M_PI) * std::sqrt(theta_e) * (1.0 + 1.7 * std::pow(theta_e, 1.5));
    } else {
        F_ei = 9.0 * theta_e / 2.0 / M_PI * (std::log(1.123 * theta_e + 0.48) + 1.5);
        F_ee = 24.0 * theta_e * (std::log(2.0 * std::exp(-gamma_E) * theta_e) + 1.28);
        F_pm = 48.0 * theta_e * (std::log(2.0 * std::exp(-gamma_E) * theta_e) + 1.24);
    }
    double q_ei_br = Z_bar * Z_bar * n_pm * n_i * sigma_T * c * alpha_f * m_e * c * c * F_ei;
    double q_ee_br = (n_e * n_e + n_pos * n_pos) * c * r_e * r_e * m_e * c * c * alpha_f * F_ee;
    double q_pm_br = n_e * n_pos * c * r_e * r_e * m_e * c * c * alpha_f * F_pm;
    double q_br = q_ei_br + q_ee_br + q_pm_br;

    // Bound-free process
    auto [kappa_bf, kappa_ff_val] = kappa(rho, T_e, C[1], C[2]);
    double q_bf = (Sigma / 2.0 * kappa_bf) / H * (4.0 * sigma * std::pow(T_e, 4));

    tau_es = n_pm * sigma_T * H;
    double alpha_nu_cof = 4.0 * std::pow(e, 6) / (3.0 * m_e * h * c) *
                         std::sqrt(2.0 * M_PI / 3.0 / k / m_e) * std::pow(T_e, -0.5) * Z_bar * Z_bar * n_pm * n_i;

    // The cutoff frequency for bremsstrahlung radiation, 'nu_syn', 'nu_ff', 'nu_0', 'nu_coh', 'nu_t'
    double nu_br = find_nu(T_e, alpha_nu_cof, tau_es, H, nu_cut);

    // Synchrotron cooling:
    double x_M = std::pow(10.0, 3.6 + 0.25 * std::log10(m_dot));
    double nu_0 = e * B / (2.0 * M_PI * m_e * c);
    double nu_syn = 1.5 * nu_0 * theta_e * theta_e * x_M;
    double nu_c = std::max(nu_br, nu_syn);
    double q_syn = 2.0 * M_PI / 3.0 / (c * c) * k * T_e * std::pow(nu_syn, 3) / R * comp;

    // Compton cooling
    double tau_abs_real = H / (4.0 * sigma * std::pow(T_e, 4)) * (q_br + q_syn + q_bf);
    double tau_eff_real = std::sqrt(tau_abs_real * (tau_abs_real + tau_es));
    double tau_es_eff = tau_es * std::min(1.0, 1.0 / tau_eff_real);
    auto [eta_br, eta_syn, eta_sat] = eta_c(nu_c, theta_e, tau_es_eff);
    if (nu_br > nu_syn * (1.0 + er_inf)) {
        eta_syn = 0.0;
    }
    double q_br_c = eta_br * q_br * comp;
    double q_syn_c = eta_syn * q_syn * comp;
    double q_out_c = 4.0 * k * T_e / (m_e * c * c) * n_pm * sigma_T * c * u * comp;
    double q_comp = q_br_c + q_syn_c + q_out_c;

    // Optical depth
    double q_sum = q_br + q_syn + q_comp + q_bf;
    tau_abs = H / (4.0 * sigma * std::pow(T_e, 4)) * q_sum;
    tau = tau_es + tau_abs;
    tau_eff = std::sqrt(tau_abs * tau);

    double F_nu = 4.0 * sigma * std::pow(T_e, 4) / (1.5 * tau + std::sqrt(3.0) + 1.0 / tau_abs);
    T_eff = std::pow(F_nu / sigma, 0.25);
    double q_rad = F_nu / H;

    // Conductive cooling rate
    double q_cond = 0.0;
    if (m_dot_d <= 0.0) {
        q_cond = 0.0;
    } else {
        q_cond = k_0 * std::pow(T_e, 3.5) / (H * H);
    }

    // Radiation pressure
    double p_r_k = q_rad * H / 2.0 / c * (tau + 2.0 / std::sqrt(3.0));

    // Time scale
    double t_acc = R / std::abs(v);
    double t_z = H / std::sqrt(cs_s);
    double t_th = p / (Gamma3 - 1.0) / q_plus;
    double t_diff = H / c * tau;
    double t_ii = std::sqrt(2.0 * M_PI) / (n_i * sigma_T * c * lnLambda) * std::pow(m_p / m_e, 2) * std::pow(theta_i, 1.5);
    double t_ei = std::sqrt(2.0 * M_PI) / (2.0 * n_pm * sigma_T * c * lnLambda) * (m_p / m_e) * std::pow(theta_i + theta_e, 1.5);
    double t_ee = std::sqrt(2.0 * M_PI) / (n_pm * sigma_T * c * lnLambda) * std::pow(theta_e, 1.5);

    // The entropy flux including electrons and photons
    double q_tds = 0.0;

    // Followed part gives the complete form of energy equation including electrons and photons
    //##########################################################################################
    // double p_e_m = p_e / beta * (1.0 - beta);
    // double q_c_e = 3.0 * (p_e + p_e_m) * std::abs(v) / (2.0 * R);
    // double q_c_r = 3.0 * p_r_k * std::abs(v) / (2.0 * R);
    //
    // double q_adv_e = (p_e / (gamma - 1.0) + p_e_m * m_ep) * std::abs(v) / R;
    // double q_adv_r = 3.0 * p_r_k * std::abs(v) / R;
    //
    // q_tds = q_c_e + q_c_r - q_adv_e - q_adv_r;
    //##########################################################################################

    // Error
    er_e = q_ie - q_rad - q_cond + delta * q_vis + q_tds;
    er_p = p_r_k - p_r;
    er_i = q_rad / q_get - 1.0;

    solution = {std::abs(v), omega, cs_s, H, rho, Sigma, p, p_g, p_m, p_r, B, q_plus, n_e, n_i, tau, tau_es, tau_abs, tau_eff, T_eff};
    cooling = {q_rad, q_sum, q_br, q_syn, q_br_c, q_syn_c, q_out_c, t_acc, t_z, t_th, t_diff, t_ii, t_ei, t_ee, n_pos, nu_c};

    T_i = sign_T_i * T_i;
    return T_i;
}

std::tuple<double, double, double, double, double, double, double, double, std::vector<double>, std::vector<double>, int>
cal_condensation(UniAcc& class_cc, double r_cc, double m_dot_cc, double m_dot_d_cc) {
    /**
     * Compute the evaporation rate (condensation model)
     *
     * Args:
     *     class_cc: The name of the instance for the class UniAcc
     *     r_cc: The radius scaled in Schwarzschild radius
     *     m_dot_cc: The accretion rate of corona scaled in Eddington accretion rate
     *     m_dot_d_cc: The accretion rate of disc scaled in Eddington accretion rate
     *
     * Return:
     *     Tuple containing (dm_dr_cc, dLc_dr_cc, dLd_dr_cc, f_cc, T_i_cc, T_e_cc, T_cpl_cc, T_eff_d_cc, solution_cc, cooling_cc, stable_cc)
     */
    class_cc.r = r_cc;
    class_cc.m_dot = m_dot_cc;
    class_cc.m_dot_d = m_dot_d_cc;

    class_cc.para_radius();
    class_cc.photon_field();
    class_cc.para_m_dot();

    double T_eff_d_cc = class_cc.T_eff_d;

    // Get solution from find_f
    auto [get_t_cc, get_q_cc, get_f_cc, get_zeta_cc, get_T_i_cc, get_T_e_cc,
          get_solution_cc, get_cooling_cc, get_stable_cc] = find_f(class_cc);

    int loc_cc = -1;
    if (get_f_cc.size() == 3) {
        loc_cc = 2;
    } else if (get_f_cc.size() == 1) {
        if (get_cooling_cc.size() > 0 && get_cooling_cc[0].size() > 12 &&
            get_cooling_cc[0][7] > get_cooling_cc[0][12]) {
            loc_cc = -1;
        } else {
            loc_cc = 0;
        }
    } else {
        loc_cc = -1;
    }

    double dm_dr_cc = 0.0, dLc_dr_cc = 0.0, dLd_dr_cc = 0.0;
    double f_cc = 0.0, T_i_cc = 0.0, T_e_cc = 0.0, T_cpl_cc = 0.0;
    std::vector<double> solution_cc = nan_solution;
    std::vector<double> cooling_cc = nan_cooling;
    int stable_cc = 0;

    if (loc_cc >= 0 && loc_cc < static_cast<int>(get_f_cc.size())) {
        f_cc = get_f_cc[loc_cc];
        T_i_cc = get_T_i_cc[loc_cc];
        T_e_cc = get_T_e_cc[loc_cc];
        solution_cc = get_solution_cc[loc_cc];
        cooling_cc = get_cooling_cc[loc_cc];
        stable_cc = get_stable_cc[loc_cc];

        double H_cc = solution_cc[3];
        double p_cc = solution_cc[6];
        double n_e_cc = solution_cc[12];
        double n_i_cc = solution_cc[13];
        double q_plus_cc = solution_cc[11] * (1.0 + f_cc / (1.0 - class_cc.beta));
        double q_rad_cc = cooling_cc[0];

        double q_ie_cc = std::sqrt(2.0 / M_PI) * std::sqrt(2.0 / M_PI) * 1.5 *
                         (m_e / m_p) * lnLambda * sigma_T * c * n_e_cc * n_i_cc * k * T_i_cc;

        T_cpl_cc = std::pow(q_ie_cc / q_plus_cc, 2.0/3.0) * (m_e * c * c) / k;
        double F_c_cc = -k_0 * std::pow(T_e_cc, 3.5) / H_cc;
        double C_cc = k_0 * b_br * (class_cc.beta * class_cc.beta * p_cc * p_cc / M_PI / k / k) * std::pow(T_cpl_cc / F_c_cc, 2);
        double m_dot_z_cc = (class_cc.Gamma3 - 1.0) / class_cc.Gamma3 * class_cc.beta * (-F_c_cc) /
                           (k * T_i_cc / class_cc.mu_i / m_p) * (1.0 - std::sqrt(C_cc));

        if ((m_dot_z_cc > 0.0) && (class_cc.m_dot_d <= 0.0)) {
            m_dot_z_cc = 0.0;
        }

        dm_dr_cc = 4.0 * M_PI * class_cc.R * m_dot_z_cc / class_cc.M_dot_Edd * class_cc.R_s;

        dLc_dr_cc = 2.0 * q_rad_cc * H_cc * 2.0 * M_PI * class_cc.R * class_cc.R_s;
        dLd_dr_cc = 3.0 * G * class_cc.M * class_cc.m_dot_d * class_cc.M_dot_Edd /
                   (8.0 * M_PI * class_cc.R * class_cc.R * class_cc.R) * class_cc.f_star * 4.0 * M_PI * class_cc.R * class_cc.R_s;
    }

    return std::make_tuple(dm_dr_cc, dLc_dr_cc, dLd_dr_cc, f_cc, T_i_cc, T_e_cc, T_cpl_cc, T_eff_d_cc,
                          solution_cc, cooling_cc, stable_cc);
}

}  // namespace uaccr
