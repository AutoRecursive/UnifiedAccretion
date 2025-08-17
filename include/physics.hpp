#ifndef PHYSICS_HPP
#define PHYSICS_HPP

#include <vector>
#include <string>
#include <cmath>
#include "const.hpp"

// Performance optimization macros
#define FORCE_INLINE __attribute__((always_inline)) inline
#define LIKELY(x) __builtin_expect(!!(x), 1)
#define UNLIKELY(x) __builtin_expect(!!(x), 0)

namespace uaccr {

// Forward declarations
class UniAcc;

// Global constants for physics calculations
extern const std::vector<double> nan_solution;
extern const std::vector<double> nan_cooling;
extern const int num_f;                    // The number of girds on f domain (>=200 is suggested)
extern const double er_bessel;             // The error of asymptotic expansion for Bessel function (1e-200 for 16-bit float)
extern const double er_inf;                // The error of equivalent infinitesimal for g(alpha, epsilon') (1e-12 for 16-bit float)
extern const double er_tau;                // The optical depth for diffusion limit of Compton factor (4 suggested by Dermer et al. 1991)

// Physics calculation functions
double bessel_order(double x, int n);
double bessel_ratio(double x1, double x2, double er_b = 1e-200);
double gaunt(double nu_ga, double T_e_ga);
double cal_nu(double nu_cn, double T_e_cn, double alpha_nu_cof_cn, double tau_es_cn, double H_cn, const std::string& goal_cn);
double bose_einstein(double nu_be, double T_be, int type_be);
double kappa_ff(double rho_kf, double T_kf);
std::pair<double, double> kappa(double rho_k, double T_k, double X_k, double Y_k);
double i_m(double x_im);

// Fast approximation functions for performance-critical paths
FORCE_INLINE double fast_exp(double x);
FORCE_INLINE double fast_log(double x);
FORCE_INLINE double fast_pow(double base, double exp);
std::tuple<double, double, double> eta_c(double nu_ec, double theta_ec, double tau_es_ec);
double emissivity(double nu_em, double T_e_em, double n_e_em, double B_em, double q_br_em);
std::pair<double, double> unscattered_photon(double nu_up, double T_e_up, double n_e_up, double B_up, double q_br_up, double tau_es_up, double H_up);

// Main physics class - exact replica of Python UniAcc class
class UniAcc {
public:
    // Constructor
    UniAcc();

    // Input parameters
    double m;           // The mass of accreting star scaled in solar mass
    double a;           // The spin of accreting star
    double r;           // The radius in disc scaled in Schwarzschild radius
    double m_dot;       // The accretion rate scaled in Eddington accretion rate

    double alpha;       // Standard viscosity parameter
    double beta;        // p_g / (p_g + p_m)
    double gamma;       // The ratio of specific heats
    double delta;       // The fraction of the viscously dissipated energy that directly heats electrons
    double m_ep;        // The ratio of magnetic energy to magnetic pressure

    std::vector<double> C;           // Element mass abundance
    std::vector<double> atom_number; // Atomic number

    double albedo;      // The albedo of disc (condensation model)
    double m_dot_d;     // The accretion rate of disc in condensation model in Eddington accretion rate
    double L_c;         // The volume-integrated radiation luminosity from the corona on two sides in unit erg s^-1
    double L_d;         // The volume-integrated radiation luminosity from the disc in unit erg s^-1
    double u;           // The energy density of the disc radiation in condensation model
    double T_eff_d;     // The effective surface temperature of disc in condensation model

    std::vector<double> f_grid;     // The grid of f in solution search

    int gr;             // The switch for pseudo-Newtonian potential
    int pr;             // The switch for including radiation pressure
    int comp;           // The switch for opening Compton cooling
    int pair;           // The switch for opening pair production
    std::string nu_cut; // The cutoff frequency for bremsstrahlung, 'nu_syn', 'nu_ff', 'nu_0', 'nu_t', 'nu_coh'

    // Derived parameters
    double M, M_dot, M_dot_Edd, L_Edd;
    double R_s, r_in, R, r_H, beta_pn;
    double f_star, v_ff, omega_K;
    double mu_i, mu_e, nie_ratio, Z_bar;
    double Gamma3, epsilon_p;

    // Physical variables
    double v, omega, cs_s, H, rho, Sigma;
    double p, p_g, p_m, p_r, p_i, p_e, B;
    double q_vis, q_c, q_adv, q_plus, q_get;
    double n_e, n_p, n_i, n_pos, n_pm;
    double tau, tau_es, tau_abs, tau_eff, T_eff;
    std::vector<double> solution;
    std::vector<double> cooling;
    double er_i, er_p, er_e;
    double tau_eff_ssd;

    // Member functions - exact replicas of Python methods
    void para_mass();
    void para_spin();
    void para_radius();
    void para_m_dot();
    void para_element();
    void photon_field();
    void structure(double f, double zeta);
    double energy(double T_e);
};

// Condensation model function
std::tuple<double, double, double, double, double, double, double, double, std::vector<double>, std::vector<double>, int>
cal_condensation(UniAcc& class_cc, double r_cc, double m_dot_cc, double m_dot_d_cc);

}  // namespace uaccr

#endif  // PHYSICS_HPP
