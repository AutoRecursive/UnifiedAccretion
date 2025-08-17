#ifndef CONST_HPP
#define CONST_HPP

#include <vector>

namespace uaccr {

// Mathematical constant
extern const double gamma_E;  // Euler constant

// Physical Constants (Martin Harwit, 2006, Astrophysical Concepts, Appendix B)
extern const double c;        // Speed of light, cm s^-1
extern const double h;        // Planck constant, erg s
extern const double h_si;     // Planck constant, J s
extern const double G;        // Gravitational constant, erg cm g^-2
extern const double e;        // Electron charge, esu
extern const double e_si;     // Electron charge, c
extern const double m_e;      // Mass of electron, g
extern const double m_p;      // Mass of proton, g
extern const double m_n;      // Mass of neutron, g
extern const double m_H;      // Mass of hydrogen atom, g
extern const double m_u;      // Atomic mass unit, g
extern const double r_e;      // Classical electron radius, cm
extern const double N_A;      // Avogadro's number
extern const double k;        // Boltzmann constant, erg K^-1
extern const double sigma_T;  // Thomson scattering cross-section, cm^-2
extern const double sigma;    // Stefan_Boltzmann constant, erg cm^-2 K^-4 s^-1
extern const double a_rad;    // Radiation density constant, erg cm^-3 K^-4
extern const double alpha_f;  // Fine structure constant

// Astronomical Constants (Martin Harwit, 2006, Astrophysical Concepts, Appendix B)
extern const double yr;       // Year, s
extern const double AU;       // Astronomical unit, cm
extern const double pc;       // Parsec, cm
extern const double m_solar;  // Solar mass, g
extern const double r_solar;  // Solar radius, cm
extern const double l_solar;  // Solar luminosity, erg s^-1
extern const double T_CMB;    // Cosmic microwave background temperature, K
extern const double eta_eff;  // Accretion efficiency factor
extern const double lnLambda; // Coulomb logarithm
extern const double k_0;      // Thermal conductivity, erg s^-1 cm^-1 K^-7/2
extern const double b_br;     // Coefficient of bremsstrahlung radiation flux, g cm^5 s^-3 K^-1/2

// Chemical Constants
// Relative atomic mass (0-118)
extern const std::vector<double> m_a;

}  // namespace uaccr

#endif  // CONST_HPP
