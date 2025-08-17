#include "const.hpp"
#include <cmath>

namespace uaccr {

// Mathematical constant
const double gamma_E = 0.5772156649015329;  // Euler constant

// Physical Constants (Martin Harwit, 2006, Astrophysical Concepts, Appendix B)
const double c = 2.998e10;          // Speed of light, cm s^-1
const double h = 6.626e-27;         // Planck constant, erg s
const double h_si = 6.626e-34;      // Planck constant, J s
const double G = 6.674e-8;          // Gravitational constant, erg cm g^-2
const double e = 4.803e-10;         // Electron charge, esu
const double e_si = 1.6022e-19;     // Electron charge, c
const double m_e = 9.1094e-28;      // Mass of electron, g
const double m_p = 1.6726e-24;      // Mass of proton, g
const double m_n = 1.6749e-24;      // Mass of neutron, g
const double m_H = 1.6735e-24;      // Mass of hydrogen atom, g
const double m_u = 1.6605e-24;      // Atomic mass unit, g
const double r_e = 2.818e-13;       // Classical electron radius, cm
const double N_A = 6.0221e23;       // Avogadro's number
const double k = 1.3807e-16;        // Boltzmann constant, erg K^-1
const double sigma_T = 6.652e-25;   // Thomson scattering cross-section, cm^-2
const double sigma = 5.670e-5;      // Stefan_Boltzmann constant, erg cm^-2 K^-4 s^-1
const double a_rad = 7.566e-15;     // Radiation density constant, erg cm^-3 K^-4
const double alpha_f = 7.29735e-3;  // Fine structure constant

// Astronomical Constants (Martin Harwit, 2006, Astrophysical Concepts, Appendix B)
const double yr = 3.156e7;          // Year, s
const double AU = 1.49598e13;       // Astronomical unit, cm
const double pc = 3.086e18;         // Parsec, cm
const double m_solar = 1.989e33;    // Solar mass, g
const double r_solar = 6.957e10;    // Solar radius, cm
const double l_solar = 3.845e33;    // Solar luminosity, erg s^-1
const double T_CMB = 2.725;         // Cosmic microwave background temperature, K
const double eta_eff = 0.1;         // Accretion efficiency factor
const double lnLambda = 20.0;       // Coulomb logarithm
const double k_0 = 1e-6;            // Thermal conductivity, erg s^-1 cm^-1 K^-7/2
const double b_br = std::pow(10.0, -26.56);  // Coefficient of bremsstrahlung radiation flux, g cm^5 s^-3 K^-1/2

// Chemical Constants
// Relative atomic mass (0-118)
const std::vector<double> m_a = {
    1.0, 1.008, 4.003, 6.941, 9.012, 10.81, 12.01, 14.01, 16.0, 19.0, 20.18, 22.99, 24.31, 26.98, 28.09, 30.97, 32.06,
    35.45, 39.95, 39.1, 40.08, 44.96, 47.87, 50.94, 52.0, 54.94, 55.85, 58.93, 58.69, 63.55, 65.39, 69.72, 72.64,
    74.92, 78.96, 79.9, 83.8, 85.47, 87.62, 88.91, 91.22, 92.91, 95.96, 98.0, 101.1, 102.9, 106.4, 107.9, 112.4,
    114.8, 118.7, 121.8, 127.6, 126.9, 131.3, 133.0, 137.3, 139.0, 140.0, 141.0, 144.0, 145.0, 150.5, 152.0, 157.0, 159.0,
    162.5, 165.0, 167.0, 169.0, 173.0, 175.0, 178.5, 181.0, 184.0, 186.0, 190.0, 192.0, 195.0, 197.0, 200.6, 204.5, 207.0, 209.0,
    209.0, 210.0, 222.0, 223.0, 226.0, 227.0, 232.0, 231.0, 238.0, 237.0, 244.0, 243.0, 247.0, 247.0, 251.0, 252.0, 257.0, 258.0, 259.0,
    262.0, 261.0, 262.0, 266.0, 264.0, 277.0, 268.0, 271.0, 272.0, 285.0, 284.0, 289.0, 288.0, 292.0, 294.0, 294.0
};

}  // namespace uaccr
