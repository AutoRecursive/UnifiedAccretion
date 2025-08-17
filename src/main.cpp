#include "physics.hpp"
#include "solver.hpp"
#include "grid.hpp"
#include "const.hpp"
#include <iostream>
#include <vector>

using namespace uaccr;

int main() {
    std::cout << "UACCR C++ Implementation" << std::endl;
    std::cout << "========================" << std::endl;
    
    // Test constants
    std::cout << "Speed of light: " << c << " cm/s" << std::endl;
    std::cout << "Planck constant: " << h << " erg·s" << std::endl;
    std::cout << "Solar mass: " << m_solar << " g" << std::endl;
    
    // Test grid generation
    std::cout << "\nTesting grid generation..." << std::endl;
    auto grid = grid_fixed(1e-3, 1.0, 10, "log");
    std::cout << "Generated " << grid.size() << " grid points" << std::endl;
    
    // Test UniAcc class
    std::cout << "\nTesting UniAcc class..." << std::endl;
    UniAcc accretion;
    
    // Set basic parameters
    accretion.m = 1e8;      // 10^8 solar masses
    accretion.r = 5.0;      // 5 Schwarzschild radii
    accretion.m_dot = 0.01; // 0.01 Eddington rate
    accretion.alpha = 0.1;  // Viscosity parameter
    accretion.beta = 0.5;   // Pressure ratio
    
    // Initialize element abundance (simplified - just hydrogen and helium)
    accretion.C[1] = 0.75;  // Hydrogen
    accretion.C[2] = 0.25;  // Helium
    
    std::cout << "Mass: " << accretion.m << " solar masses" << std::endl;
    std::cout << "Radius: " << accretion.r << " R_s" << std::endl;
    std::cout << "Accretion rate: " << accretion.m_dot << " M_dot_Edd" << std::endl;
    
    // Calculate derived parameters
    accretion.para_mass();
    accretion.para_spin();
    accretion.para_radius();
    accretion.para_element();
    
    std::cout << "Schwarzschild radius: " << accretion.R_s << " cm" << std::endl;
    std::cout << "Eddington luminosity: " << accretion.L_Edd << " erg/s" << std::endl;
    std::cout << "Innermost stable orbit: " << accretion.r_in << " R_s" << std::endl;
    
    // Test structure calculation
    std::cout << "\nTesting structure calculation..." << std::endl;
    double f = 0.5;    // Advection parameter
    double zeta = 0.1; // Radiation pressure ratio
    
    accretion.structure(f, zeta);
    
    std::cout << "Radial velocity: " << accretion.v << " cm/s" << std::endl;
    std::cout << "Angular velocity: " << accretion.omega << " rad/s" << std::endl;
    std::cout << "Sound speed: " << accretion.cs_s << " cm^2/s^2" << std::endl;
    std::cout << "Scale height: " << accretion.H << " cm" << std::endl;
    std::cout << "Density: " << accretion.rho << " g/cm^3" << std::endl;
    
    // Test energy calculation
    std::cout << "\nTesting energy calculation..." << std::endl;
    double T_e = 1e8;  // Electron temperature in K
    double T_i = accretion.energy(T_e);
    
    std::cout << "Electron temperature: " << T_e << " K" << std::endl;
    std::cout << "Ion temperature: " << T_i << " K" << std::endl;
    
    std::cout << "\nC++ implementation test completed successfully!" << std::endl;
    
    return 0;
}
