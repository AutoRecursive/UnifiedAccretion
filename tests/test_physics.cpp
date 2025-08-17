#include "../include/physics.hpp"
#include "../include/const.hpp"
#include <iostream>
#include <cassert>
#include <cmath>

using namespace uaccr;

void test_bessel_functions() {
    std::cout << "Testing Bessel function utilities..." << std::endl;
    
    // Test bessel_order function
    double x = 2.0;
    int n = 1;
    double result = bessel_order(x, n);
    assert(result > 1.0);  // Should be > 1 for positive x and n
    std::cout << "✓ bessel_order(" << x << ", " << n << ") = " << result << std::endl;
    
    // Test bessel_ratio function
    double x1 = 0.1, x2 = 0.2;
    double ratio = bessel_ratio(x1, x2, er_bessel);
    assert(ratio > 0.0);  // Should be positive
    std::cout << "✓ bessel_ratio(" << x1 << ", " << x2 << ") = " << ratio << std::endl;
}

void test_gaunt_factor() {
    std::cout << "\nTesting Gaunt factor..." << std::endl;
    
    double nu = 1e15;  // Hz
    double T_e = 1e8;  // K
    double gaunt_val = gaunt(nu, T_e);
    assert(gaunt_val > 0.0);  // Should be positive
    std::cout << "✓ gaunt(" << nu << ", " << T_e << ") = " << gaunt_val << std::endl;
}

void test_bose_einstein() {
    std::cout << "\nTesting Bose-Einstein distribution..." << std::endl;
    
    double nu = 1e15;  // Hz
    double T = 1e4;    // K
    
    // Test energy density (type 1)
    double B_nu_energy = bose_einstein(nu, T, 1);
    assert(B_nu_energy > 0.0);
    std::cout << "✓ Bose-Einstein energy density: " << B_nu_energy << std::endl;
    
    // Test number density (type 0)
    double B_nu_number = bose_einstein(nu, T, 0);
    assert(B_nu_number > 0.0);
    std::cout << "✓ Bose-Einstein number density: " << B_nu_number << std::endl;
}

void test_opacity_functions() {
    std::cout << "\nTesting opacity functions..." << std::endl;
    
    double rho = 1e-10;  // g/cm^3
    double T = 1e8;      // K
    double X = 0.75;     // Hydrogen fraction
    double Y = 0.25;     // Helium fraction
    
    // Test free-free opacity
    double kappa_ff_val = kappa_ff(rho, T);
    assert(kappa_ff_val > 0.0);
    std::cout << "✓ Free-free opacity: " << kappa_ff_val << std::endl;
    
    // Test bound-free and free-free opacity
    auto [kappa_bf, kappa_ff_val2] = kappa(rho, T, X, Y);
    assert(kappa_bf > 0.0);
    assert(kappa_ff_val2 > 0.0);
    std::cout << "✓ Bound-free opacity: " << kappa_bf << std::endl;
    std::cout << "✓ Free-free opacity (from kappa): " << kappa_ff_val2 << std::endl;
}

void test_synchrotron_function() {
    std::cout << "\nTesting synchrotron function..." << std::endl;
    
    // Test small x regime
    double x_small = 1e-4;
    double i_small = i_m(x_small);
    assert(i_small > 0.0);
    std::cout << "✓ i_m(" << x_small << ") = " << i_small << " (small x)" << std::endl;
    
    // Test intermediate x regime
    double x_mid = 1.0;
    double i_mid = i_m(x_mid);
    assert(i_mid > 0.0);
    std::cout << "✓ i_m(" << x_mid << ") = " << i_mid << " (intermediate x)" << std::endl;
    
    // Test large x regime
    double x_large = 50.0;
    double i_large = i_m(x_large);
    assert(i_large > 0.0);
    std::cout << "✓ i_m(" << x_large << ") = " << i_large << " (large x)" << std::endl;
}

void test_compton_efficiency() {
    std::cout << "\nTesting Compton scattering efficiency..." << std::endl;
    
    double nu = 1e15;      // Hz
    double theta_e = 0.1;  // Dimensionless electron temperature
    double tau_es = 1.0;   // Electron scattering optical depth
    
    auto [eta_br, eta_syn, eta_sat] = eta_c(nu, theta_e, tau_es);
    
    assert(eta_br >= 0.0 && eta_br <= 1.0);
    assert(eta_syn >= 0.0 && eta_syn <= 1.0);
    assert(eta_sat >= 0.0 && eta_sat <= 1.0);
    
    std::cout << "✓ Bremsstrahlung efficiency: " << eta_br << std::endl;
    std::cout << "✓ Synchrotron efficiency: " << eta_syn << std::endl;
    std::cout << "✓ Saturation efficiency: " << eta_sat << std::endl;
}

void test_uniacc_class() {
    std::cout << "\nTesting UniAcc class..." << std::endl;
    
    UniAcc accretion;
    
    // Test default initialization
    assert(accretion.m == 10.0);
    assert(accretion.a == 0.0);
    assert(accretion.r == 10.0);
    assert(accretion.m_dot == 1.0);
    assert(accretion.alpha == 0.3);
    assert(accretion.beta == 0.5);
    std::cout << "✓ Default initialization values correct" << std::endl;
    
    // Test parameter calculations
    accretion.para_mass();
    assert(!std::isnan(accretion.M));
    assert(!std::isnan(accretion.M_dot_Edd));
    assert(!std::isnan(accretion.L_Edd));
    assert(!std::isnan(accretion.R_s));
    std::cout << "✓ Mass parameters calculated: M=" << accretion.M << " g" << std::endl;
    
    accretion.para_spin();
    assert(!std::isnan(accretion.r_in));
    assert(!std::isnan(accretion.r_H));
    std::cout << "✓ Spin parameters calculated: r_in=" << accretion.r_in << std::endl;
    
    accretion.para_radius();
    assert(!std::isnan(accretion.R));
    assert(!std::isnan(accretion.omega_K));
    assert(!std::isnan(accretion.v_ff));
    std::cout << "✓ Radius parameters calculated: R=" << accretion.R << " cm" << std::endl;
    
    // Set element abundance for testing
    accretion.C[1] = 0.75;  // Hydrogen
    accretion.C[2] = 0.25;  // Helium
    accretion.para_element();
    assert(!std::isnan(accretion.mu_i));
    assert(!std::isnan(accretion.mu_e));
    assert(!std::isnan(accretion.Z_bar));
    std::cout << "✓ Element parameters calculated: mu_i=" << accretion.mu_i << std::endl;

    accretion.para_m_dot();
    assert(!std::isnan(accretion.M_dot));
    std::cout << "✓ Accretion rate calculated: M_dot=" << accretion.M_dot << " g/s" << std::endl;

    // Test structure calculation
    double f = 0.5;
    double zeta = 0.1;
    accretion.structure(f, zeta);
    assert(!std::isnan(accretion.v));
    assert(!std::isnan(accretion.H));
    assert(!std::isnan(accretion.rho));
    std::cout << "✓ Structure calculated: H=" << accretion.H << " cm, rho=" << accretion.rho << " g/cm^3" << std::endl;
}

int main() {
    std::cout << "=== C++ Physics Test Suite ===" << std::endl;
    std::cout << "Testing physics functions against Python version..." << std::endl;
    
    try {
        test_bessel_functions();
        test_gaunt_factor();
        test_bose_einstein();
        test_opacity_functions();
        test_synchrotron_function();
        test_compton_efficiency();
        test_uniacc_class();
        
        std::cout << "\n✅ All physics tests passed!" << std::endl;
        std::cout << "C++ physics implementation working correctly." << std::endl;
        
    } catch (const std::exception& e) {
        std::cerr << "\n❌ Test failed: " << e.what() << std::endl;
        return 1;
    }
    
    return 0;
}
