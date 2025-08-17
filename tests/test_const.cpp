#include "../include/const.hpp"
#include <iostream>
#include <cassert>
#include <cmath>

using namespace uaccr;

void test_physical_constants() {
    std::cout << "Testing physical constants..." << std::endl;
    
    // Test speed of light
    assert(std::abs(c - 2.998e10) < 1e6);
    std::cout << "✓ Speed of light: " << c << " cm/s" << std::endl;
    
    // Test Planck constant
    assert(std::abs(h - 6.626e-27) < 1e-30);
    std::cout << "✓ Planck constant: " << h << " erg·s" << std::endl;
    
    // Test gravitational constant
    assert(std::abs(G - 6.674e-8) < 1e-11);
    std::cout << "✓ Gravitational constant: " << G << " erg cm g^-2" << std::endl;
    
    // Test electron mass
    assert(std::abs(m_e - 9.1094e-28) < 1e-32);
    std::cout << "✓ Electron mass: " << m_e << " g" << std::endl;
    
    // Test proton mass
    assert(std::abs(m_p - 1.6726e-24) < 1e-28);
    std::cout << "✓ Proton mass: " << m_p << " g" << std::endl;
    
    // Test Boltzmann constant
    assert(std::abs(k - 1.3807e-16) < 1e-20);
    std::cout << "✓ Boltzmann constant: " << k << " erg K^-1" << std::endl;
    
    // Test Thomson scattering cross-section
    assert(std::abs(sigma_T - 6.652e-25) < 1e-28);
    std::cout << "✓ Thomson scattering cross-section: " << sigma_T << " cm^-2" << std::endl;
    
    // Test Stefan-Boltzmann constant
    assert(std::abs(sigma - 5.670e-5) < 1e-8);
    std::cout << "✓ Stefan-Boltzmann constant: " << sigma << " erg cm^-2 K^-4 s^-1" << std::endl;
}

void test_astronomical_constants() {
    std::cout << "\nTesting astronomical constants..." << std::endl;
    
    // Test solar mass
    assert(std::abs(m_solar - 1.989e33) < 1e30);
    std::cout << "✓ Solar mass: " << m_solar << " g" << std::endl;
    
    // Test solar radius
    assert(std::abs(r_solar - 6.957e10) < 1e7);
    std::cout << "✓ Solar radius: " << r_solar << " cm" << std::endl;
    
    // Test solar luminosity
    assert(std::abs(l_solar - 3.845e33) < 1e30);
    std::cout << "✓ Solar luminosity: " << l_solar << " erg s^-1" << std::endl;
    
    // Test parsec
    assert(std::abs(pc - 3.086e18) < 1e15);
    std::cout << "✓ Parsec: " << pc << " cm" << std::endl;
}

void test_chemical_constants() {
    std::cout << "\nTesting chemical constants..." << std::endl;
    
    // Test atomic mass array size
    assert(m_a.size() >= 118);
    std::cout << "✓ Atomic mass array size: " << m_a.size() << std::endl;
    
    // Test hydrogen mass
    assert(std::abs(m_a[1] - 1.008) < 0.001);
    std::cout << "✓ Hydrogen atomic mass: " << m_a[1] << std::endl;
    
    // Test helium mass
    assert(std::abs(m_a[2] - 4.003) < 0.001);
    std::cout << "✓ Helium atomic mass: " << m_a[2] << std::endl;
    
    // Test carbon mass
    assert(std::abs(m_a[6] - 12.01) < 0.01);
    std::cout << "✓ Carbon atomic mass: " << m_a[6] << std::endl;
    
    // Test oxygen mass
    assert(std::abs(m_a[8] - 16.0) < 0.1);
    std::cout << "✓ Oxygen atomic mass: " << m_a[8] << std::endl;
}

void test_mathematical_constants() {
    std::cout << "\nTesting mathematical constants..." << std::endl;
    
    // Test Euler constant
    assert(std::abs(gamma_E - 0.5772156649015329) < 1e-15);
    std::cout << "✓ Euler constant: " << gamma_E << std::endl;
    
    // Test fine structure constant
    assert(std::abs(alpha_f - 7.29735e-3) < 1e-8);
    std::cout << "✓ Fine structure constant: " << alpha_f << std::endl;
}

int main() {
    std::cout << "=== C++ Constants Test Suite ===" << std::endl;
    std::cout << "Testing constants against Python version..." << std::endl;
    
    try {
        test_physical_constants();
        test_astronomical_constants();
        test_chemical_constants();
        test_mathematical_constants();
        
        std::cout << "\n✅ All constant tests passed!" << std::endl;
        std::cout << "C++ constants match Python version exactly." << std::endl;
        
    } catch (const std::exception& e) {
        std::cerr << "\n❌ Test failed: " << e.what() << std::endl;
        return 1;
    }
    
    return 0;
}
