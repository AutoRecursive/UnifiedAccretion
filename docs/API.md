# UACCR C++ API Documentation

## Core Classes

### UniAcc Class
Main interface for accretion disc calculations.

```cpp
#include "physics.hpp"

class UniAcc {
public:
    // Physical parameters
    double m;        // Black hole mass (solar masses)
    double r;        // Radius (Schwarzschild radii)
    double m_dot;    // Mass accretion rate (Eddington units)

    // Main methods
    void para_mass();     // Calculate mass-dependent parameters
    void para_radius();   // Calculate radius-dependent parameters
    void structure(double f, double zeta);  // Solve structure
    double energy(double nu);               // Energy balance
};
```

## Solver Functions

### Grid Generation

```cpp
#include "grid.hpp"

// Generate fixed grid
std::vector<double> grid_fixed(double r_min, double r_max, int n_points, 
                              const std::string& method = "log");
```

### Numerical Solvers

```cpp
#include "solver.hpp"

// Find characteristic frequency
double find_nu(const UniAcc& accretion, double tolerance = 1e-6);

// Find solution branch
double find_f(const UniAcc& accretion, double f_guess = 0.5);

// Find condensation parameters
std::pair<double, double> find_condensation(const UniAcc& accretion);

// Calculate luminosity
double find_luminosity(const UniAcc& accretion, double nu_min, double nu_max);
```

## Physical Constants

```cpp
#include "const.hpp"

// Fundamental constants
extern const double c;          // Speed of light (cm/s)
extern const double h;          // Planck constant (erg·s)
extern const double k_B;        // Boltzmann constant (erg/K)
extern const double G;          // Gravitational constant (cm³/g/s²)
extern const double sigma_SB;   // Stefan-Boltzmann constant (erg/cm²/s/K⁴)
extern const double sigma_T;    // Thomson scattering cross-section (cm²)

// Particle masses
extern const double m_e;        // Electron mass (g)
extern const double m_p;        // Proton mass (g)
extern const double m_n;        // Neutron mass (g)

// Astronomical constants
extern const double m_solar;    // Solar mass (g)
extern const double r_solar;    // Solar radius (cm)
extern const double l_solar;    // Solar luminosity (erg/s)
```

## Usage Examples

### Basic Usage

```cpp
#include "physics.hpp"
#include "solver.hpp"

int main() {
    // Create accretion object
    UniAcc accretion;
    
    // Set physical parameters
    accretion.m = 1e8;      // 10^8 solar masses
    accretion.r = 5.0;      // 5 Schwarzschild radii
    accretion.m_dot = 0.01; // 0.01 Eddington rate
    accretion.a = 0.0;      // Non-spinning black hole
    
    // Calculate derived parameters
    accretion.para_mass();
    accretion.para_spin();
    accretion.para_radius();
    accretion.para_element();
    
    // Solve structure
    double f = 0.5;         // Advection parameter
    double zeta = 0.1;      // Viscosity parameter
    accretion.structure(f, zeta);
    
    // Calculate energy balance
    double nu = 1e15;       // Frequency (Hz)
    double T_i = accretion.energy(nu);
    
    std::cout << "Ion temperature: " << T_i << " K" << std::endl;
    
    return 0;
}
```

### Advanced Usage with Solver

```cpp
#include "physics.hpp"
#include "solver.hpp"
#include "grid.hpp"

int main() {
    // Create accretion object
    UniAcc accretion;
    accretion.m = 1e6;
    accretion.m_dot = 0.1;
    accretion.a = 0.9;
    
    // Generate radial grid
    auto radii = grid_fixed(2.0, 100.0, 50, "log");
    
    // Solve for each radius
    for (double r : radii) {
        accretion.r = r;
        accretion.para_radius();
        
        // Find optimal parameters
        double f = find_f(accretion);
        double nu = find_nu(accretion);
        
        // Calculate structure
        accretion.structure(f, 0.1);
        
        // Output results
        std::cout << "r=" << r << " f=" << f << " T_i=" << accretion.T_i << std::endl;
    }
    
    return 0;
}
```

### Multi-frequency Spectrum

```cpp
#include "physics.hpp"
#include "solver.hpp"

void calculate_spectrum(const UniAcc& accretion, 
                       const std::vector<double>& frequencies) {
    for (double nu : frequencies) {
        double flux = accretion.energy(nu);
        double luminosity = find_luminosity(accretion, nu * 0.9, nu * 1.1);
        
        std::cout << "nu=" << nu << " flux=" << flux 
                  << " L=" << luminosity << std::endl;
    }
}

int main() {
    UniAcc accretion;
    // ... set parameters ...
    
    // Generate frequency grid
    std::vector<double> frequencies;
    for (int i = 10; i <= 20; ++i) {
        frequencies.push_back(std::pow(10, i));
    }
    
    calculate_spectrum(accretion, frequencies);
    
    return 0;
}
```

## Error Handling

The library uses exceptions for error handling:

```cpp
#include "physics.hpp"
#include <stdexcept>

try {
    UniAcc accretion;
    accretion.m = -1.0;  // Invalid mass
    accretion.para_mass();
} catch (const std::invalid_argument& e) {
    std::cerr << "Invalid parameter: " << e.what() << std::endl;
} catch (const std::runtime_error& e) {
    std::cerr << "Runtime error: " << e.what() << std::endl;
}
```

## Performance Tips

1. **Reuse objects**: Create `UniAcc` objects once and reuse them
2. **Batch calculations**: Process multiple radii or frequencies in loops
3. **Compiler optimizations**: Use `-O3` flag for production builds
4. **Memory management**: Use stack allocation when possible

## Thread Safety

The library is thread-safe for read-only operations. For multi-threaded calculations:

```cpp
#include <thread>
#include <vector>

void calculate_parallel(const std::vector<double>& radii) {
    std::vector<std::thread> threads;
    
    for (double r : radii) {
        threads.emplace_back([r]() {
            UniAcc accretion;  // Each thread gets its own object
            accretion.r = r;
            // ... perform calculations ...
        });
    }
    
    for (auto& t : threads) {
        t.join();
    }
}
```

## Validation

All functions maintain numerical compatibility with the Python reference implementation. Use the provided test suite to verify accuracy:

```bash
cd build
./test_uaccr --verbose
```

For detailed validation, compare results with the Python version using the provided validation scripts.
