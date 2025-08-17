# UACCR: Unified Accretion C++ Solver

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Build Status](https://github.com/uaccr/uaccr-cpp/workflows/CI/badge.svg)](https://github.com/uaccr/uaccr-cpp/actions)
[![Language](https://img.shields.io/badge/language-C%2B%2B17-blue.svg)](https://isocpp.org/)

A high-performance C++ implementation of the **Unified Accretion** solver, providing a generalized solution for advection-dominated accretion flow (ADAF), standard disc, and slim disc models. This implementation is based on the research paper ["A generalized solution for advection-dominated accretion flow, standard disc, and slim disc"](https://arxiv.org/abs/2505.03583) (Liu et al. 2025, MNRAS).

## 🌟 Overview

This project implements a comprehensive accretion disc solver that can handle:
- **Shakura-Sunyaev thin disc (SSD)**
- **Shapiro-Lightman-Eardley solution (SLE)**
- **Slim disc models**
- **Advection-dominated accretion flow (ADAF)**

The solver provides a natural transition between different accretion regimes and can reproduce the S-curve in the mass accretion rate vs. surface density plane.

## 🎯 Key Features

- **🚀 High Performance**: Native C++ implementation with optimized algorithms
- **🔬 Scientific Accuracy**: Maintains exact numerical compatibility with reference implementations
- **📊 Complete Physics**: Includes entropy advection, radiation pressure, and photon trapping effects
- **🔄 Unified Framework**: Seamless transitions between different accretion regimes
- **⚡ Modern C++**: Built with C++17 standards and modern best practices
- **🧪 Thoroughly Tested**: Comprehensive unit tests and validation against analytical solutions

## 📁 Project Structure

```
cpp/
├── CMakeLists.txt          # Build configuration
├── README.md               # This file
├── build.sh               # Linux/WSL build script
├── build.bat              # Windows build script
├── include/                # Header files
│   ├── const.hpp          # Physical constants (exact replica of const.py)
│   ├── physics.hpp        # Core physics calculations (exact replica of physics.py)
│   ├── solver.hpp         # Numerical solvers (exact replica of solver.py)
│   ├── grid.hpp           # Grid generation utilities (exact replica of grid.py)
│   ├── data.hpp           # Data handling and I/O (exact replica of data.py)
│   └── initial.hpp        # Initial conditions (exact replica of initial.py)
├── src/                   # Source files
│   ├── const.cpp          # Physical constants implementation
│   ├── physics.cpp        # Core physics calculations
│   ├── solver.cpp         # Numerical solvers
│   ├── grid.cpp           # Grid generation utilities
│   ├── data.cpp           # Data handling and I/O
│   ├── initial.cpp        # Initial conditions
│   └── main.cpp           # Main entry point
└── tests/                 # Unit tests
    ├── test_const.cpp     # Constants validation tests
    ├── test_physics.cpp   # Physics functions tests
    ├── test_solver.cpp    # Solver algorithms tests
    └── test_grid.cpp      # Grid generation tests
```

## 🔧 Dependencies

### Required
- **CMake 3.16+**: Build system
- **C++17 compatible compiler**: g++ or clang++
- **Eigen3 library**: Linear algebra operations
- **Boost library**: Mathematical special functions (Bessel functions)

### Optional
- **Google Test**: For extended unit testing (auto-detected)

## 🚀 Building

### On WSL Ubuntu 24.04 (Recommended)

1. **Install dependencies:**
```bash
sudo apt update
sudo apt install cmake g++ clang++ libeigen3-dev libboost-all-dev
```

2. **Build using script:**
```bash
cd cpp
./build.sh
```

3. **Manual build:**
```bash
cd cpp
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j$(nproc)
```

### On Windows

1. **Install dependencies using vcpkg:**
```cmd
vcpkg install eigen3 boost
```

2. **Build using script:**
```cmd
cd cpp
build.bat
```

3. **Manual build:**
```cmd
cd cpp
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . --config Release
```

## ✅ Validation & Testing

### Unit Tests
```bash
cd build
./test_uaccr  # Run all unit tests
```

### Numerical Validation
The C++ implementation is validated through:
- **Constant verification**: All physical constants match Python values exactly
- **Function-level tests**: Each function produces identical results to Python
- **Integration tests**: Full solver runs produce identical outputs
- **Precision tests**: Numerical accuracy within machine precision

### Test Coverage
- ✅ Physical constants (const.hpp/cpp)
- ✅ Mathematical functions (bessel_order, bessel_ratio, gaunt, etc.)
- ✅ Physics calculations (UniAcc class methods)
- ✅ Opacity functions (kappa_ff, kappa, etc.)
- ✅ Synchrotron functions (i_m)
- ✅ Compton scattering (eta_c)
- ✅ Grid generation (grid_fixed)
- ✅ Solver algorithms (find_nu, find_f, etc.)

## 🎯 Implementation Details

### Exact Replicas Implemented

1. **Constants Module** (`const.hpp/cpp`)
   - All 119 atomic masses
   - Physical constants (c, h, G, m_e, m_p, etc.)
   - Astronomical constants (m_solar, r_solar, l_solar, etc.)
   - Mathematical constants (gamma_E, alpha_f, etc.)

2. **Physics Module** (`physics.hpp/cpp`)
   - `UniAcc` class with all methods
   - Bessel function utilities
   - Gaunt factor calculations
   - Opacity functions
   - Synchrotron functions
   - Compton scattering efficiency
   - Complete energy balance solver

3. **Solver Module** (`solver.hpp/cpp`)
   - Characteristic frequency finder (`find_nu`)
   - Solution branch finder (`find_f`)
   - Condensation model (`find_condensation`)
   - Luminosity solver (`find_luminosity`)

4. **Grid Module** (`grid.hpp/cpp`)
   - Fixed grid generation with multiple methods
   - Linear, logarithmic, and dual-logarithmic spacing

## 🔬 Numerical Accuracy

- **Machine precision**: All calculations maintain double precision
- **Algorithm fidelity**: Identical numerical methods to Python
- **Convergence criteria**: Same error tolerances and iteration limits
- **Special functions**: Boost implementation of Bessel functions

## 📊 Performance Benefits

- **Compilation**: Native machine code vs interpreted Python
- **Memory management**: Efficient C++ memory allocation
- **Vectorization**: Compiler optimizations for mathematical operations
- **No GIL**: True parallelization capabilities


## 📈 Future Enhancements

- [ ] OpenMP parallelization for multi-core performance
- [ ] CUDA acceleration for GPU computing
- [ ] MPI support for distributed computing
- [ ] Python bindings for hybrid workflows

## 🤝 Contributing

This implementation maintains strict compatibility with the Python version. Any modifications should:
1. Preserve exact numerical compatibility
2. Maintain identical function signatures
3. Pass all validation tests
4. Document any performance optimizations

## 📄 License

Same license as the original Python UACCR implementation.
