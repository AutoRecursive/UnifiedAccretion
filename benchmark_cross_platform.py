#!/usr/bin/env python3
"""
Cross-platform Numerical Validation and Performance Benchmark
Compare Python (Windows/conda) and C++ (WSL) implementations
"""

import subprocess
import time
import json
import os
import sys

def run_python_benchmark_windows():
    """Run Python benchmark using Windows cmd + conda activate sci"""
    print("=== Running Python Benchmark (Windows + Conda) ===")
    
    # Create Python benchmark script
    python_script = '''
import sys
import time
import json
sys.path.append('.')

# Import modules
from const import c, h, G, m_e, m_p, k, sigma_T, sigma, m_solar, gamma_E
from physics import UniAcc, bessel_order, bessel_ratio, gaunt, bose_einstein
from grid import grid_fixed

results = {}

# Test constants
print("Testing constants...")
results['constants'] = {
    'c': c,
    'h': h, 
    'G': G,
    'm_e': m_e,
    'm_p': m_p,
    'k': k,
    'sigma_T': sigma_T,
    'sigma': sigma,
    'm_solar': m_solar,
    'gamma_E': gamma_E
}

# Test grid generation
print("Testing grid generation...")
start_time = time.time()
grid_lin = grid_fixed(0.0, 10.0, 11, 'line')
grid_log = grid_fixed(1e-3, 1.0, 10, 'log') 
grid_dual = grid_fixed(1e-10, 1.0, 200, 'dual_log', 1e-15)
grid_time = time.time() - start_time

results['grid'] = {
    'linear_size': len(grid_lin),
    'linear_first': grid_lin[0],
    'linear_last': grid_lin[-1],
    'log_size': len(grid_log),
    'log_first': grid_log[0],
    'log_last': grid_log[-1],
    'dual_size': len(grid_dual),
    'dual_first': grid_dual[0],
    'dual_last': grid_dual[-1],
    'time': grid_time
}

# Test mathematical functions
print("Testing mathematical functions...")
start_time = time.time()
bessel_ord = bessel_order(2.0, 1)
bessel_rat = bessel_ratio(0.1, 0.2, 1e-200)
gaunt_val = gaunt(1e15, 1e8)
bose_val = bose_einstein(1e15, 1e4, 1)
math_time = time.time() - start_time

results['math'] = {
    'bessel_order': bessel_ord,
    'bessel_ratio': bessel_rat,
    'gaunt': gaunt_val,
    'bose_einstein': bose_val,
    'time': math_time
}

# Test UniAcc class
print("Testing UniAcc class...")
start_time = time.time()

accretion = UniAcc()
accretion.m = 1e8
accretion.r = 5.0
accretion.m_dot = 0.01
accretion.alpha = 0.1
accretion.beta = 0.5
accretion.C[1] = 0.75  # Hydrogen
accretion.C[2] = 0.25  # Helium

accretion.para_mass()
accretion.para_spin()
accretion.para_radius()
accretion.para_element()
accretion.para_m_dot()

f = 0.5
zeta = 0.1
accretion.structure(f, zeta)

uniacc_time = time.time() - start_time

results['uniacc'] = {
    'M': float(accretion.M),
    'R_s': float(accretion.R_s),
    'L_Edd': float(accretion.L_Edd),
    'r_in': float(accretion.r_in),
    'mu_i': float(accretion.mu_i),
    'mu_e': float(accretion.mu_e),
    'Z_bar': float(accretion.Z_bar),
    'v': float(accretion.v),
    'omega': float(accretion.omega),
    'H': float(accretion.H),
    'rho': float(accretion.rho) if not str(accretion.rho) == 'nan' else 'nan',
    'time': uniacc_time
}

# Total time
results['total_time'] = results['grid']['time'] + results['math']['time'] + results['uniacc']['time']

# Output results as JSON
print("RESULTS_START")
print(json.dumps(results, indent=2))
print("RESULTS_END")

print(f"Python benchmark completed in {results['total_time']:.6f} seconds")
'''
    
    # Write Python script to parent directory
    script_path = '../python_benchmark.py'
    with open(script_path, 'w') as f:
        f.write(python_script)
    
    try:
        # Run Python script using conda
        cmd = 'conda activate sci && python python_benchmark.py'
        result = subprocess.run(
            cmd,
            shell=True,
            cwd='..', 
            capture_output=True,
            text=True,
            timeout=120
        )
        
        if result.returncode != 0:
            print(f"❌ Python benchmark failed: {result.stderr}")
            return None
        
        # Parse JSON results from output
        output = result.stdout
        start_marker = "RESULTS_START"
        end_marker = "RESULTS_END"
        
        start_idx = output.find(start_marker)
        end_idx = output.find(end_marker)
        
        if start_idx == -1 or end_idx == -1:
            print("❌ Could not find results in Python output")
            print("Output:", output)
            return None
        
        json_str = output[start_idx + len(start_marker):end_idx].strip()
        results = json.loads(json_str)
        
        print(f"✓ Python benchmark completed in {results['total_time']:.6f} seconds")
        return results
        
    except subprocess.TimeoutExpired:
        print("❌ Python benchmark timed out")
        return None
    except json.JSONDecodeError as e:
        print(f"❌ Failed to parse Python results: {e}")
        return None
    except Exception as e:
        print(f"❌ Python benchmark failed: {e}")
        return None
    finally:
        # Clean up
        if os.path.exists(script_path):
            os.remove(script_path)

def run_cpp_benchmark_wsl():
    """Run C++ benchmark using WSL"""
    print("\n=== Running C++ Benchmark (WSL) ===")
    
    # Create C++ benchmark program
    cpp_benchmark_code = '''
#include "../include/const.hpp"
#include "../include/physics.hpp"
#include "../include/grid.hpp"
#include <iostream>
#include <chrono>
#include <iomanip>
#include <cmath>

using namespace uaccr;

int main() {
    auto start_total = std::chrono::high_resolution_clock::now();
    
    std::cout << std::fixed << std::setprecision(15);
    
    // Test constants
    std::cout << "{\\"constants\\": {" << std::endl;
    std::cout << "\\"c\\": " << c << "," << std::endl;
    std::cout << "\\"h\\": " << h << "," << std::endl;
    std::cout << "\\"G\\": " << G << "," << std::endl;
    std::cout << "\\"m_e\\": " << m_e << "," << std::endl;
    std::cout << "\\"m_p\\": " << m_p << "," << std::endl;
    std::cout << "\\"k\\": " << k << "," << std::endl;
    std::cout << "\\"sigma_T\\": " << sigma_T << "," << std::endl;
    std::cout << "\\"sigma\\": " << sigma << "," << std::endl;
    std::cout << "\\"m_solar\\": " << m_solar << "," << std::endl;
    std::cout << "\\"gamma_E\\": " << gamma_E << std::endl;
    std::cout << "}," << std::endl;
    
    // Test grid generation
    auto start_grid = std::chrono::high_resolution_clock::now();
    auto grid_lin = grid_fixed(0.0, 10.0, 11, "line");
    auto grid_log = grid_fixed(1e-3, 1.0, 10, "log");
    auto grid_dual = grid_fixed(1e-10, 1.0, 200, "dual_log", 1e-15);
    auto end_grid = std::chrono::high_resolution_clock::now();
    double grid_time = std::chrono::duration<double>(end_grid - start_grid).count();
    
    std::cout << "\\"grid\\": {" << std::endl;
    std::cout << "\\"linear_size\\": " << grid_lin.size() << "," << std::endl;
    std::cout << "\\"linear_first\\": " << grid_lin[0] << "," << std::endl;
    std::cout << "\\"linear_last\\": " << grid_lin.back() << "," << std::endl;
    std::cout << "\\"log_size\\": " << grid_log.size() << "," << std::endl;
    std::cout << "\\"log_first\\": " << grid_log[0] << "," << std::endl;
    std::cout << "\\"log_last\\": " << grid_log.back() << "," << std::endl;
    std::cout << "\\"dual_size\\": " << grid_dual.size() << "," << std::endl;
    std::cout << "\\"dual_first\\": " << grid_dual[0] << "," << std::endl;
    std::cout << "\\"dual_last\\": " << grid_dual.back() << "," << std::endl;
    std::cout << "\\"time\\": " << grid_time << std::endl;
    std::cout << "}," << std::endl;
    
    // Test mathematical functions
    auto start_math = std::chrono::high_resolution_clock::now();
    double bessel_ord = bessel_order(2.0, 1);
    double bessel_rat = bessel_ratio(0.1, 0.2, 1e-200);
    double gaunt_val = gaunt(1e15, 1e8);
    double bose_val = bose_einstein(1e15, 1e4, 1);
    auto end_math = std::chrono::high_resolution_clock::now();
    double math_time = std::chrono::duration<double>(end_math - start_math).count();
    
    std::cout << "\\"math\\": {" << std::endl;
    std::cout << "\\"bessel_order\\": " << bessel_ord << "," << std::endl;
    std::cout << "\\"bessel_ratio\\": " << bessel_rat << "," << std::endl;
    std::cout << "\\"gaunt\\": " << gaunt_val << "," << std::endl;
    std::cout << "\\"bose_einstein\\": " << bose_val << "," << std::endl;
    std::cout << "\\"time\\": " << math_time << std::endl;
    std::cout << "}," << std::endl;
    
    // Test UniAcc class
    auto start_uniacc = std::chrono::high_resolution_clock::now();
    
    UniAcc accretion;
    accretion.m = 1e8;
    accretion.r = 5.0;
    accretion.m_dot = 0.01;
    accretion.alpha = 0.1;
    accretion.beta = 0.5;
    accretion.C[1] = 0.75;  // Hydrogen
    accretion.C[2] = 0.25;  // Helium
    
    accretion.para_mass();
    accretion.para_spin();
    accretion.para_radius();
    accretion.para_element();
    accretion.para_m_dot();
    
    double f = 0.5;
    double zeta = 0.1;
    accretion.structure(f, zeta);
    
    auto end_uniacc = std::chrono::high_resolution_clock::now();
    double uniacc_time = std::chrono::duration<double>(end_uniacc - start_uniacc).count();
    
    std::cout << "\\"uniacc\\": {" << std::endl;
    std::cout << "\\"M\\": " << accretion.M << "," << std::endl;
    std::cout << "\\"R_s\\": " << accretion.R_s << "," << std::endl;
    std::cout << "\\"L_Edd\\": " << accretion.L_Edd << "," << std::endl;
    std::cout << "\\"r_in\\": " << accretion.r_in << "," << std::endl;
    std::cout << "\\"mu_i\\": " << accretion.mu_i << "," << std::endl;
    std::cout << "\\"mu_e\\": " << accretion.mu_e << "," << std::endl;
    std::cout << "\\"Z_bar\\": " << accretion.Z_bar << "," << std::endl;
    std::cout << "\\"v\\": " << accretion.v << "," << std::endl;
    std::cout << "\\"omega\\": " << accretion.omega << "," << std::endl;
    std::cout << "\\"H\\": " << accretion.H << "," << std::endl;
    if (std::isnan(accretion.rho)) {
        std::cout << "\\"rho\\": \\"nan\\"," << std::endl;
    } else {
        std::cout << "\\"rho\\": " << accretion.rho << "," << std::endl;
    }
    std::cout << "\\"time\\": " << uniacc_time << std::endl;
    std::cout << "}," << std::endl;
    
    auto end_total = std::chrono::high_resolution_clock::now();
    double total_time = std::chrono::duration<double>(end_total - start_total).count();
    std::cout << "\\"total_time\\": " << total_time << std::endl;
    std::cout << "}" << std::endl;
    
    return 0;
}
'''
    
    try:
        # Write and compile C++ benchmark in WSL
        wsl_cmd = f'''
cd '/mnt/c/Users/DELL/Desktop/New folder/Uaccr/Uaccr/cpp/build' && 
cat > benchmark_cross.cpp << 'EOF'
{cpp_benchmark_code}
EOF
'''
        
        result = subprocess.run(
            f'wsl -d Ubuntu-24.04 -- bash -c "{wsl_cmd}"',
            shell=True,
            capture_output=True,
            text=True,
            timeout=30
        )
        
        if result.returncode != 0:
            print(f"❌ Failed to create C++ benchmark: {result.stderr}")
            return None
        
        # Compile in WSL
        compile_cmd = '''
cd '/mnt/c/Users/DELL/Desktop/New folder/Uaccr/Uaccr/cpp/build' && 
g++ -std=c++17 -O3 -I../include benchmark_cross.cpp ../src/const.cpp ../src/physics.cpp ../src/grid.cpp ../src/solver.cpp -lboost_math_c99 -o benchmark_cross
'''
        
        result = subprocess.run(
            f'wsl -d Ubuntu-24.04 -- bash -c "{compile_cmd}"',
            shell=True,
            capture_output=True,
            text=True,
            timeout=60
        )
        
        if result.returncode != 0:
            print(f"❌ C++ compilation failed: {result.stderr}")
            return None
        
        # Run benchmark in WSL
        run_cmd = "cd '/mnt/c/Users/DELL/Desktop/New folder/Uaccr/Uaccr/cpp/build' && ./benchmark_cross"
        
        result = subprocess.run(
            f'wsl -d Ubuntu-24.04 -- bash -c "{run_cmd}"',
            shell=True,
            capture_output=True,
            text=True,
            timeout=30
        )
        
        if result.returncode != 0:
            print(f"❌ C++ benchmark failed: {result.stderr}")
            return None
        
        # Parse JSON output
        try:
            results = json.loads(result.stdout)
            print(f"✓ C++ benchmark completed in {results['total_time']:.6f} seconds")
            return results
        except json.JSONDecodeError as e:
            print(f"❌ Failed to parse C++ results: {e}")
            print("Output:", result.stdout)
            return None
        
    except subprocess.TimeoutExpired:
        print("❌ C++ benchmark timed out")
        return None
    except Exception as e:
        print(f"❌ C++ benchmark failed: {e}")
        return None

def compare_results(py_results, cpp_results):
    """Compare Python and C++ results for numerical accuracy"""
    print("\n=== Numerical Accuracy Comparison ===")
    
    if not py_results or not cpp_results:
        print("❌ Cannot compare - missing results")
        return False
    
    def relative_error(a, b):
        """Calculate relative error between two values"""
        if isinstance(a, str) or isinstance(b, str):
            return 0.0 if a == b else float('inf')
        if abs(a) < 1e-100 and abs(b) < 1e-100:
            return 0.0
        return abs(a - b) / max(abs(a), abs(b))
    
    all_passed = True
    tolerance = 1e-12  # Numerical tolerance
    
    # Compare constants
    print("\nConstants comparison:")
    for key in py_results['constants']:
        if key in cpp_results['constants']:
            py_val = py_results['constants'][key]
            cpp_val = cpp_results['constants'][key]
            rel_err = relative_error(py_val, cpp_val)
            
            if rel_err < tolerance:
                print(f"  ✓ {key}: {rel_err:.2e} relative error")
            else:
                print(f"  ❌ {key}: {rel_err:.2e} relative error (FAILED)")
                print(f"    Python: {py_val}")
                print(f"    C++:    {cpp_val}")
                all_passed = False
    
    # Compare grid results
    print("\nGrid generation comparison:")
    grid_keys = ['linear_size', 'linear_first', 'linear_last', 
                 'log_size', 'log_first', 'log_last',
                 'dual_size', 'dual_first', 'dual_last']
    
    for key in grid_keys:
        if key in py_results['grid'] and key in cpp_results['grid']:
            py_val = py_results['grid'][key]
            cpp_val = cpp_results['grid'][key]
            
            if 'size' in key:
                # Exact match for sizes
                if py_val == cpp_val:
                    print(f"  ✓ {key}: {py_val} == {cpp_val}")
                else:
                    print(f"  ❌ {key}: {py_val} != {cpp_val} (FAILED)")
                    all_passed = False
            else:
                # Relative error for values
                rel_err = relative_error(py_val, cpp_val)
                if rel_err < tolerance:
                    print(f"  ✓ {key}: {rel_err:.2e} relative error")
                else:
                    print(f"  ❌ {key}: {rel_err:.2e} relative error (FAILED)")
                    all_passed = False
    
    # Compare mathematical functions
    print("\nMathematical functions comparison:")
    math_keys = ['bessel_order', 'bessel_ratio', 'gaunt', 'bose_einstein']
    
    for key in math_keys:
        if key in py_results['math'] and key in cpp_results['math']:
            py_val = py_results['math'][key]
            cpp_val = cpp_results['math'][key]
            rel_err = relative_error(py_val, cpp_val)
            
            if rel_err < tolerance:
                print(f"  ✓ {key}: {rel_err:.2e} relative error")
            else:
                print(f"  ❌ {key}: {rel_err:.2e} relative error (FAILED)")
                print(f"    Python: {py_val}")
                print(f"    C++:    {cpp_val}")
                all_passed = False
    
    # Compare UniAcc results
    print("\nUniAcc class comparison:")
    uniacc_keys = ['M', 'R_s', 'L_Edd', 'r_in', 'mu_i', 'mu_e', 'Z_bar', 'v', 'omega', 'H', 'rho']
    
    for key in uniacc_keys:
        if key in py_results['uniacc'] and key in cpp_results['uniacc']:
            py_val = py_results['uniacc'][key]
            cpp_val = cpp_results['uniacc'][key]
            
            # Handle NaN values
            if py_val == 'nan' or cpp_val == 'nan':
                if py_val == 'nan' and cpp_val == 'nan':
                    print(f"  ✓ {key}: both NaN")
                else:
                    print(f"  ❌ {key}: NaN mismatch (FAILED)")
                    all_passed = False
                continue
            
            rel_err = relative_error(py_val, cpp_val)
            if rel_err < tolerance:
                print(f"  ✓ {key}: {rel_err:.2e} relative error")
            else:
                print(f"  ❌ {key}: {rel_err:.2e} relative error (FAILED)")
                print(f"    Python: {py_val}")
                print(f"    C++:    {cpp_val}")
                all_passed = False
    
    return all_passed

def calculate_speedup(py_results, cpp_results):
    """Calculate performance speedup"""
    print("\n=== Performance Analysis ===")
    
    if not py_results or not cpp_results:
        print("❌ Cannot calculate speedup - missing results")
        return
    
    py_time = py_results['total_time']
    cpp_time = cpp_results['total_time']
    speedup = py_time / cpp_time
    
    print(f"Python total time:  {py_time:.6f} seconds")
    print(f"C++ total time:     {cpp_time:.6f} seconds")
    print(f"Speedup factor:     {speedup:.2f}x")
    
    # Detailed breakdown
    print("\nDetailed timing breakdown:")
    
    sections = ['grid', 'math', 'uniacc']
    for section in sections:
        if section in py_results and section in cpp_results:
            py_t = py_results[section].get('time', 0)
            cpp_t = cpp_results[section].get('time', 0)
            if cpp_t > 0:
                section_speedup = py_t / cpp_t
                print(f"  {section.capitalize()}: {py_t:.6f}s → {cpp_t:.6f}s ({section_speedup:.2f}x)")
    
    # Performance analysis
    print(f"\nPerformance Summary:")
    if speedup > 10:
        print(f"🚀 Excellent speedup: {speedup:.1f}x faster")
    elif speedup > 5:
        print(f"🚀 Great speedup: {speedup:.1f}x faster")
    elif speedup > 2:
        print(f"✅ Good speedup: {speedup:.1f}x faster")
    elif speedup > 1:
        print(f"✅ Modest speedup: {speedup:.1f}x faster")
    else:
        print(f"⚠️  C++ slower: {1/speedup:.1f}x slower")

def main():
    """Main benchmark function"""
    print("UACCR Cross-Platform Numerical Validation & Performance Benchmark")
    print("=" * 70)
    print("Python: Windows + conda activate sci")
    print("C++:    WSL Ubuntu 24.04")
    print("=" * 70)
    
    # Run benchmarks
    py_results = run_python_benchmark_windows()
    cpp_results = run_cpp_benchmark_wsl()
    
    # Compare results
    if py_results and cpp_results:
        accuracy_passed = compare_results(py_results, cpp_results)
        calculate_speedup(py_results, cpp_results)
        
        print("\n" + "=" * 70)
        if accuracy_passed:
            print("🎉 VALIDATION SUCCESSFUL!")
            print("✅ Numerical accuracy: PASSED")
            print("✅ Performance benchmark: COMPLETED")
            print("\nConclusion: C++ implementation is numerically identical to Python")
            print("Ready for production use as a high-performance replacement!")
        else:
            print("❌ VALIDATION FAILED!")
            print("❌ Numerical accuracy: FAILED")
            print("Some values differ beyond acceptable tolerance")
            return 1
    else:
        print("❌ Benchmark incomplete - check error messages above")
        return 1
    
    return 0

if __name__ == "__main__":
    sys.exit(main())
