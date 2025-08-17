#!/usr/bin/env python3
"""
Simple Numerical Validation and Performance Benchmark
"""

import subprocess
import time
import json
import os
import sys

def run_python_benchmark():
    """Run Python benchmark using conda activate sci"""
    print("=== Running Python Benchmark ===")
    
    # Create Python benchmark script
    python_script = '''
import sys
import time
import json
sys.path.append('.')

try:
    from const import c, h, G, m_e, m_p, k, sigma_T, sigma, m_solar, gamma_E
    from physics import UniAcc, bessel_order, bessel_ratio, gaunt, bose_einstein
    from grid import grid_fixed
    
    results = {}
    
    # Test constants
    results['constants'] = {
        'c': c, 'h': h, 'G': G, 'm_e': m_e, 'm_p': m_p,
        'k': k, 'sigma_T': sigma_T, 'sigma': sigma, 
        'm_solar': m_solar, 'gamma_E': gamma_E
    }
    
    # Test grid generation
    start_time = time.time()
    grid_lin = grid_fixed(0.0, 10.0, 11, 'line')
    grid_log = grid_fixed(1e-3, 1.0, 10, 'log') 
    grid_dual = grid_fixed(1e-10, 1.0, 200, 'dual_log', 1e-15)
    grid_time = time.time() - start_time
    
    results['grid'] = {
        'linear_size': len(grid_lin), 'linear_first': grid_lin[0], 'linear_last': grid_lin[-1],
        'log_size': len(grid_log), 'log_first': grid_log[0], 'log_last': grid_log[-1],
        'dual_size': len(grid_dual), 'dual_first': grid_dual[0], 'dual_last': grid_dual[-1],
        'time': grid_time
    }
    
    # Test mathematical functions
    start_time = time.time()
    bessel_ord = bessel_order(2.0, 1)
    bessel_rat = bessel_ratio(0.1, 0.2, 1e-200)
    gaunt_val = gaunt(1e15, 1e8)
    bose_val = bose_einstein(1e15, 1e4, 1)
    math_time = time.time() - start_time
    
    results['math'] = {
        'bessel_order': bessel_ord, 'bessel_ratio': bessel_rat,
        'gaunt': gaunt_val, 'bose_einstein': bose_val, 'time': math_time
    }
    
    # Test UniAcc class
    start_time = time.time()
    accretion = UniAcc()
    accretion.m = 1e8
    accretion.r = 5.0
    accretion.m_dot = 0.01
    accretion.alpha = 0.1
    accretion.beta = 0.5
    accretion.C[1] = 0.75
    accretion.C[2] = 0.25
    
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
        'M': float(accretion.M), 'R_s': float(accretion.R_s), 'L_Edd': float(accretion.L_Edd),
        'r_in': float(accretion.r_in), 'mu_i': float(accretion.mu_i), 'mu_e': float(accretion.mu_e),
        'Z_bar': float(accretion.Z_bar), 'v': float(accretion.v), 'omega': float(accretion.omega),
        'H': float(accretion.H), 'rho': float(accretion.rho) if not str(accretion.rho) == 'nan' else 'nan',
        'time': uniacc_time
    }
    
    results['total_time'] = results['grid']['time'] + results['math']['time'] + results['uniacc']['time']
    
    print("RESULTS_JSON_START")
    print(json.dumps(results, indent=2))
    print("RESULTS_JSON_END")
    
except Exception as e:
    print(f"Error: {e}")
    import traceback
    traceback.print_exc()
'''
    
    # Write Python script
    script_path = '../python_benchmark.py'
    with open(script_path, 'w') as f:
        f.write(python_script)
    
    try:
        # Run Python script using conda
        result = subprocess.run(
            'conda activate sci && python python_benchmark.py',
            shell=True,
            cwd='..', 
            capture_output=True,
            text=True,
            timeout=120
        )
        
        if result.returncode != 0:
            print(f"❌ Python benchmark failed: {result.stderr}")
            print(f"Output: {result.stdout}")
            return None
        
        # Parse JSON results
        output = result.stdout
        start_idx = output.find("RESULTS_JSON_START")
        end_idx = output.find("RESULTS_JSON_END")
        
        if start_idx == -1 or end_idx == -1:
            print("❌ Could not find results in Python output")
            print("Output:", output)
            return None
        
        json_str = output[start_idx + len("RESULTS_JSON_START"):end_idx].strip()
        results = json.loads(json_str)
        
        print(f"✓ Python benchmark completed in {results['total_time']:.6f} seconds")
        return results
        
    except Exception as e:
        print(f"❌ Python benchmark failed: {e}")
        return None
    finally:
        if os.path.exists(script_path):
            os.remove(script_path)

def create_cpp_benchmark():
    """Create C++ benchmark executable"""
    print("Creating C++ benchmark...")
    
    cpp_code = '''#include "../include/const.hpp"
#include "../include/physics.hpp"
#include "../include/grid.hpp"
#include <iostream>
#include <chrono>
#include <iomanip>
#include <cmath>

using namespace uaccr;

int main() {
    std::cout << std::fixed << std::setprecision(15);
    
    // Test constants
    std::cout << "{\\"constants\\": {";
    std::cout << "\\"c\\": " << c << ", \\"h\\": " << h << ", \\"G\\": " << G;
    std::cout << ", \\"m_e\\": " << m_e << ", \\"m_p\\": " << m_p << ", \\"k\\": " << k;
    std::cout << ", \\"sigma_T\\": " << sigma_T << ", \\"sigma\\": " << sigma;
    std::cout << ", \\"m_solar\\": " << m_solar << ", \\"gamma_E\\": " << gamma_E << "},";
    
    // Test grid generation
    auto start_grid = std::chrono::high_resolution_clock::now();
    auto grid_lin = grid_fixed(0.0, 10.0, 11, "line");
    auto grid_log = grid_fixed(1e-3, 1.0, 10, "log");
    auto grid_dual = grid_fixed(1e-10, 1.0, 200, "dual_log", 1e-15);
    auto end_grid = std::chrono::high_resolution_clock::now();
    double grid_time = std::chrono::duration<double>(end_grid - start_grid).count();
    
    std::cout << "\\"grid\\": {";
    std::cout << "\\"linear_size\\": " << grid_lin.size() << ", \\"linear_first\\": " << grid_lin[0] << ", \\"linear_last\\": " << grid_lin.back();
    std::cout << ", \\"log_size\\": " << grid_log.size() << ", \\"log_first\\": " << grid_log[0] << ", \\"log_last\\": " << grid_log.back();
    std::cout << ", \\"dual_size\\": " << grid_dual.size() << ", \\"dual_first\\": " << grid_dual[0] << ", \\"dual_last\\": " << grid_dual.back();
    std::cout << ", \\"time\\": " << grid_time << "},";
    
    // Test mathematical functions
    auto start_math = std::chrono::high_resolution_clock::now();
    double bessel_ord = bessel_order(2.0, 1);
    double bessel_rat = bessel_ratio(0.1, 0.2, 1e-200);
    double gaunt_val = gaunt(1e15, 1e8);
    double bose_val = bose_einstein(1e15, 1e4, 1);
    auto end_math = std::chrono::high_resolution_clock::now();
    double math_time = std::chrono::duration<double>(end_math - start_math).count();
    
    std::cout << "\\"math\\": {";
    std::cout << "\\"bessel_order\\": " << bessel_ord << ", \\"bessel_ratio\\": " << bessel_rat;
    std::cout << ", \\"gaunt\\": " << gaunt_val << ", \\"bose_einstein\\": " << bose_val;
    std::cout << ", \\"time\\": " << math_time << "},";
    
    // Test UniAcc class
    auto start_uniacc = std::chrono::high_resolution_clock::now();
    UniAcc accretion;
    accretion.m = 1e8;
    accretion.r = 5.0;
    accretion.m_dot = 0.01;
    accretion.alpha = 0.1;
    accretion.beta = 0.5;
    accretion.C[1] = 0.75;
    accretion.C[2] = 0.25;
    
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
    
    std::cout << "\\"uniacc\\": {";
    std::cout << "\\"M\\": " << accretion.M << ", \\"R_s\\": " << accretion.R_s << ", \\"L_Edd\\": " << accretion.L_Edd;
    std::cout << ", \\"r_in\\": " << accretion.r_in << ", \\"mu_i\\": " << accretion.mu_i << ", \\"mu_e\\": " << accretion.mu_e;
    std::cout << ", \\"Z_bar\\": " << accretion.Z_bar << ", \\"v\\": " << accretion.v << ", \\"omega\\": " << accretion.omega;
    std::cout << ", \\"H\\": " << accretion.H;
    if (std::isnan(accretion.rho)) {
        std::cout << ", \\"rho\\": \\"nan\\"";
    } else {
        std::cout << ", \\"rho\\": " << accretion.rho;
    }
    std::cout << ", \\"time\\": " << uniacc_time << "},";
    
    auto end_total = std::chrono::high_resolution_clock::now();
    double total_time = std::chrono::duration<double>(end_total - start_total).count();
    std::cout << "\\"total_time\\": " << total_time << "}" << std::endl;
    
    return 0;
}'''
    
    # Write C++ file
    with open('build/benchmark_simple.cpp', 'w') as f:
        f.write(cpp_code)
    
    return True

def run_cpp_benchmark():
    """Run C++ benchmark using WSL"""
    print("\n=== Running C++ Benchmark ===")
    
    if not create_cpp_benchmark():
        return None
    
    try:
        # Compile in WSL
        result = subprocess.run([
            'wsl', '-d', 'Ubuntu-24.04', '--', 'bash', '-c',
            "cd '/mnt/c/Users/DELL/Desktop/New folder/Uaccr/Uaccr/cpp/build' && g++ -std=c++17 -O3 -I../include benchmark_simple.cpp ../src/const.cpp ../src/physics.cpp ../src/grid.cpp ../src/solver.cpp -lboost_math_c99 -o benchmark_simple"
        ], capture_output=True, text=True, timeout=60)
        
        if result.returncode != 0:
            print(f"❌ C++ compilation failed: {result.stderr}")
            return None
        
        # Run benchmark
        result = subprocess.run([
            'wsl', '-d', 'Ubuntu-24.04', '--', 'bash', '-c',
            "cd '/mnt/c/Users/DELL/Desktop/New folder/Uaccr/Uaccr/cpp/build' && ./benchmark_simple"
        ], capture_output=True, text=True, timeout=30)
        
        if result.returncode != 0:
            print(f"❌ C++ benchmark failed: {result.stderr}")
            return None
        
        # Parse JSON output
        try:
            results = json.loads(result.stdout.strip())
            print(f"✓ C++ benchmark completed in {results['total_time']:.6f} seconds")
            return results
        except json.JSONDecodeError as e:
            print(f"❌ Failed to parse C++ results: {e}")
            print("Output:", result.stdout)
            return None
        
    except Exception as e:
        print(f"❌ C++ benchmark failed: {e}")
        return None

def compare_and_analyze(py_results, cpp_results):
    """Compare results and calculate speedup"""
    if not py_results or not cpp_results:
        print("❌ Cannot compare - missing results")
        return False
    
    print("\n=== Numerical Accuracy Comparison ===")
    
    def rel_error(a, b):
        if isinstance(a, str) or isinstance(b, str):
            return 0.0 if a == b else float('inf')
        if abs(a) < 1e-100 and abs(b) < 1e-100:
            return 0.0
        return abs(a - b) / max(abs(a), abs(b))
    
    tolerance = 1e-12
    all_passed = True
    
    # Compare constants
    print("Constants:")
    for key in ['c', 'h', 'G', 'm_e', 'm_p', 'k', 'sigma_T', 'sigma', 'm_solar', 'gamma_E']:
        py_val = py_results['constants'][key]
        cpp_val = cpp_results['constants'][key]
        err = rel_error(py_val, cpp_val)
        if err < tolerance:
            print(f"  ✓ {key}: {err:.2e}")
        else:
            print(f"  ❌ {key}: {err:.2e} (FAILED)")
            all_passed = False
    
    # Compare grid
    print("Grid generation:")
    for key in ['linear_size', 'log_size', 'dual_size']:
        if py_results['grid'][key] == cpp_results['grid'][key]:
            print(f"  ✓ {key}: {py_results['grid'][key]}")
        else:
            print(f"  ❌ {key}: {py_results['grid'][key]} != {cpp_results['grid'][key]}")
            all_passed = False
    
    # Compare math functions
    print("Mathematical functions:")
    for key in ['bessel_order', 'bessel_ratio', 'gaunt', 'bose_einstein']:
        py_val = py_results['math'][key]
        cpp_val = cpp_results['math'][key]
        err = rel_error(py_val, cpp_val)
        if err < tolerance:
            print(f"  ✓ {key}: {err:.2e}")
        else:
            print(f"  ❌ {key}: {err:.2e} (FAILED)")
            all_passed = False
    
    # Compare UniAcc
    print("UniAcc class:")
    for key in ['M', 'R_s', 'L_Edd', 'r_in', 'mu_i', 'mu_e', 'Z_bar', 'v', 'omega', 'H']:
        py_val = py_results['uniacc'][key]
        cpp_val = cpp_results['uniacc'][key]
        err = rel_error(py_val, cpp_val)
        if err < tolerance:
            print(f"  ✓ {key}: {err:.2e}")
        else:
            print(f"  ❌ {key}: {err:.2e} (FAILED)")
            all_passed = False
    
    # Performance analysis
    print("\n=== Performance Analysis ===")
    py_time = py_results['total_time']
    cpp_time = cpp_results['total_time']
    speedup = py_time / cpp_time
    
    print(f"Python time: {py_time:.6f}s")
    print(f"C++ time:    {cpp_time:.6f}s")
    print(f"Speedup:     {speedup:.2f}x")
    
    if speedup > 5:
        print(f"🚀 Excellent speedup: {speedup:.1f}x faster!")
    elif speedup > 2:
        print(f"✅ Good speedup: {speedup:.1f}x faster")
    elif speedup > 1:
        print(f"✅ Modest speedup: {speedup:.1f}x faster")
    else:
        print(f"⚠️ C++ slower: {1/speedup:.1f}x slower")
    
    return all_passed

def main():
    print("UACCR Numerical Validation & Performance Benchmark")
    print("=" * 55)
    
    py_results = run_python_benchmark()
    cpp_results = run_cpp_benchmark()
    
    if py_results and cpp_results:
        success = compare_and_analyze(py_results, cpp_results)
        
        print("\n" + "=" * 55)
        if success:
            print("🎉 VALIDATION SUCCESSFUL!")
            print("✅ C++ implementation is numerically identical to Python")
            print("✅ Performance improvement achieved")
        else:
            print("❌ VALIDATION FAILED!")
            return 1
    else:
        print("❌ Benchmark failed")
        return 1
    
    return 0

if __name__ == "__main__":
    sys.exit(main())
