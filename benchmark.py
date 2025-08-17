#!/usr/bin/env python3
"""
Numerical Validation and Performance Benchmark
Compare Python and C++ implementations for accuracy and speed
"""

import sys
import os
import subprocess
import time
import json
import math

# Add parent directory to path to import Python modules
sys.path.append('..')

def run_python_benchmark():
    """Run Python version and collect results"""
    print("=== Running Python Benchmark ===")
    
    try:
        # Import Python modules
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
            'M': accretion.M,
            'R_s': accretion.R_s,
            'L_Edd': accretion.L_Edd,
            'r_in': accretion.r_in,
            'mu_i': accretion.mu_i,
            'mu_e': accretion.mu_e,
            'Z_bar': accretion.Z_bar,
            'v': accretion.v,
            'omega': accretion.omega,
            'H': accretion.H,
            'rho': accretion.rho,
            'time': uniacc_time
        }
        
        # Total time
        results['total_time'] = sum([
            results['grid']['time'],
            results['math']['time'], 
            results['uniacc']['time']
        ])
        
        print(f"✓ Python benchmark completed in {results['total_time']:.6f} seconds")
        return results
        
    except ImportError as e:
        print(f"❌ Failed to import Python modules: {e}")
        print("Please ensure Python environment has required dependencies")
        return None
    except Exception as e:
        print(f"❌ Python benchmark failed: {e}")
        return None

def run_cpp_benchmark():
    """Run C++ version and collect results"""
    print("\n=== Running C++ Benchmark ===")
    
    # Create a C++ benchmark program
    cpp_benchmark_code = '''
#include "../include/const.hpp"
#include "../include/physics.hpp"
#include "../include/grid.hpp"
#include <iostream>
#include <chrono>
#include <iomanip>

using namespace uaccr;

int main() {
    auto start_total = std::chrono::high_resolution_clock::now();
    
    std::cout << std::fixed << std::setprecision(15);
    
    // Test constants
    std::cout << "CONSTANTS:" << std::endl;
    std::cout << "c=" << c << std::endl;
    std::cout << "h=" << h << std::endl;
    std::cout << "G=" << G << std::endl;
    std::cout << "m_e=" << m_e << std::endl;
    std::cout << "m_p=" << m_p << std::endl;
    std::cout << "k=" << k << std::endl;
    std::cout << "sigma_T=" << sigma_T << std::endl;
    std::cout << "sigma=" << sigma << std::endl;
    std::cout << "m_solar=" << m_solar << std::endl;
    std::cout << "gamma_E=" << gamma_E << std::endl;
    
    // Test grid generation
    auto start_grid = std::chrono::high_resolution_clock::now();
    auto grid_lin = grid_fixed(0.0, 10.0, 11, "line");
    auto grid_log = grid_fixed(1e-3, 1.0, 10, "log");
    auto grid_dual = grid_fixed(1e-10, 1.0, 200, "dual_log", 1e-15);
    auto end_grid = std::chrono::high_resolution_clock::now();
    double grid_time = std::chrono::duration<double>(end_grid - start_grid).count();
    
    std::cout << "GRID:" << std::endl;
    std::cout << "linear_size=" << grid_lin.size() << std::endl;
    std::cout << "linear_first=" << grid_lin[0] << std::endl;
    std::cout << "linear_last=" << grid_lin.back() << std::endl;
    std::cout << "log_size=" << grid_log.size() << std::endl;
    std::cout << "log_first=" << grid_log[0] << std::endl;
    std::cout << "log_last=" << grid_log.back() << std::endl;
    std::cout << "dual_size=" << grid_dual.size() << std::endl;
    std::cout << "dual_first=" << grid_dual[0] << std::endl;
    std::cout << "dual_last=" << grid_dual.back() << std::endl;
    std::cout << "time=" << grid_time << std::endl;
    
    // Test mathematical functions
    auto start_math = std::chrono::high_resolution_clock::now();
    double bessel_ord = bessel_order(2.0, 1);
    double bessel_rat = bessel_ratio(0.1, 0.2, 1e-200);
    double gaunt_val = gaunt(1e15, 1e8);
    double bose_val = bose_einstein(1e15, 1e4, 1);
    auto end_math = std::chrono::high_resolution_clock::now();
    double math_time = std::chrono::duration<double>(end_math - start_math).count();
    
    std::cout << "MATH:" << std::endl;
    std::cout << "bessel_order=" << bessel_ord << std::endl;
    std::cout << "bessel_ratio=" << bessel_rat << std::endl;
    std::cout << "gaunt=" << gaunt_val << std::endl;
    std::cout << "bose_einstein=" << bose_val << std::endl;
    std::cout << "time=" << math_time << std::endl;
    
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
    
    std::cout << "UNIACC:" << std::endl;
    std::cout << "M=" << accretion.M << std::endl;
    std::cout << "R_s=" << accretion.R_s << std::endl;
    std::cout << "L_Edd=" << accretion.L_Edd << std::endl;
    std::cout << "r_in=" << accretion.r_in << std::endl;
    std::cout << "mu_i=" << accretion.mu_i << std::endl;
    std::cout << "mu_e=" << accretion.mu_e << std::endl;
    std::cout << "Z_bar=" << accretion.Z_bar << std::endl;
    std::cout << "v=" << accretion.v << std::endl;
    std::cout << "omega=" << accretion.omega << std::endl;
    std::cout << "H=" << accretion.H << std::endl;
    std::cout << "rho=" << accretion.rho << std::endl;
    std::cout << "time=" << uniacc_time << std::endl;
    
    auto end_total = std::chrono::high_resolution_clock::now();
    double total_time = std::chrono::duration<double>(end_total - start_total).count();
    std::cout << "TOTAL_TIME=" << total_time << std::endl;
    
    return 0;
}
'''
    
    # Write benchmark program
    with open('build/benchmark.cpp', 'w') as f:
        f.write(cpp_benchmark_code)
    
    try:
        # Compile benchmark
        result = subprocess.run([
            'g++', '-std=c++17', '-O3', '-I../include', 
            'benchmark.cpp', '../src/const.cpp', '../src/physics.cpp', 
            '../src/grid.cpp', '../src/solver.cpp', 
            '-lboost_math_c99', '-o', 'benchmark'
        ], cwd='build', capture_output=True, text=True, timeout=60)
        
        if result.returncode != 0:
            print(f"❌ C++ compilation failed: {result.stderr}")
            return None
        
        # Run benchmark
        result = subprocess.run(['./benchmark'], 
                              cwd='build', 
                              capture_output=True, 
                              text=True, 
                              timeout=30)
        
        if result.returncode != 0:
            print(f"❌ C++ benchmark failed: {result.stderr}")
            return None
        
        # Parse results
        results = {}
        current_section = None
        
        for line in result.stdout.strip().split('\n'):
            if line.endswith(':'):
                current_section = line[:-1].lower()
                results[current_section] = {}
            elif '=' in line and current_section:
                key, value = line.split('=', 1)
                try:
                    # Try to convert to float
                    results[current_section][key] = float(value)
                except ValueError:
                    # Keep as string if not a number
                    results[current_section][key] = value
        
        # Calculate total time
        if 'total_time' in results:
            results['total_time'] = results['total_time']
        else:
            results['total_time'] = sum([
                results.get('grid', {}).get('time', 0),
                results.get('math', {}).get('time', 0),
                results.get('uniacc', {}).get('time', 0)
            ])
        
        print(f"✓ C++ benchmark completed in {results['total_time']:.6f} seconds")
        return results
        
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
    uniacc_keys = ['M', 'R_s', 'L_Edd', 'r_in', 'mu_i', 'mu_e', 'Z_bar', 'v', 'omega', 'H']
    
    for key in uniacc_keys:
        if key in py_results['uniacc'] and key in cpp_results['uniacc']:
            py_val = py_results['uniacc'][key]
            cpp_val = cpp_results['uniacc'][key]
            
            # Skip NaN values
            if math.isnan(py_val) or math.isnan(cpp_val):
                if math.isnan(py_val) and math.isnan(cpp_val):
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
    print("UACCR Numerical Validation & Performance Benchmark")
    print("=" * 60)
    
    # Run benchmarks
    py_results = run_python_benchmark()
    cpp_results = run_cpp_benchmark()
    
    # Compare results
    if py_results and cpp_results:
        accuracy_passed = compare_results(py_results, cpp_results)
        calculate_speedup(py_results, cpp_results)
        
        print("\n" + "=" * 60)
        if accuracy_passed:
            print("🎉 VALIDATION SUCCESSFUL!")
            print("✅ Numerical accuracy: PASSED")
            print("✅ Performance benchmark: COMPLETED")
            print("\nConclusion: C++ implementation is numerically identical to Python")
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
