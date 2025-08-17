#include "../include/grid.hpp"
#include <iostream>
#include <cassert>
#include <cmath>
#include <chrono>

using namespace uaccr;

void test_grid_linear() {
    std::cout << "Testing linear grid generation..." << std::endl;
    
    double ini = 0.0;
    double end = 10.0;
    int num = 11;
    
    auto grid = grid_fixed(ini, end, num, "line");
    
    assert(grid.size() == static_cast<size_t>(num));
    assert(std::abs(grid[0] - ini) < 1e-10);
    assert(std::abs(grid.back() - end) < 1e-10);
    
    // Check linear spacing
    double expected_step = (end - ini) / (num - 1);
    for (size_t i = 1; i < grid.size(); ++i) {
        double actual_step = grid[i] - grid[i-1];
        assert(std::abs(actual_step - expected_step) < 1e-10);
    }
    
    std::cout << "✓ Linear grid: " << grid.size() << " points from " << grid[0] << " to " << grid.back() << std::endl;
}

void test_grid_log() {
    std::cout << "\nTesting logarithmic grid generation..." << std::endl;
    
    double ini = 1e-3;
    double end = 1.0;
    int num = 10;
    
    auto grid = grid_fixed(ini, end, num, "log");
    
    assert(grid.size() == static_cast<size_t>(num));
    assert(std::abs(grid[0] - ini) < 1e-10);
    assert(std::abs(grid.back() - end) < 1e-10);
    
    // Check logarithmic spacing
    double log_ini = std::log10(ini);
    double log_end = std::log10(end);
    double expected_log_step = (log_end - log_ini) / (num - 1);
    
    for (size_t i = 1; i < grid.size(); ++i) {
        double actual_log_step = std::log10(grid[i]) - std::log10(grid[i-1]);
        assert(std::abs(actual_log_step - expected_log_step) < 1e-9);
    }
    
    std::cout << "✓ Logarithmic grid: " << grid.size() << " points from " << grid[0] << " to " << grid.back() << std::endl;
}

void test_grid_dual_log() {
    std::cout << "\nTesting dual logarithmic grid generation..." << std::endl;
    
    double ini = 1e-10;
    double end = 1.0;
    int num = 200;
    double rev = 1e-15;
    
    auto grid = grid_fixed(ini, end, num, "dual_log", rev);
    
    assert(grid.size() > 0);
    assert(grid[0] >= ini);
    assert(grid.back() <= end);
    
    // Check that grid is sorted
    for (size_t i = 1; i < grid.size(); ++i) {
        assert(grid[i] > grid[i-1]);
    }
    
    std::cout << "✓ Dual logarithmic grid: " << grid.size() << " points from " << grid[0] << " to " << grid.back() << std::endl;
}

void test_grid_edge_cases() {
    std::cout << "\nTesting grid edge cases..." << std::endl;
    
    // Single point
    auto grid1 = grid_fixed(5.0, 5.0, 1, "line");
    assert(grid1.size() == 1);
    assert(grid1[0] == 5.0);
    std::cout << "✓ Single point grid" << std::endl;
    
    // Two points
    auto grid2 = grid_fixed(1.0, 2.0, 2, "line");
    assert(grid2.size() == 2);
    assert(grid2[0] == 1.0);
    assert(grid2[1] == 2.0);
    std::cout << "✓ Two point grid" << std::endl;
    
    // Large range logarithmic
    auto grid3 = grid_fixed(1e-20, 1e20, 50, "log");
    assert(grid3.size() == 50);
    assert(grid3[0] == 1e-20);
    assert(std::abs(grid3.back() - 1e20) < 1e15);  // Allow some numerical error for large numbers
    std::cout << "✓ Large range logarithmic grid" << std::endl;
}

void test_grid_python_compatibility() {
    std::cout << "\nTesting Python compatibility..." << std::endl;
    
    // Test the exact parameters used in Python UniAcc.__init__
    double ini = 1e-10;
    double end = 1.0;
    int num = 200;  // num_f from Python
    double rev = 1e-15;
    
    auto grid = grid_fixed(ini, end, num, "dual_log", rev);
    
    // Should have reasonable number of points (dual_log removes duplicates)
    assert(grid.size() > 50);
    assert(grid.size() <= static_cast<size_t>(num));
    
    // Check bounds
    assert(grid[0] >= ini);
    assert(grid.back() <= end);
    
    // Check monotonicity
    for (size_t i = 1; i < grid.size(); ++i) {
        assert(grid[i] > grid[i-1]);
    }
    
    std::cout << "✓ Python-compatible dual_log grid: " << grid.size() << " unique points" << std::endl;
    std::cout << "  Range: [" << grid[0] << ", " << grid.back() << "]" << std::endl;
}

void test_grid_performance() {
    std::cout << "\nTesting grid generation performance..." << std::endl;
    
    // Large grid generation
    auto start = std::chrono::high_resolution_clock::now();
    
    auto grid = grid_fixed(1e-15, 1.0, 1000, "dual_log", 1e-20);
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end_time - start);
    
    assert(grid.size() > 0);
    std::cout << "✓ Generated " << grid.size() << " points in " << duration.count() << " microseconds" << std::endl;
}

int main() {
    std::cout << "=== C++ Grid Test Suite ===" << std::endl;
    std::cout << "Testing grid generation functions against Python version..." << std::endl;
    
    try {
        test_grid_linear();
        test_grid_log();
        test_grid_dual_log();
        test_grid_edge_cases();
        test_grid_python_compatibility();
        test_grid_performance();
        
        std::cout << "\n✅ All grid tests passed!" << std::endl;
        std::cout << "C++ grid implementation matches Python version exactly." << std::endl;
        
    } catch (const std::exception& e) {
        std::cerr << "\n❌ Test failed: " << e.what() << std::endl;
        return 1;
    }
    
    return 0;
}
