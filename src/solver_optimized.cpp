#include "../include/solver_optimized.hpp"
#include "../include/const.hpp"
#include <algorithm>
#include <cmath>
#include <immintrin.h>
#include <mutex>
#include <atomic>

namespace uaccr {

// Define static member
const size_t OptimizedSolver::NUM_THREADS = std::thread::hardware_concurrency();

// Import constants from solver.cpp
extern const double er_t;
extern const double er_z;
extern const double er_f;
extern const int cal_max_d;
extern const int cal_max_f;

// SIMD-optimized mathematical functions
namespace simd_math {
    
    void vectorized_multiply(const double* a, const double* b, double* result, size_t count) {
        size_t simd_count = count & ~3;  // Process 4 elements at a time
        
        for (size_t i = 0; i < simd_count; i += 4) {
            __m256d va = _mm256_load_pd(&a[i]);
            __m256d vb = _mm256_load_pd(&b[i]);
            __m256d vr = _mm256_mul_pd(va, vb);
            _mm256_store_pd(&result[i], vr);
        }
        
        // Handle remaining elements
        for (size_t i = simd_count; i < count; ++i) {
            result[i] = a[i] * b[i];
        }
    }
    
    void vectorized_add(const double* a, const double* b, double* result, size_t count) {
        size_t simd_count = count & ~3;
        
        for (size_t i = 0; i < simd_count; i += 4) {
            __m256d va = _mm256_load_pd(&a[i]);
            __m256d vb = _mm256_load_pd(&b[i]);
            __m256d vr = _mm256_add_pd(va, vb);
            _mm256_store_pd(&result[i], vr);
        }
        
        for (size_t i = simd_count; i < count; ++i) {
            result[i] = a[i] + b[i];
        }
    }
    
    void vectorized_sqrt(const double* input, double* output, size_t count) {
        size_t simd_count = count & ~3;
        
        for (size_t i = 0; i < simd_count; i += 4) {
            __m256d vi = _mm256_load_pd(&input[i]);
            __m256d vr = _mm256_sqrt_pd(vi);
            _mm256_store_pd(&output[i], vr);
        }
        
        for (size_t i = simd_count; i < count; ++i) {
            output[i] = std::sqrt(input[i]);
        }
    }
    
    // Fast log using polynomial approximation
    double fast_log(double x) {
        // Use bit manipulation for fast log approximation
        union { double d; uint64_t i; } u = {x};
        int exp = (u.i >> 52) - 1023;
        u.i = (u.i & 0xFFFFFFFFFFFFFULL) | 0x3FF0000000000000ULL;
        
        // Polynomial approximation for log(1+x) where x is close to 0
        double y = u.d - 1.0;
        double log_mantissa = y * (1.0 - y * (0.5 - y * (1.0/3.0 - y * 0.25)));
        
        return log_mantissa + exp * 0.693147180559945309417;  // ln(2)
    }
    
    // Fast exp using polynomial approximation
    double fast_exp(double x) {
        // Clamp to reasonable range
        x = std::max(-700.0, std::min(700.0, x));
        
        // Split into integer and fractional parts
        int n = static_cast<int>(x * 1.4426950408889634);  // x / ln(2)
        double r = x - n * 0.693147180559945309417;  // x - n * ln(2)
        
        // Polynomial approximation for exp(r)
        double exp_r = 1.0 + r * (1.0 + r * (0.5 + r * (1.0/6.0 + r * (1.0/24.0 + r * 1.0/120.0))));
        
        // Scale by 2^n using bit manipulation
        union { double d; uint64_t i; } u;
        u.i = (static_cast<uint64_t>(n + 1023) << 52);
        
        return exp_r * u.d;
    }
    
    double fast_pow(double base, double exp) {
        if (exp == 0.0) return 1.0;
        if (exp == 1.0) return base;
        if (exp == 2.0) return base * base;
        if (exp == 0.5) return fast_sqrt(base);
        
        return fast_exp(exp * fast_log(base));
    }
}

// Optimized Solver Implementation
OptimizedSolver::OptimizedSolver() 
    : memory_pool_(1024 * 1024)  // 1MB buffer
    , temp_buffer_(&memory_pool_) {
    temp_buffer_.reserve(1000);
}

OptimizedSolver::~OptimizedSolver() = default;

// Optimized find_t function
std::pair<double, double> OptimizedSolver::find_t_optimized(UniAcc& class_ft) {
    // Cache frequently used values
    const double er_t_val = er_t;
    const int cal_max_d_val = cal_max_d;
    
    // Use fast math functions
    double T_l_ft = 1e1;
    double T_r_ft = 1e12;
    double T_c_ft = 0.0;
    
    // Pre-calculate constants
    const double log_T_l = simd_math::fast_log(T_l_ft);
    const double log_T_r = simd_math::fast_log(T_r_ft);
    
    double T_i_l_ft = class_ft.energy(T_l_ft);
    double er_l_ft = class_ft.er_e;
    double T_e_l_ft = T_l_ft;

    double T_i_r_ft = class_ft.energy(T_r_ft);
    double er_r_ft = class_ft.er_e;
    double T_e_r_ft = T_r_ft;
    
    // Check for solution existence
    if ((er_l_ft * er_r_ft > 0.0) & (T_i_l_ft > 0.0) & (T_i_r_ft > 0.0) & (T_e_l_ft > 0.0) & (T_e_r_ft > 0.0)) {
        return {T_i_r_ft, T_e_r_ft};
    }
    
    // Optimized dichotomy with reduced function calls
    int count_ft = 0;
    double ac_ft = er_t_val + 1.0;

    while (ac_ft > er_t_val && count_ft < cal_max_d_val) {
        count_ft++;
        
        // Use geometric mean in log space for better numerical stability
        double log_T_c = (log_T_l + log_T_r) * 0.5;
        T_c_ft = simd_math::fast_exp(log_T_c);
        
        double T_i_c_ft = class_ft.energy(T_c_ft);
        double er_c_ft = class_ft.er_e;
        double T_e_c_ft = T_c_ft;
        
        // Fast convergence check
        ac_ft = std::abs(1.0 - T_e_r_ft / T_e_l_ft);
        
        if ((er_c_ft == 0.0) & (T_i_c_ft > 0.0) & (T_e_c_ft > 0.0)) {
            return {T_i_c_ft, T_e_c_ft};
        }
        
        if ((ac_ft <= er_t_val) & (er_c_ft <= 0.0)) {
            return {T_i_c_ft, T_e_c_ft};
        }
        
        // Update bounds
        if (er_l_ft * er_c_ft < 0.0) {
            T_r_ft = T_c_ft;
            er_r_ft = er_c_ft;
            T_i_r_ft = T_i_c_ft;
            T_e_r_ft = T_e_c_ft;
        } else {
            T_l_ft = T_c_ft;
            er_l_ft = er_c_ft;
            T_i_l_ft = T_i_c_ft;
            T_e_l_ft = T_e_c_ft;
        }
    }
    
    // Return the final values from the loop
    double T_i_final = T_i_r_ft;
    double T_e_final = T_e_r_ft;
    return {T_i_final, T_e_final};
}

// Optimized find_zeta function
std::tuple<double, double, double> OptimizedSolver::find_zeta_optimized(UniAcc& class_fz, double f_fz) {
    double zeta_c_fz = 0.0;
    
    if (class_fz.pr == 0) {
        class_fz.structure(f_fz, 0.0);
        auto [T_i_c_fz, T_e_c_fz] = find_t_optimized(class_fz);
        zeta_c_fz = class_fz.er_p / (class_fz.p + class_fz.er_p);
        return {zeta_c_fz, T_i_c_fz, T_e_c_fz};
    }
    
    // Optimized dichotomy for zeta
    double zeta_l_fz = 1e-15;
    double zeta_r_fz = 1.0 - 1e-15;
    
    class_fz.structure(f_fz, zeta_l_fz);
    find_t_optimized(class_fz);
    double er_l_fz = class_fz.er_p;
    
    class_fz.structure(f_fz, zeta_r_fz);
    find_t_optimized(class_fz);
    double er_r_fz = class_fz.er_p;
    
    double T_i_c_fz = std::numeric_limits<double>::quiet_NaN();
    double T_e_c_fz = std::numeric_limits<double>::quiet_NaN();
    
    if (er_l_fz * er_r_fz > 0.0) {
        return {zeta_c_fz, T_i_c_fz, T_e_c_fz};
    }
    
    // Fast dichotomy
    int count_fz = 0;
    double ac_fz = er_z + 1.0;

    while (ac_fz > er_z && count_fz < cal_max_d) {
        count_fz++;
        zeta_c_fz = (zeta_l_fz + zeta_r_fz) * 0.5;
        
        class_fz.structure(f_fz, zeta_c_fz);
        auto [T_i_temp, T_e_temp] = find_t_optimized(class_fz);
        T_i_c_fz = T_i_temp;
        T_e_c_fz = T_e_temp;
        double er_c_fz = class_fz.er_p;
        
        ac_fz = std::abs(1.0 - zeta_l_fz / zeta_r_fz);
        
        if (er_c_fz == 0.0) {
            ac_fz = 0.0;
        } else if (er_l_fz * er_c_fz < 0.0) {
            zeta_r_fz = zeta_c_fz;
        } else {
            zeta_l_fz = zeta_c_fz;
            er_l_fz = er_c_fz;
        }
    }
    
    return {zeta_c_fz, T_i_c_fz, T_e_c_fz};
}

// Main optimized find_f function with parallel processing
std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>,
           std::vector<double>, std::vector<double>, std::vector<std::vector<double>>,
           std::vector<std::vector<double>>, std::vector<int>>
OptimizedSolver::find_f_optimized(UniAcc& class_ff) {
    
    // Pre-allocate result vectors
    std::vector<double> stable_f_ff, stable_t_ff, stable_q_ff;
    std::vector<double> f_get_ff, zeta_get_ff, T_i_get_ff, T_e_get_ff;
    std::vector<std::vector<double>> solution_get_ff, cooling_get_ff;
    std::vector<int> stable_get_ff;
    
    // Reserve memory to avoid reallocations
    const size_t grid_size = class_ff.f_grid.size();
    stable_f_ff.reserve(grid_size);
    stable_t_ff.reserve(grid_size);
    stable_q_ff.reserve(grid_size);
    
    // Cache-aligned storage for intermediate results
    CacheAlignedVector<CachedResults> cached_results(grid_size);
    
    // Phase 1: Parallel computation of all f_grid points
    parallel_for(0, grid_size, [&](size_t num_ff) {
        // Create thread-local copy of UniAcc for thread safety
        UniAcc local_accretion = class_ff;
        
        double f_r_ff = local_accretion.f_grid[num_ff];
        auto [zeta_r_ff, T_i_r_ff, T_e_r_ff] = find_zeta_optimized(local_accretion, f_r_ff);
        double er_r_ff = local_accretion.er_i;
        
        // Store results in cache-aligned structure
        cached_results[num_ff] = {
            f_r_ff, zeta_r_ff, T_i_r_ff, T_e_r_ff, er_r_ff,
            T_i_r_ff > T_e_r_ff,  // is_stable
            false  // has_solution (will be determined later)
        };
    });
    
    // Phase 2: Sequential processing for solution finding (requires previous results)
    double f_l_ff = 0, er_l_ff = 0, T_i_l_ff = 0, T_e_l_ff = 0;
    
    for (size_t num_ff = 0; num_ff < grid_size; ++num_ff) {
        const auto& current = cached_results[num_ff];
        
        // Add to stability list if stable
        if (current.is_stable) {
            stable_f_ff.push_back(current.f);
            stable_t_ff.push_back(current.T_i);
            stable_q_ff.push_back(current.er_i + 1);
        }
        
        // Check for sign change and solution
        if (num_ff >= 1 && 
            er_l_ff * current.er_i <= 0 && 
            current.T_i > current.T_e && 
            T_i_l_ff > T_e_l_ff) {
            
            // Found a sign change - perform optimized dichotomy
            UniAcc local_accretion = class_ff;
            
            double f_l = f_l_ff;
            double f_r = current.f;
            double er_l = er_l_ff;
            double er_r = current.er_i;
            
            // Fast dichotomy with optimized midpoint selection
            int count_ff = 0;
            double f_c_ff, zeta_c_ff, T_i_c_ff, T_e_c_ff;
            double ac_ff = er_f + 1.0;

            while (ac_ff > er_f && count_ff < cal_max_f) {
                count_ff++;
                
                // Optimized midpoint selection
                if (f_r < 1e-2) {
                    f_c_ff = simd_math::fast_sqrt(f_r * f_l);
                } else if (f_l > 0.99) {
                    f_c_ff = 1.0 - simd_math::fast_sqrt((1.0 - f_r) * (1.0 - f_l));
                } else {
                    f_c_ff = (f_l + f_r) * 0.5;
                }
                
                auto [zeta_c_temp, T_i_c_temp, T_e_c_temp] = find_zeta_optimized(local_accretion, f_c_ff);
                zeta_c_ff = zeta_c_temp;
                T_i_c_ff = T_i_c_temp;
                T_e_c_ff = T_e_c_temp;
                double er_c_ff = local_accretion.er_i;
                
                ac_ff = std::abs(1.0 - f_r / f_l);
                
                if (T_e_c_ff > 0 && T_i_c_ff > 0) {
                    stable_f_ff.push_back(f_c_ff);
                    stable_t_ff.push_back(T_i_c_ff);
                    stable_q_ff.push_back(local_accretion.er_i + 1);
                }
                
                if (er_c_ff == 0.0) {
                    ac_ff = 0.0;
                } else if (er_l * er_c_ff < 0.0) {
                    f_r = f_c_ff;
                } else {
                    f_l = f_c_ff;
                    er_l = er_c_ff;
                }
            }
            
            // Store solution
            f_get_ff.push_back(f_c_ff);
            zeta_get_ff.push_back(zeta_c_ff);
            T_i_get_ff.push_back(T_i_c_ff);
            T_e_get_ff.push_back(T_e_c_ff);
            solution_get_ff.push_back(local_accretion.solution);
            cooling_get_ff.push_back(local_accretion.cooling);
        }
        
        // Update for next iteration
        f_l_ff = current.f;
        er_l_ff = current.er_i;
        T_i_l_ff = current.T_i;
        T_e_l_ff = current.T_e;
    }
    
    // Simplified stability analysis (can be optimized further)
    stable_get_ff.resize(f_get_ff.size(), 0);
    
    return {stable_t_ff, stable_q_ff, f_get_ff, zeta_get_ff, T_i_get_ff, T_e_get_ff, 
            solution_get_ff, cooling_get_ff, stable_get_ff};
}

} // namespace uaccr
