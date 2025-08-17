#pragma once

#include "physics.hpp"
#include <vector>
#include <tuple>
#include <thread>
#include <future>
#include <immintrin.h>  // For SIMD
#include <memory_resource>

namespace uaccr {

// High-performance optimized solver
class OptimizedSolver {
public:
    OptimizedSolver();
    ~OptimizedSolver();
    
    // Main optimized find_f function
    std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>,
               std::vector<double>, std::vector<double>, std::vector<std::vector<double>>,
               std::vector<std::vector<double>>, std::vector<int>>
    find_f_optimized(UniAcc& class_ff);
    
private:
    // Thread pool for parallel processing
    static const size_t NUM_THREADS;
    std::vector<std::thread> thread_pool_;
    
    // Memory pool for reducing allocations
    std::pmr::monotonic_buffer_resource memory_pool_;
    std::pmr::vector<double> temp_buffer_;
    
    // SIMD-optimized mathematical functions
    static inline double fast_sqrt_simd(double x);
    static inline double fast_log_simd(double x);
    static inline double fast_exp_simd(double x);
    
    // Optimized helper functions
    std::tuple<double, double, double> find_zeta_optimized(UniAcc& class_fz, double f_fz);
    std::pair<double, double> find_t_optimized(UniAcc& class_ft);
    
    // Parallel processing helpers
    struct WorkItem {
        size_t start_idx;
        size_t end_idx;
        UniAcc* accretion;
        std::vector<double>* results;
    };
    
    void process_f_range(const WorkItem& work);
    
    // Cache-friendly data structures
    struct alignas(64) CachedResults {
        double f, zeta, T_i, T_e, er_i;
        bool is_stable;
        bool has_solution;
    };
    
    // Vectorized operations
    void vectorized_stability_check(const std::vector<CachedResults>& results,
                                   std::vector<bool>& stability_mask);
};

// SIMD-optimized mathematical functions
namespace simd_math {
    
    // Fast square root using SIMD
    inline double fast_sqrt(double x) {
        __m128d xmm = _mm_set_sd(x);
        __m128d result = _mm_sqrt_sd(xmm, xmm);
        return _mm_cvtsd_f64(result);
    }
    
    // Fast reciprocal square root
    inline double fast_rsqrt(double x) {
        __m128d xmm = _mm_set_sd(x);
        __m128d result = _mm_div_sd(_mm_set_sd(1.0), _mm_sqrt_sd(xmm, xmm));
        return _mm_cvtsd_f64(result);
    }
    
    // Vectorized operations for arrays
    void vectorized_multiply(const double* a, const double* b, double* result, size_t count);
    void vectorized_add(const double* a, const double* b, double* result, size_t count);
    void vectorized_sqrt(const double* input, double* output, size_t count);
    
    // Fast transcendental functions using polynomial approximations
    double fast_log(double x);
    double fast_exp(double x);
    double fast_pow(double base, double exp);
}

// Thread-safe memory pool
class ThreadSafeMemoryPool {
public:
    ThreadSafeMemoryPool(size_t block_size = 1024 * 1024);  // 1MB blocks
    ~ThreadSafeMemoryPool();
    
    void* allocate(size_t size, size_t alignment = alignof(std::max_align_t));
    void deallocate(void* ptr, size_t size);
    void reset();
    
private:
    struct Block {
        std::unique_ptr<char[]> data;
        size_t size;
        size_t used;
    };
    
    std::vector<Block> blocks_;
    std::mutex mutex_;
    size_t block_size_;
    
    Block& get_current_block();
};

// Parallel execution utilities
template<typename Func>
void parallel_for(size_t start, size_t end, Func&& func, size_t num_threads = std::thread::hardware_concurrency()) {
    if (end <= start) return;
    
    const size_t range = end - start;
    const size_t chunk_size = (range + num_threads - 1) / num_threads;
    
    std::vector<std::future<void>> futures;
    futures.reserve(num_threads);
    
    for (size_t t = 0; t < num_threads; ++t) {
        const size_t chunk_start = start + t * chunk_size;
        const size_t chunk_end = std::min(chunk_start + chunk_size, end);
        
        if (chunk_start >= chunk_end) break;
        
        futures.emplace_back(std::async(std::launch::async, [chunk_start, chunk_end, &func]() {
            for (size_t i = chunk_start; i < chunk_end; ++i) {
                func(i);
            }
        }));
    }
    
    for (auto& future : futures) {
        future.wait();
    }
}

// Cache-optimized data structures
template<typename T>
class CacheAlignedVector {
public:
    CacheAlignedVector(size_t size = 0) : size_(size) {
        if (size > 0) {
            data_ = static_cast<T*>(std::aligned_alloc(64, sizeof(T) * size));
            if (!data_) throw std::bad_alloc();
        }
    }
    
    ~CacheAlignedVector() {
        if (data_) std::free(data_);
    }
    
    // Move constructor and assignment
    CacheAlignedVector(CacheAlignedVector&& other) noexcept 
        : data_(other.data_), size_(other.size_) {
        other.data_ = nullptr;
        other.size_ = 0;
    }
    
    CacheAlignedVector& operator=(CacheAlignedVector&& other) noexcept {
        if (this != &other) {
            if (data_) std::free(data_);
            data_ = other.data_;
            size_ = other.size_;
            other.data_ = nullptr;
            other.size_ = 0;
        }
        return *this;
    }
    
    // Disable copy
    CacheAlignedVector(const CacheAlignedVector&) = delete;
    CacheAlignedVector& operator=(const CacheAlignedVector&) = delete;
    
    T& operator[](size_t idx) { return data_[idx]; }
    const T& operator[](size_t idx) const { return data_[idx]; }
    
    T* data() { return data_; }
    const T* data() const { return data_; }
    size_t size() const { return size_; }
    
    void resize(size_t new_size) {
        if (new_size != size_) {
            if (data_) std::free(data_);
            size_ = new_size;
            if (size_ > 0) {
                data_ = static_cast<T*>(std::aligned_alloc(64, sizeof(T) * size_));
                if (!data_) throw std::bad_alloc();
            } else {
                data_ = nullptr;
            }
        }
    }
    
private:
    T* data_ = nullptr;
    size_t size_ = 0;
};

} // namespace uaccr
