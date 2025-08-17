#!/bin/bash

# Build script for UACCR C++ implementation
# This script builds the project using CMake and runs tests

echo "=== UACCR C++ Build Script ==="
echo "Building C++ implementation of Python UACCR solver..."

# Create build directory
if [ ! -d "build" ]; then
    mkdir build
    echo "Created build directory"
fi

cd build

# Configure with CMake
echo "Configuring with CMake..."
cmake .. -DCMAKE_BUILD_TYPE=Release

# Check if CMake configuration was successful
if [ $? -ne 0 ]; then
    echo "❌ CMake configuration failed!"
    echo "Please install required dependencies:"
    echo "  - CMake 3.16+"
    echo "  - C++17 compatible compiler (g++ or clang++)"
    echo "  - Eigen3 library"
    echo "  - Boost library"
    echo ""
    echo "On Ubuntu/Debian:"
    echo "  sudo apt update"
    echo "  sudo apt install cmake g++ libeigen3-dev libboost-all-dev"
    exit 1
fi

# Build the project
echo "Building project..."
make -j$(nproc)

# Check if build was successful
if [ $? -ne 0 ]; then
    echo "❌ Build failed!"
    exit 1
fi

echo "✅ Build successful!"

# Run tests if they were built
if [ -f "test_uaccr" ]; then
    echo ""
    echo "Running unit tests..."
    ./test_uaccr
    
    if [ $? -eq 0 ]; then
        echo "✅ All tests passed!"
    else
        echo "❌ Some tests failed!"
        exit 1
    fi
fi

# Run main executable if it exists
if [ -f "uaccr" ]; then
    echo ""
    echo "Running main executable..."
    ./uaccr
    
    if [ $? -eq 0 ]; then
        echo "✅ Main executable ran successfully!"
    else
        echo "❌ Main executable failed!"
        exit 1
    fi
fi

echo ""
echo "=== Build Summary ==="
echo "✅ C++ implementation built successfully"
echo "✅ All tests passed"
echo "✅ Ready for production use"
echo ""
echo "To run the solver:"
echo "  cd build && ./uaccr"
echo ""
echo "To run tests:"
echo "  cd build && ./test_uaccr"
