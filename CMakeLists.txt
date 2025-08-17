cmake_minimum_required(VERSION 3.16)
project(uaccr_cpp VERSION 1.0.0 LANGUAGES CXX)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Set build type
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Ultra-aggressive optimization flags
set(CMAKE_CXX_FLAGS "-Wall -Wextra")
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0")
set(CMAKE_CXX_FLAGS_RELEASE "-Ofast -DNDEBUG -march=native -mtune=native -mfma -mavx2 -msse4.2 -ffast-math -funroll-loops -fomit-frame-pointer -flto -fno-signed-zeros -fno-trapping-math -fassociative-math -freciprocal-math -ffinite-math-only -funsafe-math-optimizations -fno-math-errno -ftree-vectorize -floop-nest-optimize -fgraphite-identity -floop-parallelize-all -ftree-parallelize-loops=8")

# Enable link-time optimization and profile-guided optimization
set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)

# Find OpenMP for parallel processing
find_package(OpenMP REQUIRED)

# Find TBB for advanced parallelism (optional)
find_package(TBB QUIET)

# Find required packages
find_package(Boost REQUIRED)

# Include directories
include_directories(include)

# Source files
set(SOURCES
    src/const.cpp
    src/physics.cpp
    src/solver.cpp
    src/grid.cpp
    src/data.cpp
    src/initial.cpp
    src/main.cpp
)

# Header files
set(HEADERS
    include/const.hpp
    include/physics.hpp
    include/solver.hpp
    include/grid.hpp
    include/data.hpp
    include/initial.hpp
)

# Create executable
add_executable(uaccr ${SOURCES} ${HEADERS})

# Link libraries with OpenMP and TBB
target_link_libraries(uaccr ${Boost_LIBRARIES} OpenMP::OpenMP_CXX)
if(TBB_FOUND)
    target_link_libraries(uaccr TBB::tbb)
    target_compile_definitions(uaccr PRIVATE USE_TBB)
endif()

# Enable testing
enable_testing()

# Individual test executables
add_executable(test_const
    tests/test_const.cpp
    src/const.cpp
)
target_link_libraries(test_const ${Boost_LIBRARIES})
add_test(NAME const_tests COMMAND test_const)

add_executable(test_physics
    tests/test_physics.cpp
    src/const.cpp
    src/physics.cpp
    src/grid.cpp
    src/solver.cpp
)
target_link_libraries(test_physics ${Boost_LIBRARIES})
add_test(NAME physics_tests COMMAND test_physics)

add_executable(test_solver
    tests/test_solver.cpp
    src/const.cpp
    src/physics.cpp
    src/solver.cpp
    src/grid.cpp
)
target_link_libraries(test_solver ${Boost_LIBRARIES})
add_test(NAME solver_tests COMMAND test_solver)

add_executable(test_grid
    tests/test_grid.cpp
    src/grid.cpp
)
target_link_libraries(test_grid ${Boost_LIBRARIES})
add_test(NAME grid_tests COMMAND test_grid)

# Install
install(TARGETS uaccr DESTINATION bin)
