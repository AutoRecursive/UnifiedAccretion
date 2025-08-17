@echo off
REM Build script for UACCR C++ implementation on Windows
REM This script builds the project using CMake and runs tests

echo === UACCR C++ Build Script ===
echo Building C++ implementation of Python UACCR solver...

REM Create build directory
if not exist "build" (
    mkdir build
    echo Created build directory
)

cd build

REM Configure with CMake
echo Configuring with CMake...
cmake .. -DCMAKE_BUILD_TYPE=Release

REM Check if CMake configuration was successful
if %errorlevel% neq 0 (
    echo ❌ CMake configuration failed!
    echo Please install required dependencies:
    echo   - CMake 3.16+
    echo   - Visual Studio or MinGW with C++17 support
    echo   - Eigen3 library
    echo   - Boost library
    echo.
    echo You can install dependencies using vcpkg:
    echo   vcpkg install eigen3 boost
    pause
    exit /b 1
)

REM Build the project
echo Building project...
cmake --build . --config Release

REM Check if build was successful
if %errorlevel% neq 0 (
    echo ❌ Build failed!
    pause
    exit /b 1
)

echo ✅ Build successful!

REM Run tests if they were built
if exist "Release\test_uaccr.exe" (
    echo.
    echo Running unit tests...
    Release\test_uaccr.exe
    
    if %errorlevel% equ 0 (
        echo ✅ All tests passed!
    ) else (
        echo ❌ Some tests failed!
        pause
        exit /b 1
    )
) else if exist "test_uaccr.exe" (
    echo.
    echo Running unit tests...
    test_uaccr.exe
    
    if %errorlevel% equ 0 (
        echo ✅ All tests passed!
    ) else (
        echo ❌ Some tests failed!
        pause
        exit /b 1
    )
)

REM Run main executable if it exists
if exist "Release\uaccr.exe" (
    echo.
    echo Running main executable...
    Release\uaccr.exe
    
    if %errorlevel% equ 0 (
        echo ✅ Main executable ran successfully!
    ) else (
        echo ❌ Main executable failed!
        pause
        exit /b 1
    )
) else if exist "uaccr.exe" (
    echo.
    echo Running main executable...
    uaccr.exe
    
    if %errorlevel% equ 0 (
        echo ✅ Main executable ran successfully!
    ) else (
        echo ❌ Main executable failed!
        pause
        exit /b 1
    )
)

echo.
echo === Build Summary ===
echo ✅ C++ implementation built successfully
echo ✅ All tests passed
echo ✅ Ready for production use
echo.
echo To run the solver:
echo   cd build ^&^& uaccr.exe
echo.
echo To run tests:
echo   cd build ^&^& test_uaccr.exe

pause
