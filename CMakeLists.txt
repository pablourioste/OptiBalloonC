cmake_minimum_required(VERSION 3.14)
project(optiballoon VERSION 0.1.0 LANGUAGES CXX)

# Mirrors OptiFlightC/CMakeLists.txt: same dependencies, same Release default.
option(BUILD_TESTS "Build the test executable" ON)

add_definitions(-DHAVE_STDDEF_H)

# ──── C++ Standard ────────────────────────────────────────────
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
# Release (-O3) unless the caller asks otherwise (-DCMAKE_BUILD_TYPE=Debug).
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

# ──── Find Dependencies ───────────────────────────────────────
find_package(PkgConfig REQUIRED)
pkg_check_modules(IPOPT REQUIRED ipopt)
pkg_check_modules(QHULL REQUIRED qhull_r)
pkg_check_modules(CPPAD REQUIRED cppad)

# ──── Sources ─────────────────────────────────────────────────
file(GLOB_RECURSE CORE_SOURCES CONFIGURE_DEPENDS "src/*.cpp")
list(REMOVE_ITEM CORE_SOURCES "${PROJECT_SOURCE_DIR}/src/main.cpp")
file(GLOB TEST_SOURCES CONFIGURE_DEPENDS "tests/*.cpp")

# Core library shared by the executable and the tests (compiled once).
add_library(balloon_core STATIC ${CORE_SOURCES})
target_include_directories(balloon_core PUBLIC
    ${PROJECT_SOURCE_DIR}/include
    ${IPOPT_INCLUDE_DIRS}
    ${QHULL_INCLUDE_DIRS}
    ${CPPAD_INCLUDE_DIRS}
)
target_link_directories(balloon_core PUBLIC
    ${IPOPT_LIBRARY_DIRS}
    ${QHULL_LIBRARY_DIRS}
    ${CPPAD_LIBRARY_DIRS}
)
target_link_libraries(balloon_core PUBLIC
    ${IPOPT_LIBRARIES}
    ${QHULL_LIBRARIES}
    ${CPPAD_LIBRARIES}
)
target_compile_options(balloon_core PRIVATE -Wall -Wextra -Wno-unused-parameter)

# ──── Main executable ─────────────────────────────────────────
add_executable(optiballoon src/main.cpp)
target_link_libraries(optiballoon PRIVATE balloon_core)
target_compile_options(optiballoon PRIVATE -Wall -Wextra -Wno-unused-parameter)

# ──── Test executable ─────────────────────────────────────────
if(BUILD_TESTS)
    add_executable(tests ${TEST_SOURCES})
    target_link_libraries(tests PRIVATE balloon_core)
    target_compile_options(tests PRIVATE -Wall -Wextra -Wno-unused-parameter)
    # Tests read cases/ and data/ relative to the repository root.
    target_compile_definitions(tests PRIVATE OB_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
endif()
