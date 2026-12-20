cmake_minimum_required(VERSION 3.16)
project(simucell2d CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

add_executable(simucell2d src/main.cpp)
target_include_directories(simucell2d PRIVATE include)

find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    target_link_libraries(simucell2d PRIVATE OpenMP::OpenMP_CXX)
endif()

enable_testing()
add_executable(test_edge_laws test/test_edge_laws.cpp)
target_include_directories(test_edge_laws PRIVATE include)
add_test(NAME edge_laws COMMAND test_edge_laws)

add_executable(test_geometry test/test_geometry.cpp)
target_include_directories(test_geometry PRIVATE include)
add_test(NAME geometry COMMAND test_geometry)

add_executable(test_topology test/test_topology.cpp)
target_include_directories(test_topology PRIVATE include)
add_test(NAME topology COMMAND test_topology)

add_executable(test_coupling test/test_coupling.cpp)
target_include_directories(test_coupling PRIVATE include)
add_test(NAME coupling COMMAND test_coupling)

add_executable(test_adhesion test/test_adhesion.cpp)
target_include_directories(test_adhesion PRIVATE include)
add_test(NAME adhesion COMMAND test_adhesion)
