cmake_minimum_required(VERSION 3.17)
project(exactcounts LANGUAGES CXX)

find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module)
find_package(nanobind CONFIG REQUIRED)

nanobind_add_module(_core src/ext/_core.cpp)
target_include_directories(_core PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/core)
target_compile_features(_core PRIVATE cxx_std_17)
find_package(Threads REQUIRED)
target_link_libraries(_core PRIVATE Threads::Threads)

install(TARGETS _core LIBRARY DESTINATION exactcounts)
