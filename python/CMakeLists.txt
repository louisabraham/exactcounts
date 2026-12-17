cmake_minimum_required(VERSION 3.17)
project(exactcounts LANGUAGES CXX)

find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module)
find_package(nanobind CONFIG REQUIRED)

find_package(Threads REQUIRED)

# _core: the public functions; _testing: hooks for the tests and benchmarks
foreach(mod _core _testing)
  nanobind_add_module(${mod} src/ext/${mod}.cpp)
  target_include_directories(${mod} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/core)
  target_compile_features(${mod} PRIVATE cxx_std_17)
  target_link_libraries(${mod} PRIVATE Threads::Threads)
  install(TARGETS ${mod} LIBRARY DESTINATION exactcounts)
endforeach()
