cmake_minimum_required(VERSION 3.16)
project(nspc_native LANGUAGES CXX)

add_library(nspc_native SHARED nspc_native.cpp)
target_compile_features(nspc_native PRIVATE cxx_std_17)
target_compile_options(nspc_native PRIVATE -O3 -march=native -DNDEBUG)
set_target_properties(nspc_native PROPERTIES OUTPUT_NAME nspc_native)

add_executable(nspc_quality_cost_noise_benchmark nspc_quality_cost_noise_benchmark.cpp)
target_compile_features(nspc_quality_cost_noise_benchmark PRIVATE cxx_std_17)
target_compile_options(nspc_quality_cost_noise_benchmark PRIVATE -O3 -march=native -DNDEBUG)

add_executable(nspc_multistart_cost_benchmark nspc_multistart_cost_benchmark.cpp)
target_compile_features(nspc_multistart_cost_benchmark PRIVATE cxx_std_17)
target_compile_options(nspc_multistart_cost_benchmark PRIVATE -O3 -march=native -DNDEBUG)
