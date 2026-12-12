cmake_minimum_required(VERSION 3.18)
project(PDKernelQuadrature LANGUAGES CXX)

option(PD_CUDA "Build the GPU (CUDA) engine as well" OFF)
option(PD_SINGLE "Single-precision fracture solver" OFF)
option(PD_NATIVE "Optimize for the CPU of this machine (-march=native)" ON)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(OpenMP REQUIRED)

add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-Wall> $<$<COMPILE_LANGUAGE:CXX>:-Wextra>)
if(PD_NATIVE)
  add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-march=native>)
endif()

add_library(pdrules STATIC src/rules.cpp)
target_include_directories(pdrules PUBLIC src)

# Example 1
add_executable(pddispersion src/dispersion.cpp)
target_link_libraries(pddispersion PRIVATE pdrules OpenMP::OpenMP_CXX)

# Examples 2-4
add_executable(pdfracture src/pdfracture.cpp src/problem.cpp src/engine_omp.cpp)
target_link_libraries(pdfracture PRIVATE pdrules OpenMP::OpenMP_CXX)
if(PD_SINGLE)
  target_compile_definitions(pdfracture PRIVATE PD_SINGLE)
endif()
# The pre-crack cut tests nodes that lie exactly on a crack line; fused multiply-adds (allowed by
# -march=native) would round those tests differently and move nodes to the other side.
set_source_files_properties(src/problem.cpp PROPERTIES COMPILE_OPTIONS -ffp-contract=off)

# Wave in a periodic box, compared with the exact solution (CPU)
add_executable(pdwave src/pdwave.cpp)
target_link_libraries(pdwave PRIVATE pdrules OpenMP::OpenMP_CXX)
if(PD_SINGLE)
  target_compile_definitions(pdwave PRIVATE PD_SINGLE)
endif()

if(PD_CUDA)
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES native)  # 86 for an RTX 3090
  endif()
  set(CMAKE_CUDA_STANDARD 17)
  target_sources(pdfracture PRIVATE src/engine_cuda.cu)
  target_compile_definitions(pdfracture PRIVATE PD_WITH_CUDA)
  target_link_libraries(pdfracture PRIVATE CUDA::cudart)
  set_source_files_properties(src/engine_cuda.cu PROPERTIES COMPILE_OPTIONS
    "-Xcompiler=-fopenmp;-lineinfo")
endif()
