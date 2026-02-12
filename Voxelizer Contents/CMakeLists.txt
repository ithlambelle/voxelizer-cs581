
CMAKE_MINIMUM_REQUIRED(VERSION 3.5)

project(voxelizer)

if(APPLE AND EXISTS "/opt/homebrew/opt/libomp")
  # Homebrew installs libomp as keg-only, so provide explicit hints.
  list(APPEND CMAKE_PREFIX_PATH "/opt/homebrew/opt/libomp")
  set(OpenMP_C_FLAGS "-Xpreprocessor -fopenmp")
  set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp")
  set(OpenMP_C_LIB_NAMES "omp")
  set(OpenMP_CXX_LIB_NAMES "omp")
  set(OpenMP_omp_LIBRARY "/opt/homebrew/opt/libomp/lib/libomp.dylib")
endif()

find_package(OpenMP)
file(GLOB_RECURSE HEADER_CODE ${voxelizer_SOURCE_DIR}/include/*.h)
file(GLOB_RECURSE SRC_CODE ${voxelizer_SOURCE_DIR}/source/*.cpp)

ADD_EXECUTABLE(voxelizer ${SRC_CODE} ${HEADER_CODE})
if(OpenMP_CXX_FOUND)
  target_link_libraries(voxelizer PUBLIC OpenMP::OpenMP_CXX)
else()
  message(STATUS "OpenMP not found; building voxelizer without parallelism.")
endif()
