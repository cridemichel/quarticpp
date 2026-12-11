cmake_minimum_required(VERSION 3.14)

project(quarticpp
  VERSION 1.0.0
  DESCRIPTION "Header-only C++17 quartic polynomial solver (ACM TOMS Algorithm 1010)"
  LANGUAGES CXX
)

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(QUARTICPP_IS_TOP_LEVEL ON)
else()
  set(QUARTICPP_IS_TOP_LEVEL OFF)
endif()

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

option(QUARTICPP_BUILD_TESTS "Build quarticpp unit, contract, and stability tests" ${QUARTICPP_IS_TOP_LEVEL})
option(QUARTICPP_BUILD_EXAMPLES "Build standalone quartic example" OFF)
option(QUARTICPP_ENABLE_OPENMP "Enable optional quarticpp::omp target and OpenMP tests when available" ON)
option(QUARTICPP_ENABLE_FAST_MATH_TEST "Build and register -DFAST_MATH real solver test" ON)
option(QUARTICPP_ENABLE_WERROR "Treat compiler warnings as errors when building tests/examples" OFF)
option(QUARTICPP_ENABLE_NATIVE_ARCH "Enable -march=native on SIMD batch and fast-math tests" OFF)
option(QUARTICPP_INSTALL "Generate install target for quarticpp" ${QUARTICPP_IS_TOP_LEVEL})

set(QUARTICPP_PUBLIC_HEADERS
  pvector.hpp
  quartic.hpp
  quartic_batch.hpp
  quartic_batch_cmplx.hpp
  quartic_batch_warm.hpp
  quartic_batch_omp.hpp
  quartic_warm.hpp
)

# Zero-dependency C++17 header-only interface target
add_library(quarticpp INTERFACE)
add_library(quarticpp::quarticpp ALIAS quarticpp)

target_compile_features(quarticpp INTERFACE cxx_std_17)
target_include_directories(quarticpp INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/quarticpp>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

# Optional OpenMP companion interface target
set(QUARTICPP_HAS_OPENMP OFF)
set(QUARTICPP_EXPORT_TARGETS quarticpp)
if(QUARTICPP_ENABLE_OPENMP)
  find_package(OpenMP COMPONENTS CXX QUIET)
  if(OpenMP_CXX_FOUND)
    set(QUARTICPP_HAS_OPENMP ON)
    add_library(quarticpp_omp INTERFACE)
    add_library(quarticpp::omp ALIAS quarticpp_omp)
    target_link_libraries(quarticpp_omp INTERFACE quarticpp OpenMP::OpenMP_CXX)
    set_target_properties(quarticpp_omp PROPERTIES EXPORT_NAME omp)
    list(APPEND QUARTICPP_EXPORT_TARGETS quarticpp_omp)
  endif()
endif()

function(quarticpp_apply_warnings target_name)
  if(MSVC)
    target_compile_options(${target_name} PRIVATE /W4)
    if(QUARTICPP_ENABLE_WERROR)
      target_compile_options(${target_name} PRIVATE /WX)
    endif()
  else()
    target_compile_options(${target_name} PRIVATE -Wall -Wextra)
    if(QUARTICPP_ENABLE_WERROR)
      target_compile_options(${target_name} PRIVATE -Werror)
    endif()
  endif()
endfunction()

if(QUARTICPP_BUILD_EXAMPLES)
  add_executable(quartic_example quartic.cpp)
  target_link_libraries(quartic_example PRIVATE quarticpp::quarticpp)
  quarticpp_apply_warnings(quartic_example)
endif()

if(QUARTICPP_BUILD_TESTS)
  include(CTest)

  function(quarticpp_add_test name)
    add_executable(${name} ${ARGN})
    target_link_libraries(${name} PRIVATE quarticpp::quarticpp)
    quarticpp_apply_warnings(${name})
    add_test(NAME ${name} COMMAND ${name})
  endfunction()

  quarticpp_add_test(test_quartic_real tests/test_quartic_real.cpp)
  quarticpp_add_test(test_quartic_cmplx tests/test_quartic_cmplx.cpp)
  quarticpp_add_test(test_pvector tests/test_pvector.cpp)
  quarticpp_add_test(test_fast_math_kernels tests/test_fast_math_kernels.cpp)
  quarticpp_add_test(test_quartic_batch tests/test_quartic_batch.cpp)
  quarticpp_add_test(test_quartic_batch_cmplx tests/test_quartic_batch_cmplx.cpp)
  quarticpp_add_test(test_quartic_batch_warm tests/test_quartic_batch_warm.cpp)
  quarticpp_add_test(test_quartic_warm tests/test_quartic_warm.cpp)
  quarticpp_add_test(test_headers_odr tests/test_odr_a.cpp tests/test_odr_b.cpp)

  if(QUARTICPP_ENABLE_NATIVE_ARCH AND NOT MSVC)
    target_compile_options(test_fast_math_kernels PRIVATE -march=native)
    target_compile_options(test_quartic_batch PRIVATE -march=native)
    target_compile_options(test_quartic_batch_cmplx PRIVATE -march=native)
    target_compile_options(test_quartic_batch_warm PRIVATE -march=native)
  endif()

  if(QUARTICPP_ENABLE_FAST_MATH_TEST)
    quarticpp_add_test(test_quartic_real_fastmath tests/test_quartic_real.cpp)
    target_compile_definitions(test_quartic_real_fastmath PRIVATE FAST_MATH)
  endif()

  if(QUARTICPP_HAS_OPENMP)
    foreach(omp_pair
        "test_quartic_batch_omp;tests/test_quartic_batch.cpp"
        "test_quartic_batch_cmplx_omp;tests/test_quartic_batch_cmplx.cpp"
        "test_quartic_batch_warm_omp;tests/test_quartic_batch_warm.cpp")
      list(GET omp_pair 0 omp_target)
      list(GET omp_pair 1 omp_src)
      add_executable(${omp_target} ${omp_src})
      target_link_libraries(${omp_target} PRIVATE quarticpp::omp)
      quarticpp_apply_warnings(${omp_target})
      if(QUARTICPP_ENABLE_NATIVE_ARCH AND NOT MSVC)
        target_compile_options(${omp_target} PRIVATE -march=native)
      endif()
      add_test(NAME ${omp_target} COMMAND ${omp_target})
    endforeach()
  endif()
endif()

if(QUARTICPP_INSTALL)
  set(QUARTICPP_CMAKE_INSTALL_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/quarticpp")

  install(TARGETS ${QUARTICPP_EXPORT_TARGETS}
    EXPORT quarticppTargets
  )

  install(FILES ${QUARTICPP_PUBLIC_HEADERS}
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/quarticpp"
  )

  install(FILES LICENSE LICENSE-COMMERCIAL.md
    DESTINATION "${CMAKE_INSTALL_DOCDIR}"
  )

  install(EXPORT quarticppTargets
    FILE quarticppTargets.cmake
    NAMESPACE quarticpp::
    DESTINATION "${QUARTICPP_CMAKE_INSTALL_DIR}"
  )

  configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/quarticppConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/quarticppConfig.cmake"
    INSTALL_DESTINATION "${QUARTICPP_CMAKE_INSTALL_DIR}"
  )

  write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/quarticppConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
    ARCH_INDEPENDENT
  )

  install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/quarticppConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/quarticppConfigVersion.cmake"
    DESTINATION "${QUARTICPP_CMAKE_INSTALL_DIR}"
  )
endif()
