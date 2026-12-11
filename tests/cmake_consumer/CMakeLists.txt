cmake_minimum_required(VERSION 3.14)
project(quarticpp_consumer_smoke LANGUAGES CXX)

option(USE_SUBDIRECTORY "Consume quarticpp via add_subdirectory instead of find_package" OFF)

if(USE_SUBDIRECTORY)
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../.." "${CMAKE_CURRENT_BINARY_DIR}/quarticpp_sub")
else()
  find_package(quarticpp CONFIG REQUIRED)
endif()

add_executable(consumer_smoke main.cpp)
target_link_libraries(consumer_smoke PRIVATE quarticpp::quarticpp)

if(NOT MSVC)
  target_compile_options(consumer_smoke PRIVATE -Wall -Wextra -Werror)
endif()
