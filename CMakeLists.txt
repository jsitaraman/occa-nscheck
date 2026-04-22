cmake_minimum_required(VERSION 3.10)
project(nscheck-occa LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Build type
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_FLAGS_RELEASE "-O3")
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0")

# OCCA (optional - the mini-app works without it for now,
# using host-side C++ implementations)
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(OCCA QUIET occa)
endif()

if(OCCA_FOUND)
  message(STATUS "Found OCCA: ${OCCA_LIBRARIES}")
  add_definitions(-DUSE_OCCA)
  include_directories(${OCCA_INCLUDE_DIRS})
  link_directories(${OCCA_LIBRARY_DIRS})
else()
  message(STATUS "OCCA not found - building host-only version")
endif()

# Main executable
add_executable(nscheck nscheck.cpp)
target_include_directories(nscheck PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

if(OCCA_FOUND)
  target_link_libraries(nscheck ${OCCA_LIBRARIES})
endif()

target_link_libraries(nscheck m)

# Install kernel files alongside the binary
install(TARGETS nscheck DESTINATION bin)
install(DIRECTORY kernels DESTINATION share/nscheck-occa)
install(FILES verify.input DESTINATION share/nscheck-occa)
