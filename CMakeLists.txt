cmake_minimum_required(VERSION 3.28)
project(FactsOnOpticFlow VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  message(WARNING "The supported compiler is GCC/g++; this compiler is not the validated target.")
endif()
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
find_package(Eigen3 3.4 REQUIRED NO_MODULE)
include(CTest)
option(FOF_ENABLE_SANITIZERS "Enable GCC address/undefined sanitizers" OFF)

find_package(Git QUIET)
set(FOF_SOURCE_REVISION "unknown")
set(FOF_SOURCE_DIRTY "unknown")
if(Git_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
  execute_process(COMMAND "${GIT_EXECUTABLE}" rev-parse HEAD
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" OUTPUT_VARIABLE FOF_SOURCE_REVISION
    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  execute_process(COMMAND "${GIT_EXECUTABLE}" status --porcelain
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" OUTPUT_VARIABLE _fof_git_status ERROR_QUIET)
  if(_fof_git_status STREQUAL "")
    set(FOF_SOURCE_DIRTY "false")
  else()
    set(FOF_SOURCE_DIRTY "true")
  endif()
endif()
configure_file(cmake/build_info.hpp.in generated/fof/build_info.hpp @ONLY)

add_library(fof_build_options INTERFACE)
target_compile_options(fof_build_options INTERFACE -Wall -Wextra -Wpedantic)
if(FOF_ENABLE_SANITIZERS)
  if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(FATAL_ERROR "Sanitizer configuration is supported with GCC only.")
  endif()
  target_compile_options(fof_build_options INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(fof_build_options INTERFACE -fsanitize=address,undefined)
endif()

add_library(fof_core src/solver.cpp)
target_include_directories(fof_core PUBLIC include "${CMAKE_CURRENT_BINARY_DIR}/generated")
target_link_libraries(fof_core PUBLIC Eigen3::Eigen fof_build_options)

add_library(fof_experiments src/simulation.cpp src/evaluation.cpp src/experiments.cpp src/io.cpp)
target_link_libraries(fof_experiments PUBLIC fof_core)

add_executable(fof app/main.cpp)
target_link_libraries(fof PRIVATE fof_experiments)

if(BUILD_TESTING)
  add_executable(fof_test_solver tests/test_solver.cpp)
  target_link_libraries(fof_test_solver PRIVATE fof_core)
  add_test(NAME solver COMMAND fof_test_solver)

  add_executable(fof_test_experiments tests/test_experiments.cpp)
  target_link_libraries(fof_test_experiments PRIVATE fof_experiments)
  add_test(NAME experiments COMMAND fof_test_experiments)

  find_package(Python3 3.9 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME cli COMMAND "${Python3_EXECUTABLE}"
      "${PROJECT_SOURCE_DIR}/tests/test_cli.py" "$<TARGET_FILE:fof>")
    execute_process(COMMAND "${Python3_EXECUTABLE}" -c "import matplotlib"
      RESULT_VARIABLE _fof_matplotlib_status OUTPUT_QUIET ERROR_QUIET)
    if(_fof_matplotlib_status EQUAL 0)
      add_test(NAME plotting COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tests/test_plotting.py")
      set_tests_properties(plotting PROPERTIES ENVIRONMENT "MPLBACKEND=Agg")
    else()
      message(STATUS "Matplotlib is unavailable: plotting test is not registered.")
    endif()
  endif()
endif()
install(TARGETS fof RUNTIME DESTINATION bin)
