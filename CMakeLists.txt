cmake_minimum_required(VERSION 3.25)
project(optio VERSION 1.1.0
        DESCRIPTION "European and American option pricing, Greeks and implied volatility in C++20"
        LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

option(OPTIO_WERROR      "Treat compiler warnings as errors (ON in CI)" OFF)
option(OPTIO_SANITIZE    "Enable ASan + UBSan in Debug builds"          ON)
option(OPTIO_NATIVE      "Tune Release builds for the host CPU"         ON)
option(OPTIO_BUILD_TESTS "Build unit tests"                             ON)

# Every target links optio_options, so all flags live in one place.
add_library(optio_options INTERFACE)
target_compile_options(optio_options INTERFACE -Wall -Wextra -Wpedantic -Wconversion -Wshadow)
if(OPTIO_WERROR)
  target_compile_options(optio_options INTERFACE -Werror)
endif()
if(OPTIO_SANITIZE)
  target_compile_options(optio_options INTERFACE
    "$<$<CONFIG:Debug>:-fsanitize=address,undefined;-fno-sanitize-recover=undefined;-fno-omit-frame-pointer>")
  target_link_options(optio_options INTERFACE "$<$<CONFIG:Debug>:-fsanitize=address,undefined>")
endif()
target_compile_options(optio_options INTERFACE "$<$<CONFIG:Release>:-O3>")
if(OPTIO_NATIVE)
  include(CheckCXXCompilerFlag)
  check_cxx_compiler_flag("-march=native" OPTIO_HAS_MARCH_NATIVE)
  check_cxx_compiler_flag("-mcpu=native" OPTIO_HAS_MCPU_NATIVE)
  if(OPTIO_HAS_MARCH_NATIVE)
    target_compile_options(optio_options INTERFACE "$<$<CONFIG:Release>:-march=native>")
  elseif(OPTIO_HAS_MCPU_NATIVE)
    target_compile_options(optio_options INTERFACE "$<$<CONFIG:Release>:-mcpu=native>")
  endif()
endif()

add_library(optio src/black_scholes.cpp src/black76.cpp src/implied_vol.cpp src/binomial.cpp
                  src/batch.cpp src/batch_pool.cpp src/chain.cpp)
target_include_directories(optio PUBLIC include)
find_package(Threads REQUIRED)
target_link_libraries(optio PUBLIC optio_options Threads::Threads)

add_executable(optio_cli apps/optio.cpp)
set_target_properties(optio_cli PROPERTIES OUTPUT_NAME optio)
target_link_libraries(optio_cli PRIVATE optio)
add_executable(optio_bench bench/bench.cpp)
target_link_libraries(optio_bench PRIVATE optio)

if(OPTIO_BUILD_TESTS)
  include(FetchContent)
  FetchContent_Declare(doctest
    GIT_REPOSITORY https://github.com/doctest/doctest.git
    GIT_TAG        v2.4.12
    GIT_SHALLOW    TRUE
    SYSTEM)
  FetchContent_MakeAvailable(doctest)

  enable_testing()
  add_executable(optio_tests
    tests/test_main.cpp tests/black_scholes_test.cpp tests/implied_vol_test.cpp
    tests/binomial_test.cpp tests/batch_test.cpp tests/fast_math_test.cpp
    tests/robustness_test.cpp tests/black76_test.cpp tests/batch_pool_test.cpp
    tests/implied_vol_batch_test.cpp tests/quantlib_test.cpp tests/chain_test.cpp
    tests/american_iv_test.cpp)
  target_link_libraries(optio_tests PRIVATE optio doctest::doctest)
  target_compile_definitions(optio_tests PRIVATE
    OPTIO_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/data")
  add_test(NAME optio_tests COMMAND optio_tests)
  # The CLI must read the committed synthetic chain and solve every row.
  add_test(NAME optio_chain_cli
    COMMAND optio_cli chain ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/synthetic_chain.csv
            --spot 100 --rate 0.04 --div 0.01)
  set_tests_properties(optio_chain_cli PROPERTIES
    PASS_REGULAR_EXPRESSION "194 quotes, 194 solved")
endif()
