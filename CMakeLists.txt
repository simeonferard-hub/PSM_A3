cmake_minimum_required(VERSION 3.16)
project(PSM_A3 C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)

option(ENABLE_COVERAGE "Enable gcov coverage" OFF)
option(BUILD_GUI "Build the Raylib app" ON)

include(FetchContent)

add_library(qfft STATIC src/math/qfft.c)
target_include_directories(qfft PUBLIC src/math)
if (UNIX)
    target_link_libraries(qfft PUBLIC m)
endif ()

add_library(flab STATIC src/services/fourier_lab.c)
target_include_directories(flab PUBLIC src/services)
target_link_libraries(flab PUBLIC qfft)

if (ENABLE_COVERAGE)
    target_compile_options(qfft PRIVATE --coverage -O0 -g)
    target_link_options(qfft PUBLIC --coverage)
    target_compile_options(flab PRIVATE --coverage -O0 -g)
    target_link_options(flab PUBLIC --coverage)
endif ()

if (BUILD_GUI)
    find_package(raylib QUIET)
    if (NOT raylib_FOUND)
        FetchContent_Declare(
                raylib
                GIT_REPOSITORY https://github.com/raysan5/raylib.git
                GIT_TAG 5.5
                GIT_SHALLOW TRUE
        )
        set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
        FetchContent_MakeAvailable(raylib)
    endif ()

    add_executable(PSM_A3 src/main.c src/gui/gui.c)
    target_include_directories(PSM_A3 PRIVATE src/gui)
    target_link_libraries(PSM_A3 PRIVATE flab raylib)
endif ()

FetchContent_Declare(
        unity
        GIT_REPOSITORY https://github.com/ThrowTheSwitch/Unity.git
        GIT_TAG v2.6.0
        GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(unity)

enable_testing()
add_executable(test_math tests/test_math.c)
target_link_libraries(test_math PRIVATE qfft unity)
add_test(NAME math_tests COMMAND test_math)

add_executable(test_services tests/test_services.c)
target_link_libraries(test_services PRIVATE flab unity)
add_test(NAME services_tests COMMAND test_services)