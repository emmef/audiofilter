cmake_minimum_required(VERSION 4.2.3)
project("audiofilter" VERSION 0.0.1 DESCRIPTION "Audio filter utilities header library (C++26)" LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 26)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if (MSVC)
    # warning level 4
    target_add_compile_options(/W4)
    # all warnings as errors
    target_add_compile_options(/WX)
else ()
    # lots of warnings
    add_compile_options(-Wall -Wextra -pedantic-errors -w)
    # all warnings as errors
    #add_compile_options(-Werror)
endif ()


# Define the interface (header-only) library

add_library(${PROJECT_NAME} INTERFACE)
target_compile_features(${PROJECT_NAME} INTERFACE cxx_std_26)
target_include_directories(${PROJECT_NAME} INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/src/include/
        TYPE INCLUDE)

# CMake package manager
set(myLibTargets ${PROJECT_NAME}Targets)
install(TARGETS ${PROJECT_NAME} EXPORT ${myLibTargets})
install(EXPORT ${myLibTargets}
        NAMESPACE ${PROJECT_NAME}::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME})

# Package config
configure_file(pkg-config/${PROJECT_NAME}.pc.in ${PROJECT_NAME}.pc @ONLY)
install(FILES ${CMAKE_BINARY_DIR}/${PROJECT_NAME}.pc DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/pkgconfig)


# Define headers
set(PROJECT_HEADERS
        src/include/audiofilter/biquad.h
        src/include/audiofilter/butterworth.h
        src/include/audiofilter/iir_filter.h
        src/include/audiofilter/arrays.h
        src/include/audiofilter/filter.h
        src/include/audiofilter/frequency.h
        src/include/audiofilter/integration.h
        src/include/audiofilter/envelopes.h
        src/include/audiofilter/weighing.h
        src/include/audiofilter/circular_buffer.h
        src/include/audiofilter/average.h
        src/include/audiofilter/circular.h
)

# Test target

find_package(Catch2 3 QUIET)

set(TEST_ALL ${PROJECT_HEADERS}
        src/reference/biquad/biquad.h
        src/reference/butterworth/bwhp.c
        src/reference/butterworth/bwlp.c
        src/reference/butterworth/iir.h
        src/reference/butterworth/liir.c
        src/test/iir/biquad_calculations_verify_with_reference.cpp
        src/test/iir/IirTestUtils.h
        src/test/iir/block_calculations_verify_with_single.cpp
        src/test/iir/biquad_coefficients_verify_with_reference.cpp
        src/test/iir/butterworth_tests.cpp
        src/test/iir/iir_filter_equivalent_to_separate.cpp
        src/test/include/utils.h
        src/test/integrator_test.cpp
        src/test/envelope-square-tests.cpp
        src/test/circular-tests.cpp
        src/test/average-tests.cpp
)

if (Catch2_FOUND)
    # Create unit tests. This executable will not be installed.
    set(TEST_PROJECT "test")
    add_executable(${TEST_PROJECT} src/test/test.cpp ${TEST_ALL})
    target_include_directories(${TEST_PROJECT} BEFORE PRIVATE src/include/ src/reference/ src/test/include)
    target_compile_features(${TEST_PROJECT} PUBLIC cxx_std_26)
    target_link_libraries(${TEST_PROJECT} PRIVATE Catch2::Catch2WithMain stdc++ m)
    target_compile_definitions(${TEST_PROJECT} PRIVATE IIR_BIQUAD_FALLBACK_DISABLE=true)

endif ()

find_package(PkgConfig REQUIRED)
pkg_check_modules(PIPEWIRE REQUIRED libpipewire-0.3)

set(demo_project "background-music")
add_executable(${demo_project} src/demo/background-music.cpp
        src/demo/detection.h)
target_include_directories(${demo_project} BEFORE PRIVATE src/include/ ${PIPEWIRE_INCLUDE_DIRS})
target_compile_features(${demo_project} PUBLIC cxx_std_26)
target_link_libraries(${demo_project} PUBLIC ${PIPEWIRE_LIBRARIES} stdc++ m)
target_compile_definitions(${demo_project} PRIVATE AUDIOFILTER_WEIGH_SPREAD_DEBUG_PRINT=true)
