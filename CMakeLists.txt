cmake_minimum_required(VERSION 3.16)
project(EndCorelib CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(USE_SYMENGINE    "Enable SymEngine for algebraic expansion of the right-hand side" OFF)
option(BUILD_CAPD_TOOLS "Build EndCoreaudit and capdref, which need CAPD"                  OFF)

# ────────────────────────────────────────────────────────────────────────────
#  Optional: SymEngine
# ────────────────────────────────────────────────────────────────────────────
if(USE_SYMENGINE)
    find_package(SymEngine REQUIRED)
    message(STATUS "SymEngine found: ${SYMENGINE_INCLUDE_DIRS}")
endif()

# ────────────────────────────────────────────────────────────────────────────
#  EndCorelib and EndCoretraj: a C++17 compiler is all they need.
#  -ffp-contract=off: the interval arithmetic of src/core/ needs every
#  floating-point operation as written, without fused multiply-add.
# ────────────────────────────────────────────────────────────────────────────
function(EndCorelib_configure tgt)
    target_compile_options(${tgt} PRIVATE -Wall -O2 -ffp-contract=off)
    if(USE_SYMENGINE)
        target_compile_definitions(${tgt} PRIVATE HAVE_SYMENGINE)
        target_include_directories(${tgt} PRIVATE ${SYMENGINE_INCLUDE_DIRS})
        target_link_libraries(${tgt} PRIVATE symengine gmp mpfr mpc)
    endif()
endfunction()

add_executable(EndCorelib src/EndCorelib.cpp)
EndCorelib_configure(EndCorelib)

# Validated trajectory printer used for Figure 1 (top row) and make verify.
add_executable(EndCoretraj src/tools/trajectory.cpp)
EndCorelib_configure(EndCoretraj)

set(ENDCORELIB_TARGETS EndCorelib EndCoretraj)

# ────────────────────────────────────────────────────────────────────────────
#  Optional: the CAPD-based tools (-DBUILD_CAPD_TOOLS=ON)
#     EndCoreaudit  box-by-box check of a cover (src/repro/audit_cover.sh)
#     capdref       the CAPD reference integrator of repro/competitors/
#  An installed CAPD is used through capd-config; otherwise CAPD is
#  downloaded from GitHub and built first.
# ────────────────────────────────────────────────────────────────────────────
if(BUILD_CAPD_TOOLS)
    find_program(CAPD_CONFIG NAMES capd-config)
    if(CAPD_CONFIG)
        execute_process(COMMAND ${CAPD_CONFIG} --cflags
                        OUTPUT_VARIABLE CAPD_CFLAGS OUTPUT_STRIP_TRAILING_WHITESPACE)
        execute_process(COMMAND ${CAPD_CONFIG} --libs
                        OUTPUT_VARIABLE CAPD_LIBS   OUTPUT_STRIP_TRAILING_WHITESPACE)
        message(STATUS "Found CAPD via capd-config: ${CAPD_CONFIG}")
        add_library(capd_import INTERFACE)
        separate_arguments(CAPD_CFLAGS_LIST NATIVE_COMMAND "${CAPD_CFLAGS}")
        separate_arguments(CAPD_LIBS_LIST   NATIVE_COMMAND "${CAPD_LIBS}")
        target_compile_options(capd_import INTERFACE ${CAPD_CFLAGS_LIST})
        target_link_libraries( capd_import INTERFACE ${CAPD_LIBS_LIST})
    else()
        include(FetchContent)
        message(STATUS "Fetching CAPD from GitHub (first build may take several minutes)...")
        FetchContent_Declare(
            capd
            GIT_REPOSITORY https://github.com/CAPDGroup/CAPD.git
            GIT_TAG        master
            GIT_SHALLOW    TRUE
        )
        set(CAPD_BUILD_TESTS     OFF CACHE BOOL "" FORCE)
        set(CAPD_BUILD_EXAMPLES  OFF CACHE BOOL "" FORCE)
        FetchContent_MakeAvailable(capd)
        add_library(capd_import INTERFACE)
        if(TARGET capd)
            target_link_libraries(capd_import INTERFACE capd)
        elseif(TARGET CAPD::capd)
            target_link_libraries(capd_import INTERFACE CAPD::capd)
        else()
            message(FATAL_ERROR "Could not find a CAPD target after FetchContent. "
                                "Install CAPD and put capd-config on the PATH.")
        endif()
    endif()

    # -frounding-math: CAPD's interval arithmetic switches the rounding mode.
    function(EndCorelib_configure_capd tgt)
        target_link_libraries(${tgt} PRIVATE capd_import)
        target_compile_options(${tgt} PRIVATE -Wall -O2 -frounding-math)
        if(USE_SYMENGINE)
            target_compile_definitions(${tgt} PRIVATE HAVE_SYMENGINE)
            target_include_directories(${tgt} PRIVATE ${SYMENGINE_INCLUDE_DIRS})
            target_link_libraries(${tgt} PRIVATE symengine gmp mpfr mpc)
        endif()
    endfunction()

    add_executable(EndCoreaudit src/tools/audit_cover.cpp)
    EndCorelib_configure_capd(EndCoreaudit)
    add_executable(capdref src/repro/competitors/capd_compare.cpp)
    EndCorelib_configure_capd(capdref)
    list(APPEND ENDCORELIB_TARGETS EndCoreaudit capdref)
endif()

# ────────────────────────────────────────────────────────────────────────────
#  Self-test:  ctest    (or: bash src/repro/check.sh)
# ────────────────────────────────────────────────────────────────────────────
enable_testing()
add_test(NAME selftest
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/src/repro/check.sh
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(selftest PROPERTIES
         ENVIRONMENT "ENDCORELIB=$<TARGET_FILE:EndCorelib>")

# ────────────────────────────────────────────────────────────────────────────
#  Install
# ────────────────────────────────────────────────────────────────────────────
install(TARGETS ${ENDCORELIB_TARGETS} DESTINATION bin)
install(DIRECTORY src/core/ DESTINATION include/EndCorelib/core)
install(FILES
    src/types.h src/progress.h src/symparse.h src/stepAB.h
    src/extend.h src/refine.h src/endcover.h src/boundary.h
    DESTINATION include/EndCorelib)
install(DIRECTORY src/examples/ DESTINATION share/EndCorelib/examples)
