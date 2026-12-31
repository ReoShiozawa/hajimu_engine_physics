cmake_minimum_required(VERSION 3.20)
project(jp_engine_physics C)
set(CMAKE_C_STANDARD 11)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# ─── hajimu_plugin.h ───────────────────────────────────
find_path(HAJIMU_INCLUDE_DIR hajimu_plugin.h
    PATHS
        ${CMAKE_SOURCE_DIR}/../../jp/include
        ${CMAKE_SOURCE_DIR}/../jp/include
        /usr/local/include/hajimu
    REQUIRED)
message(STATUS "hajimu include: ${HAJIMU_INCLUDE_DIR}")

# ─── ターゲット ────────────────────────────────────────
set(SRCS
    src/phys.c
    src/plugin.c
)

add_library(engine_physics SHARED ${SRCS})

set_target_properties(engine_physics PROPERTIES
    PREFIX  ""
    SUFFIX  ".hjp"
    OUTPUT_NAME "engine_physics"
)

target_include_directories(engine_physics PRIVATE
    ${HAJIMU_INCLUDE_DIR}
    include
    src
)

# ─── リンク ────────────────────────────────────────────
if (APPLE)
    target_compile_definitions(engine_physics PRIVATE _USE_MATH_DEFINES)
    target_link_libraries(engine_physics PRIVATE
        "-framework CoreFoundation"
        m
    )
else()
    target_link_libraries(engine_physics PRIVATE m)
endif()

# The integration and query regressions use the same BUILD_TESTING switch as
# the contact tests and can run without the Hajimu runtime.
include(CTest)
if(BUILD_TESTING)
    add_executable(step_queries tests/test_step_queries.c src/phys.c)
    target_include_directories(step_queries PRIVATE include)
    if(NOT MSVC)
        target_link_libraries(step_queries PRIVATE m)
    endif()
    add_test(NAME step_queries COMMAND step_queries)
    add_executable(test_preview_mates tests/test_preview_mates.c src/phys.c)
    target_include_directories(test_preview_mates PRIVATE include)
    target_link_libraries(test_preview_mates PRIVATE m)
    add_test(NAME physics.preview_mates COMMAND test_preview_mates)
endif()

target_compile_options(engine_physics PRIVATE
    -O2 -Wall -Wextra -Wno-unused-parameter -Wno-missing-field-initializers
)

# The solver can be tested without dlopen or a language runtime. Compile from
# the same source, rather than reusing an installed/prebuilt plugin.
include(CTest)
if (BUILD_TESTING)
    add_executable(contact_regression tests/contact_regression.c src/phys.c)
    target_include_directories(contact_regression PRIVATE include)
    target_link_libraries(contact_regression PRIVATE m)
    add_test(NAME physics.contact COMMAND contact_regression)
endif()
