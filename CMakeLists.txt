cmake_minimum_required(VERSION 3.16)

project(delabella LANGUAGES CXX VERSION 2.0)

include(GNUInstallDirs)

if (NOT DEFINED CMAKE_POSITION_INDEPENDENT_CODE)
    set(CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()

add_library(${PROJECT_NAME} ${PROJECT_SOURCE_DIR}/delabella.cpp)

target_include_directories(${PROJECT_NAME} PUBLIC ${PROJECT_SOURCE_DIR})

target_compile_features(${PROJECT_NAME} PRIVATE cxx_std_14)

# predicates are exact only if operations are done as written
if (MSVC)
    set(DELABELLA_EXACT /fp:precise)
elseif (CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
    set(DELABELLA_EXACT -fp-model precise -no-fma)
elseif (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
    set(DELABELLA_EXACT -fno-fast-math -ffp-contract=off)
endif()
target_compile_options(${PROJECT_NAME} PRIVATE ${DELABELLA_EXACT})

set_target_properties(${PROJECT_NAME} PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR})

add_library(delabella::delabella ALIAS delabella)

install(FILES ${PROJECT_SOURCE_DIR}/delabella.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(TARGETS ${PROJECT_NAME}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})

option(DELABELLA_BUILD_TESTS "Build the test program" OFF)

if (DELABELLA_BUILD_TESTS)
    enable_testing()
    add_executable(delabella_test ${PROJECT_SOURCE_DIR}/tests/delabella_test.cpp)
    target_link_libraries(delabella_test PRIVATE ${PROJECT_NAME})
    add_test(NAME delabella_test COMMAND delabella_test)

    # not linked with the library, they choose how to get rounding errors of products
    add_executable(predicates_test ${PROJECT_SOURCE_DIR}/tests/predicates_test.cpp)
    add_executable(predicates_fma_test ${PROJECT_SOURCE_DIR}/tests/predicates_test.cpp)
    target_compile_definitions(predicates_fma_test PRIVATE PREDICATES_TEST_FMA)
    foreach (TEST_NAME predicates_test predicates_fma_test)
        target_compile_features(${TEST_NAME} PRIVATE cxx_std_14)
        target_compile_options(${TEST_NAME} PRIVATE ${DELABELLA_EXACT})
        add_test(NAME ${TEST_NAME} COMMAND ${TEST_NAME})
    endforeach()
endif()
