cmake_minimum_required(VERSION 3.25)

# Enable C++20. You may raise the standard if you want
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# define project name, version
project(MolSim_GroupF VERSION 0.0.1 LANGUAGES CXX)

# let ccmake and cmake-gui offer the default build type options
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug;Release;RelWithDebInfo;MinSizeRel")

# set Release as the default build type if it is not yet set.
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING
            "Choose the type of build, options are: Debug Release RelWithDebInfo MinSizeRel." FORCE)
endif(NOT CMAKE_BUILD_TYPE)

if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    string(TOUPPER "${CMAKE_BUILD_TYPE}" _build_type_upper)
    set(_cxx_flags "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${_build_type_upper}}")
    if(NOT _cxx_flags MATCHES "(^|[ \t])-f(no-)?finite-math-only([ \t]|$)")
        add_compile_options(-fno-finite-math-only)
    endif ()
endif ()

option(ENABLE_ASAN "Build with address sanitization" OFF)
if(ENABLE_ASAN)
    add_compile_options(-fsanitize=address -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address)
endif()

# collect all cpp files
file(GLOB_RECURSE MY_SRC
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
    # header don't need to be included but this might be necessary for some IDEs
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.h"
)

# create make target
add_executable(MolSim ${MY_SRC})

target_include_directories(MolSim SYSTEM PRIVATE ${PROJECT_SOURCE_DIR}/external)

target_include_directories(MolSim
        PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/src
)

# activate all compiler warnings. Clean up your code :P
# depending on the compiler different flags are used
target_compile_options(MolSim
        PRIVATE
            $<$<CXX_COMPILER_ID:GNU,Clang,IntelLLVM>:-Wall;-Wextra>
            # disable some spam warnings for icpc...
            $<$<CXX_COMPILER_ID:Intel>:-w3 -wd383,981,1418,1572,2259>
)

# add additional modules
list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake/modules)

include(vtk)
include(clang-format)
include(doxygen)
include(spdlog)

#define the source files
add_library(
        Lib
        "${PROJECT_SOURCE_DIR}/src/ParticleContainer.cpp"
        "${PROJECT_SOURCE_DIR}/src/inputReader/YamlReader.cpp"
)

target_link_libraries(Lib PUBLIC spdlog::spdlog)
target_compile_definitions(Lib PUBLIC SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_${LOG_LEVEL})
target_include_directories(Lib PUBLIC "${PROJECT_SOURCE_DIR}/src")

target_link_libraries(MolSim PRIVATE Lib)

include(openmp)
include(tests)
include(yaml)
