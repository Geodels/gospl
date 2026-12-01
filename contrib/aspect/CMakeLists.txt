# goSPL mesh-deformation plugin for ASPECT (shared library libgospl.so).
#
#   cmake -D Aspect_DIR=<ASPECT build directory> \
#         -D Python3_EXECUTABLE=<the python ASPECT was configured with> .
#   make
#
# ASPECT must be configured with ASPECT_WITH_PYTHON=ON. See README.md.

cmake_minimum_required(VERSION 3.18)

find_package(Aspect 3.0.0 QUIET HINTS ${Aspect_DIR} ../ ../../ $ENV{ASPECT_DIR})
if (NOT Aspect_FOUND)
  message(FATAL_ERROR "\n"
  "Could not find a valid ASPECT build/installation directory. "
  "Please specify the directory where you are building ASPECT by passing\n"
  "   -D Aspect_DIR=<path to ASPECT>\n"
  "to cmake or by setting the environment variable ASPECT_DIR in your shell "
  "before calling cmake.")
endif ()

DEAL_II_INITIALIZE_CACHED_VARIABLES()
set(TARGET "gospl")
project(${TARGET})

add_library(${TARGET} SHARED gospl.cc)
ASPECT_SETUP_PLUGIN(${TARGET})

# Python and numpy C headers: use the same Python as ASPECT
# (-D Python3_EXECUTABLE=...), the one goSPL is installed in.
find_package(Python3 REQUIRED COMPONENTS Interpreter Development NumPy)
target_include_directories(${TARGET} PRIVATE ${Python3_INCLUDE_DIRS} ${Python3_NumPy_INCLUDE_DIRS})
target_link_libraries(${TARGET} Python3::Python)
