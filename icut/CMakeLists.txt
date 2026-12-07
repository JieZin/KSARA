cmake_minimum_required(VERSION 3.16)

project(ParsimoniousKClub LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT DEFINED GUROBI_HOME)
  if(DEFINED ENV{GUROBI_HOME})
    set(GUROBI_HOME "$ENV{GUROBI_HOME}")
  elseif(EXISTS "/opt/gurobi1302/linux64")
    set(GUROBI_HOME "/opt/gurobi1302/linux64")
  endif()
endif()

find_path(GUROBI_INCLUDE_DIR
  NAMES gurobi_c++.h
  HINTS "${GUROBI_HOME}/include"
)

find_library(GUROBI_CXX_LIBRARY
  NAMES gurobi_c++ gurobi_g++8.5
  HINTS "${GUROBI_HOME}/lib"
)

find_library(GUROBI_LIBRARY
  NAMES gurobi130 gurobi
  HINTS "${GUROBI_HOME}/lib"
)

if(NOT GUROBI_INCLUDE_DIR OR NOT GUROBI_CXX_LIBRARY OR NOT GUROBI_LIBRARY)
  message(FATAL_ERROR
    "Could not find Gurobi C++ libraries. Set GUROBI_HOME, for example "
    "-DGUROBI_HOME=/opt/gurobi1302/linux64")
endif()

find_package(Threads REQUIRED)

add_executable(kclub
  main.cpp
  GRBInterface.cpp
  KGraph.cpp
  ConnectorEnumeration.cpp
)

target_include_directories(kclub PRIVATE "${GUROBI_INCLUDE_DIR}")
target_link_libraries(kclub PRIVATE "${GUROBI_CXX_LIBRARY}" "${GUROBI_LIBRARY}" Threads::Threads)

if(GUROBI_HOME)
  set_target_properties(kclub PROPERTIES
    BUILD_RPATH "${GUROBI_HOME}/lib"
    INSTALL_RPATH "${GUROBI_HOME}/lib"
  )
endif()
