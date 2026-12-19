cmake_minimum_required(VERSION 3.16)
project(she_sim LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Geant4 REQUIRED)
include(${Geant4_USE_FILE})

add_executable(she_sim she_sim.cc)
target_link_libraries(she_sim ${Geant4_LIBRARIES})
