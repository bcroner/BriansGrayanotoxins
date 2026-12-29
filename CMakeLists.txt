cmake_minimum_required(VERSION 3.20)
project(BriansGrayanotoxins VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(gtx_core STATIC src/ToxinModel.cpp)
target_include_directories(gtx_core PUBLIC include)

add_executable(gtx_sim src/main.cpp)
target_link_libraries(gtx_sim PRIVATE gtx_core)
