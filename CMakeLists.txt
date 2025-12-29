cmake_minimum_required(VERSION 4.0)
project(MeanShift)

set(CMAKE_CXX_STANDARD 23)

add_executable(MeanShift main.cpp
        MeanShift.cpp
        MeanShift.h)
