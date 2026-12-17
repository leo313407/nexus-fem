cmake_minimum_required(VERSION 3.28)
project(MyPhysics LANGUAGES CXX)
find_package(Nexus CONFIG REQUIRED)
nexus_add_physics_application(my_physics
    MODULE tutorial REGISTER registerTutorial
    SOURCES src/CubicStorage.cpp src/CubicBoundary.cpp src/Exchange.cpp src/WallExchange.cpp src/WallFlux.cpp src/LinearResistance.cpp src/WallTemperature.cpp src/NonlinearFlux.cpp src/LinearTemperature.cpp src/ConductiveLoss.cpp src/CubicReaction.cpp src/Conductivity.cpp src/register.cpp)
target_include_directories(my_physics PRIVATE include)
