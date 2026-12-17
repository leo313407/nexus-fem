cmake_minimum_required(VERSION 3.28)
project(NeutronExample LANGUAGES CXX)
find_package(Nexus CONFIG REQUIRED)
nexus_add_physics_application(neutron_example MODULE neutron_example REGISTER registerNeutronExample
    SOURCES src/CrossSection.cpp src/Absorption.cpp src/register.cpp)
target_include_directories(neutron_example PRIVATE include)
