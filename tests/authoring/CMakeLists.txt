cmake_minimum_required(VERSION 3.28)
project(AuthoringQualification LANGUAGES CXX)
find_package(Nexus CONFIG REQUIRED)
nexus_add_physics_application(authoring_qualification
    MODULE tutorial REGISTER registerQualification
    SOURCES ../../modules/tutorial/src/ConductiveLoss.cpp ../../modules/tutorial/src/CubicReaction.cpp
            ../../modules/tutorial/src/Conductivity.cpp register.cpp)
target_include_directories(authoring_qualification PRIVATE . ../../modules/tutorial/include)
