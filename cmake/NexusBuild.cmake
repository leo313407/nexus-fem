function(nexus_use_mfem_cuda target)
    get_property(nexus_cuda GLOBAL PROPERTY NEXUS_MFEM_USE_CUDA)
    if(NOT nexus_cuda)
        return()
    endif()

    # MFEM 4.9 compiles every C++ translation unit with nvcc when CUDA is
    # enabled. Its public class layout follows the same rule, so consumers must
    # not mix CXX and CUDA translation units that include MFEM headers.
    get_target_property(NEXUS_TARGET_SOURCES ${target} SOURCES)
    foreach(source IN LISTS NEXUS_TARGET_SOURCES)
        if(source MATCHES "\\.(cc|cpp|cxx)$")
            set_source_files_properties("${source}" PROPERTIES LANGUAGE CUDA)
        endif()
    endforeach()
    target_compile_options(${target} PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>)
    set_target_properties(${target} PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
endfunction()

function(nexus_configure_library target)
    target_include_directories(${target} PUBLIC
        "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/../framework/include"
        ${MPI_CXX_INCLUDE_DIRS}
        "${NEXUS_MPI_INCLUDE_DIR}")
    target_link_libraries(${target} PUBLIC mfem MPI::MPI_CXX yaml-cpp::yaml-cpp)
    target_compile_options(${target} PRIVATE $<$<CONFIG:Release>:-O3>)
    get_property(nexus_cuda GLOBAL PROPERTY NEXUS_MFEM_USE_CUDA)
    if(nexus_cuda)
        target_link_libraries(${target} PUBLIC CUDA::cudart)
    endif()
    nexus_use_mfem_cuda(${target})
endfunction()

function(nexus_configure_executable target)
    target_include_directories(${target} PRIVATE
        "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/../framework/include"
        ${MPI_CXX_INCLUDE_DIRS}
        "${NEXUS_MPI_INCLUDE_DIR}")
    set_target_properties(${target} PROPERTIES BUILD_RPATH_USE_ORIGIN ON)
    nexus_use_mfem_cuda(${target})
endfunction()
