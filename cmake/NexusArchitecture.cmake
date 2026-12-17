function(nexus_assert_framework_boundary)
    get_target_property(framework_links nexus_framework LINK_LIBRARIES)
    get_target_property(framework_interface_links nexus_framework INTERFACE_LINK_LIBRARIES)
    set(all_framework_links ${framework_links} ${framework_interface_links})
    foreach(link IN LISTS all_framework_links)
        if(link MATCHES "nexus_(diffusion|heat_transfer|neutronics|navier_stokes|porous_flow)")
            message(FATAL_ERROR "Nexus::Framework must not depend on physical module target ${link}")
        endif()
    endforeach()

    foreach(module_target IN ITEMS
            nexus_diffusion nexus_heat_transfer nexus_neutronics
            nexus_navier_stokes nexus_porous_flow)
        get_target_property(module_interface_includes
            ${module_target} INTERFACE_INCLUDE_DIRECTORIES)
        foreach(include_directory IN LISTS module_interface_includes)
            if(include_directory MATCHES "/modules/[^/]+/include")
                message(FATAL_ERROR
                    "Module ${module_target} must not propagate module include directory ${include_directory}")
            endif()
        endforeach()
    endforeach()
endfunction()
