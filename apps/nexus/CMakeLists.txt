set(NEXUS_OFFICIAL_MODULES
    Diffusion HeatTransfer Neutronics NavierStokes PorousFlow)
nexus_add_application(nexus MODULES ${NEXUS_OFFICIAL_MODULES})
set_property(TARGET nexus PROPERTY NEXUS_LAYER application)
