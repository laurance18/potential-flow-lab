# pfl_core3d: the physics of the 3D mode, next to pfl_core's 2D one. Like it, no OpenGL, GLFW or ImGui.
# From pfl_core it only takes what does not depend on the dimension (threads, the particle integrator).
add_library(pfl_core3d STATIC
    vec3.hpp
    elements.hpp elements.cpp
    vortex_lattice.hpp vortex_lattice.cpp
    panel_method.hpp panel_method.cpp
    panel_groups.hpp panel_groups.cpp
    surface_solver.hpp surface_solver.cpp
    flow_field.hpp flow_field.cpp
    slice.hpp slice.cpp
    parameters.hpp parameters.cpp
    sweep.hpp sweep.cpp
    camera.hpp camera.cpp
    scene.hpp scene.cpp
    streamlines.hpp streamlines.cpp
    particles.hpp particles.cpp
    dye.hpp dye.cpp
    mesh.hpp mesh.cpp
    verification.hpp verification.cpp)
target_include_directories(pfl_core3d PUBLIC "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(pfl_core3d PUBLIC pfl_core)
pfl_set_warnings(pfl_core3d)
