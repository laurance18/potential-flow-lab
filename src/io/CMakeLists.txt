# pfl_io: scene save/load (JSON), the built-in example scenes, CSV data export and the GIF encoder.
# No graphics, so the unit tests link it too.
pfl_embed_resources(pfl_examples
    BASE_DIR "${PROJECT_SOURCE_DIR}"
    NAMESPACE examples
    FILES
        examples/uniform_45deg.json
        examples/rankine_half_body.json
        examples/rankine_oval.json
        examples/cylinder.json
        examples/lifting_cylinder.json
        examples/source_near_wall.json
        examples/channel_source.json
        examples/source_sink_vortex.json
        examples/free_vortex_pair.json
        examples/free_vortex_dipole.json
        examples/free_vortex_wall.json
        examples/free_vortex_collapse.json
        examples/free_patches_merge.json
        examples/free_patches_orbit.json
        examples/corner_flow_90deg.json
        examples/flat_plate_edge.json
        examples/panel_cylinder.json
        examples/panel_ellipse.json
        examples/panel_lifting_cylinder.json
        examples/panel_bluff_bodies.json
        examples/panel_naca2412.json
        examples/panel_drawn_shape.json
        examples/thin_flat_plate.json
        examples/thin_naca2412.json
        examples/thin_airfoil_and_body.json
        examples/3d/sphere.json
        examples/3d/rankine_half_body.json
        examples/3d/rankine_ovoid.json
        examples/3d/sphere_over_ground.json
        examples/3d/two_spheres.json
        examples/3d/source_and_sink.json
        examples/3d/vortex_ring.json
        examples/3d/vortex_ring_ground.json
        examples/3d/swirling_flow.json
        examples/3d/wing_rectangular.json
        examples/3d/wing_tip_dye.json
        examples/3d/wing_swept.json
        examples/3d/wing_delta.json
        examples/3d/wing_elliptical.json
        examples/3d/wing_and_tail.json
        examples/3d/wing_ground_effect.json
        examples/3d/wing_formation.json
        examples/3d/body_ellipsoid.json
        examples/3d/body_fuselage.json
        examples/3d/body_dome.json
        examples/3d/body_and_wing.json)

add_library(pfl_io STATIC
    scene_io.hpp scene_io.cpp
    examples.hpp examples.cpp
    scene3d_io.hpp scene3d_io.cpp
    data_export3d.hpp data_export3d.cpp
    verification_checks3d.hpp verification_checks3d.cpp
    airfoil_io.hpp airfoil_io.cpp
    data_export.hpp data_export.cpp
    verification_checks.hpp verification_checks.cpp
    gif_writer.hpp gif_writer.cpp)
target_include_directories(pfl_io PUBLIC "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(pfl_io PUBLIC pfl_core pfl_core3d PRIVATE nlohmann_json::nlohmann_json pfl_examples)
pfl_set_warnings(pfl_io)
