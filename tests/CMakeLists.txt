# pfl_tests: doctest unit tests. Links only the graphics-free libraries (core, io).
add_executable(pfl_tests test_main.cpp test_core.cpp test_flow.cpp test_scene.cpp test_history.cpp test_surface.cpp test_dye.cpp
    test_sweep.cpp test_gif.cpp test_verification.cpp test_panel.cpp test_vortex_sheet.cpp test_vortex_motion.cpp test_vortex_patch.cpp test_parallel.cpp
    test_flow3d.cpp test_wing.cpp test_panel3d.cpp test_body3d.cpp test_scene3d.cpp test_sweep3d.cpp test_verification3d.cpp)
target_link_libraries(pfl_tests PRIVATE pfl_core pfl_core3d pfl_io doctest::doctest)
pfl_set_warnings(pfl_tests)
add_test(NAME pfl_tests COMMAND pfl_tests)
target_compile_definitions(pfl_tests PRIVATE PFL_EXAMPLES_DIR="${PROJECT_SOURCE_DIR}/examples")
