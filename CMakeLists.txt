cmake_minimum_required(VERSION 3.16)
project(cad VERSION 0.1.0 DESCRIPTION "C++17 solid modelling kernel" LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(CAD_BUILD_EXAMPLES "Build the example programs" ON)
option(CAD_BUILD_TESTS "Build the unit tests" ON)

add_library(cad
  src/polygon.cpp
  src/solid.cpp
  src/csg.cpp
  src/primitives.cpp
  src/sweep.cpp
  src/earcut.cpp
  src/pattern.cpp
  src/sdf.cpp
  src/sdf_mesh.cpp
  src/mesh.cpp
  src/render.cpp
  src/script.cpp
  src/io.cpp
  src/brep.cpp
  src/brep_boolean.cpp src/brep_blend.cpp src/brep_reshape.cpp src/brep_sweep.cpp src/brep_spline.cpp src/nurbs.cpp src/nurbs_trim.cpp src/nurbs_network.cpp src/nurbs_offset.cpp src/nurbs_blend.cpp
    src/nurbs_assembly.cpp
  src/step.cpp
  src/step_assembly.cpp
)
add_library(cad::cad ALIAS cad)
find_package(Threads REQUIRED)
target_include_directories(cad PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cad PUBLIC Threads::Threads)
if(MSVC)
  target_compile_options(cad PRIVATE /W4)
else()
  target_compile_options(cad PRIVATE -Wall -Wextra -Wpedantic)
endif()

# Command-line tool: evaluate, mesh, export and render model files.
add_executable(cad_cli tools/cad_cli.cpp)
set_target_properties(cad_cli PROPERTIES OUTPUT_NAME cad)
target_link_libraries(cad_cli PRIVATE cad::cad)

# The modelling window: SDL2 opens it, OpenGL draws the model, Dear ImGui
# (sources in third_party/imgui) draws the panels.
option(CAD_BUILD_GUI "Build the modelling window (needs SDL2 and OpenGL)" ON)
if(CAD_BUILD_GUI)
  find_package(SDL2 CONFIG QUIET)
  find_package(OpenGL QUIET)
  if(SDL2_FOUND AND OpenGL_FOUND)
    set(IMGUI_DIR ${CMAKE_CURRENT_SOURCE_DIR}/third_party/imgui)
    add_library(imgui STATIC
      ${IMGUI_DIR}/imgui.cpp ${IMGUI_DIR}/imgui_draw.cpp ${IMGUI_DIR}/imgui_tables.cpp
      ${IMGUI_DIR}/imgui_widgets.cpp ${IMGUI_DIR}/misc/cpp/imgui_stdlib.cpp
      ${IMGUI_DIR}/backends/imgui_impl_sdl2.cpp ${IMGUI_DIR}/backends/imgui_impl_opengl3.cpp)
    target_include_directories(imgui SYSTEM PUBLIC ${IMGUI_DIR})
    target_compile_definitions(imgui PUBLIC GL_SILENCE_DEPRECATION)
    target_link_libraries(imgui PUBLIC SDL2::SDL2 OpenGL::GL)
    add_executable(cad_gui tools/cad_gui.cpp)
    target_link_libraries(cad_gui PRIVATE cad::cad imgui)
    if(NOT MSVC)
      target_compile_options(cad_gui PRIVATE -Wall -Wextra -Wpedantic)
    endif()
  else()
    message(STATUS "cad_gui is not built: SDL2 or OpenGL was not found")
  endif()
endif()

# The same modeller as a page in the browser: a local server around the
# kernel, no dependencies. Shares its operations with cad_gui (tools/gui_core.hpp).
if(UNIX)
  add_executable(cad_web tools/cad_web.cpp)
  target_link_libraries(cad_web PRIVATE cad::cad)
  target_compile_options(cad_web PRIVATE -Wall -Wextra -Wpedantic)
  target_compile_definitions(cad_web PRIVATE
    CAD_WEB_PAGE="${CMAKE_CURRENT_SOURCE_DIR}/tools/web/index.html")
endif()

if(CAD_BUILD_EXAMPLES)
  add_executable(cad_demo examples/demo.cpp)
  target_link_libraries(cad_demo PRIVATE cad::cad)
  add_executable(cad_benz examples/benz.cpp)
  target_link_libraries(cad_benz PRIVATE cad::cad)
  add_executable(cad_freighter examples/freighter.cpp)
  target_link_libraries(cad_freighter PRIVATE cad::cad)
  add_executable(cad_rocket examples/rocket.cpp)
  target_link_libraries(cad_rocket PRIVATE cad::cad)
  add_executable(cad_fighter examples/fighter.cpp)
  target_link_libraries(cad_fighter PRIVATE cad::cad)
  add_executable(cad_nist_gearbox examples/nist_gearbox.cpp)
  target_link_libraries(cad_nist_gearbox PRIVATE cad::cad)
  add_executable(cad_step_import examples/step_import.cpp)
  target_link_libraries(cad_step_import PRIVATE cad::cad)
  add_executable(cad_features examples/features.cpp)
  target_link_libraries(cad_features PRIVATE cad::cad)
  add_executable(cad_gearmotor examples/gearmotor.cpp)
  target_link_libraries(cad_gearmotor PRIVATE cad::cad)
  add_executable(cad_robot_cell examples/robot_cell.cpp)
  target_link_libraries(cad_robot_cell PRIVATE cad::cad)
  add_executable(cad_genset examples/genset.cpp)
  target_link_libraries(cad_genset PRIVATE cad::cad)
  add_executable(cad_tbm examples/tbm.cpp)
  target_link_libraries(cad_tbm PRIVATE cad::cad)
add_executable(cad_turbofan examples/turbofan.cpp)
target_link_libraries(cad_turbofan PRIVATE cad::cad)
add_executable(cad_marine examples/marine_engine.cpp)
target_link_libraries(cad_marine PRIVATE cad::cad)
add_executable(cad_excavator examples/excavator.cpp)
target_link_libraries(cad_excavator PRIVATE cad::cad)
add_executable(cad_jackup examples/jackup.cpp)
target_link_libraries(cad_jackup PRIVATE cad::cad)
add_executable(cad_port examples/port.cpp)
target_link_libraries(cad_port PRIVATE cad::cad)
add_executable(cad_bridge examples/bridge.cpp)
target_link_libraries(cad_bridge PRIVATE cad::cad)
add_executable(cad_wind_turbine examples/wind_turbine.cpp)
target_link_libraries(cad_wind_turbine PRIVATE cad::cad)
add_executable(cad_hydropower examples/hydropower.cpp)
target_link_libraries(cad_hydropower PRIVATE cad::cad)
add_executable(cad_turbocharger examples/turbocharger.cpp)
target_link_libraries(cad_turbocharger PRIVATE cad::cad)
add_executable(cad_watch examples/watch.cpp)
target_link_libraries(cad_watch PRIVATE cad::cad)
add_executable(cad_radial_engine examples/radial_engine.cpp)
target_link_libraries(cad_radial_engine PRIVATE cad::cad)
add_executable(cad_injector_plate examples/injector_plate.cpp)
target_link_libraries(cad_injector_plate PRIVATE cad::cad)
add_executable(cad_cold_plate examples/cold_plate.cpp)
target_link_libraries(cad_cold_plate PRIVATE cad::cad)
add_executable(cad_tube_sheet examples/tube_sheet.cpp)
target_link_libraries(cad_tube_sheet PRIVATE cad::cad)
add_executable(cad_showerhead examples/showerhead.cpp)
target_link_libraries(cad_showerhead PRIVATE cad::cad)
add_executable(cad_spinneret examples/spinneret.cpp)
target_link_libraries(cad_spinneret PRIVATE cad::cad)
add_executable(cad_pin_chuck examples/pin_chuck.cpp)
target_link_libraries(cad_pin_chuck PRIVATE cad::cad)
add_executable(cad_gpu_cooler examples/gpu_cooler.cpp)
target_link_libraries(cad_gpu_cooler PRIVATE cad::cad)
add_executable(cad_dual_cold_plate examples/dual_cold_plate.cpp)
target_link_libraries(cad_dual_cold_plate PRIVATE cad::cad)
add_executable(cad_wavy_cold_plate examples/wavy_cold_plate.cpp)
target_link_libraries(cad_wavy_cold_plate PRIVATE cad::cad)
endif()

if(CAD_BUILD_TESTS)
  enable_testing()
  add_executable(cad_tests tests/tests.cpp tests/test_sdf.cpp tests/test_script.cpp
                           tests/test_brep.cpp tests/test_brep_boolean.cpp tests/test_brep_blend.cpp tests/test_brep_reshape.cpp tests/test_brep_sweep.cpp tests/test_brep_spline.cpp tests/test_nurbs.cpp)
  target_compile_definitions(cad_tests PRIVATE CAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  target_link_libraries(cad_tests PRIVATE cad::cad)
  add_test(NAME cad_tests COMMAND cad_tests)
endif()
