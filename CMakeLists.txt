cmake_minimum_required(VERSION 3.12 FATAL_ERROR)

project(streamlines)

find_package(MPI)
find_package(VTK COMPONENTS 
  CommonColor
  CommonCore
  IOXML
  InteractionStyle
  RenderingContextOpenGL2
  RenderingCore
  RenderingFreeType
  RenderingGL2PSOpenGL2
  RenderingOpenGL2
)

if (NOT VTK_FOUND)
  message(FATAL_ERROR "ReadImageData: Unable to find the VTK build folder.")
endif()


add_executable(ReadImageData MACOSX_BUNDLE code/ReadImageData.cpp )
target_link_libraries(ReadImageData PRIVATE ${VTK_LIBRARIES})
vtk_module_autoinit(TARGETS ReadImageData MODULES ${VTK_LIBRARIES})

add_executable(streamlines code/main.cpp)
target_link_libraries(streamlines PRIVATE MPI::MPI_CXX ${VTK_LIBRARIES})
vtk_module_autoinit(TARGETS streamlines MODULES ${VTK_LIBRARIES})

add_executable(tester code/test.cpp)
target_link_libraries(tester PRIVATE MPI::MPI_CXX ${VTK_LIBRARIES})
vtk_module_autoinit(TARGETS tester MODULES ${VTK_LIBRARIES})



