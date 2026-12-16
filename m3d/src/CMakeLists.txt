set(MESHTOOLS3D_INCLUDES
  "../include/CGALDataType.hpp"
  "../include/Chrono.hpp"
  "../include/Directory.hpp"
  "../include/GetPot.hpp"
  "../include/INRreader.hpp"
  "../include/LaplaceSolver.hpp"
  "../include/MeshOptimisationOptions.hpp"
  "../include/MeshQuality.hpp"
  "../include/MeshTopology.hpp"
  "../include/Mesh.hpp"
  "../include/mgmres.hpp"
  "../include/ParameterReader.hpp"
  "../include/RegionInitialPoints.hpp"
  "../include/MyImageWrapper.hpp"
  "../include/TextFileWriter.hpp"
  "../include/ThicknessEvaluation.hpp"
  "../include/ThinWallMap.hpp"
  "../include/ThinWallSizingField.hpp"
  "../include/VtkWriter.hpp"
)

set(MESHTOOLS3D_SRCS
  Chrono.cpp
  Directory.cpp
  GetPot.cpp
  INRreader.cpp
  LaplaceSolver.cpp
  MeshOptimisationOptions.cpp
  Mesh.cpp
  MeshTopology.cpp
  mgmres.cpp
  ParameterReader.cpp
  TextFileWriter.cpp
  ThicknessEvaluation.cpp
  ThinWallMap.cpp
  VtkWriter.cpp
)

add_library(m3d ${MESHTOOLS3D_SRCS} ${MESHTOOLS3D_INCLUDES})
target_include_directories(m3d PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../include)
target_link_libraries(m3d PUBLIC CGAL::CGAL CGAL::CGAL_ImageIO)
if(TARGET CGAL::TBB_support)
  target_link_libraries(m3d PUBLIC CGAL::TBB_support)
endif()
