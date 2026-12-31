file( GLOB_RECURSE SFCGAL_SOURCES "*.cpp" )
file( GLOB_RECURSE SFCGAL_HEADERS "*.h" )

# Exclude private headers files from SFCGAL_HEADERS
list(FILTER SFCGAL_HEADERS EXCLUDE REGEX "_p\\.h$")

if (${CMAKE_CXX_COMPILER_ID} STREQUAL MSVC )
    list(REMOVE_ITEM SFCGAL_SOURCES ${CMAKE_SOURCE_DIR}/src/algorithm/alphaShapes.cpp)
    list(REMOVE_ITEM SFCGAL_HEADERS ${CMAKE_SOURCE_DIR}/src/algorithm/alphaShapes.h)
endif()

# Remove polygonRepair when CGAL < 6.0
if (CGAL_VERSION VERSION_LESS 6.0)
    list(REMOVE_ITEM SFCGAL_SOURCES ${CMAKE_SOURCE_DIR}/src/algorithm/polygonRepair.cpp)
    list(REMOVE_ITEM SFCGAL_HEADERS ${CMAKE_SOURCE_DIR}/src/algorithm/polygonRepair.h)
    message(STATUS "polygonRepair requires CGAL 6.0+, excluding from build (found CGAL ${CGAL_VERSION})")
endif()

if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND
    CMAKE_CXX_COMPILER_VERSION VERSION_GREATER_EQUAL 15.0 AND
    CGAL_VERSION VERSION_LESS 6.0.2)
  set(ALPHAWRAP_SRC ${CMAKE_SOURCE_DIR}/src/algorithm/alphaWrapping3D.cpp)
  list(FIND SFCGAL_SOURCES  ${ALPHAWRAP_SRC} ALPHA_WRAPPING_INDEX)
  if (ALPHA_WRAPPING_INDEX GREATER_EQUAL 0)
    # With inline enabled CGAL::alpha_wrap_3 may segfault with GCC 15
    # See: https://github.com/CGAL/cgal/issues/8876
    set_source_files_properties(${ALPHAWRAP_SRC} PROPERTIES COMPILE_OPTIONS "-fno-inline")
  endif()
endif()

file( GLOB_RECURSE SFCGAL_HEADERS_COPIED RELATIVE ${CMAKE_SOURCE_DIR}/src "*.h" )
add_custom_target(copy)
foreach (header ${SFCGAL_HEADERS_COPIED})
    get_filename_component(dir ${header} DIRECTORY)
    add_custom_command(TARGET copy PRE_BUILD
        COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_BINARY_DIR}/include/SFCGAL/${dir}
        COMMAND ${CMAKE_COMMAND} -E copy_if_different ${CMAKE_SOURCE_DIR}/src/${header} ${CMAKE_BINARY_DIR}/include/SFCGAL/${header})
endforeach()

if( SFCGAL_USE_STATIC_LIBS )
  add_definitions( "-DSFCGAL_USE_STATIC_LIBS" )
  if (NOT MSVC)
    add_definitions( "-fPIC" )
  endif()
  add_library(
    SFCGAL
    ${SFCGAL_HEADERS}
    ${SFCGAL_SOURCES}
    )

else()
  add_definitions( "-DSFCGAL_BUILD_SHARED" )
  add_library(
    SFCGAL SHARED
    ${SFCGAL_HEADERS}
    ${SFCGAL_SOURCES}
    )
endif()

add_dependencies( SFCGAL copy )

# set VERSION and SOVERSION
set_target_properties( SFCGAL PROPERTIES VERSION ${SFCGAL_VERSION}
                                         SOVERSION ${SFCGAL_VERSION_MAJOR} )

target_link_libraries( SFCGAL PRIVATE nlohmann_json::nlohmann_json)
target_link_libraries( SFCGAL PRIVATE ${CGAL_3RD_PARTY_LIBRARIES})

if( CGAL_USE_GMPXX )
  target_link_libraries( SFCGAL PRIVATE gmpxx)
endif()

target_link_libraries(SFCGAL PRIVATE Boost::thread Boost::serialization)
# A static library must export its dependencies to its consumers
if( NOT SFCGAL_USE_STATIC_LIBS )
  set_target_properties(SFCGAL PROPERTIES INTERFACE_LINK_LIBRARIES "")
endif()

if ( ${Use_precompiled_headers} )
  if(PCHSupport_FOUND)
    # Add "-fPIC" for shared library build
    if( ${SFCGAL_USE_STATIC_LIBS} )
      set( pch_option "" )
    else()
      set( pch_option "-fPIC" )
    endif()
    add_precompiled_header(SFCGAL
      include/CGAL/all.h
      ${pch_option}
      )
  endif()
endif()

# install library
install(
	TARGETS
	SFCGAL
	RUNTIME DESTINATION bin
	LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
	ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
	BUNDLE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
