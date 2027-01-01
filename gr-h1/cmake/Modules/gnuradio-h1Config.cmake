find_package(PkgConfig)

PKG_CHECK_MODULES(PC_GR_H1 gnuradio-h1)

FIND_PATH(
    GR_H1_INCLUDE_DIRS
    NAMES gnuradio/h1/api.h
    HINTS $ENV{H1_DIR}/include
        ${PC_H1_INCLUDEDIR}
    PATHS ${CMAKE_INSTALL_PREFIX}/include
          /usr/local/include
          /usr/include
)

FIND_LIBRARY(
    GR_H1_LIBRARIES
    NAMES gnuradio-h1
    HINTS $ENV{H1_DIR}/lib
        ${PC_H1_LIBDIR}
    PATHS ${CMAKE_INSTALL_PREFIX}/lib
          ${CMAKE_INSTALL_PREFIX}/lib64
          /usr/local/lib
          /usr/local/lib64
          /usr/lib
          /usr/lib64
          )

include("${CMAKE_CURRENT_LIST_DIR}/gnuradio-h1Target.cmake")

INCLUDE(FindPackageHandleStandardArgs)
FIND_PACKAGE_HANDLE_STANDARD_ARGS(GR_H1 DEFAULT_MSG GR_H1_LIBRARIES GR_H1_INCLUDE_DIRS)
MARK_AS_ADVANCED(GR_H1_LIBRARIES GR_H1_INCLUDE_DIRS)
