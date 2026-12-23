cmake_minimum_required (VERSION 3.30)
cmake_policy(VERSION 3.30)

project (jpacPhoto)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_FLAGS "-fPIC -O3") 
set(CMAKE_BUILD_TYPE "Release")

# Set output lib and bin locations
set(CMAKE_INSTALL_BINDIR ${CMAKE_CURRENT_SOURCE_DIR}/bin)
set(CMAKE_INSTALL_LIBDIR ${CMAKE_CURRENT_SOURCE_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_INSTALL_BINDIR})

# Option whether or not to look for AmpTools
# and build a dynamic library version
option(DYNAMIC_AMPTOOLS "Build dynamic AmpTools library" "FALSE")

##-----------------------------------------------------------------------
## ROOT finding and connecting

# Make sure we can find ROOT 
execute_process(COMMAND root-config --prefix 
                COMMAND tr -d \\n
                RESULT_VARIABLE RC_RESULT 
                OUTPUT_VARIABLE ROOT_PREFIX)
list(APPEND CMAKE_MODULE_PATH "${ROOT_PREFIX}/share/root/cmake")

# Find ROOT
find_package(ROOT REQUIRED COMPONENTS MathMore)
if (ROOT_FOUND)
    message("-- Found ROOT: (${ROOT_USE_FILE})")
    #---Define useful ROOT functions and macros (e.g. ROOT_GENERATE_DICTIONARY)
    include(${ROOT_USE_FILE})
    list(APPEND CMAKE_PREFIX_PATH $ENV{ROOTSYS}) 
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${ROOT_CXX_FLAGS}")
else()
    message(SEND_ERROR "-- Root not found")
endif()

##-----------------------------------------------------------------------
## Look for BOOST

set(BOOST_MIN_VERSION 1.68.0) # Need complex Gauss-Kronrod integration
find_package(Boost ${BOOST_MIN_VERSION} REQUIRED)
if (Boost_FOUND)
    message("-- Found Boost: (${Boost_INCLUDE_DIRS})")
    include_directories(${Boost_INCLUDE_DIRS})
else()
    message(SEND_ERROR "-- Boost not found!")
endif()

##-----------------------------------------------------------------------
## We need explicit link to jpacPlotter to visualize Dalitz plots

find_library(JPACUTILS_LIB REQUIRED
    NAMES libJPACUTILS JPACUTILS jpacUtils
    HINTS "$ENV{JPACUTILS}/lib")
if (JPACUTILS_LIB)
    include_directories($ENV{JPACUTILS})
    add_library( JPACUTILS SHARED IMPORTED )
    set_target_properties( JPACUTILS PROPERTIES IMPORTED_LOCATION ${JPACUTILS_LIB} )
    message("-- Found jpacUtils: (${JPACUTILS_LIB})")
else()
    message(WARNING "-- jpacUtils not found!")
endif()

##-----------------------------------------------------------------------
## Check if JPACPHOTO environment variable is set. 

if (DEFINED ENV{JPACPHOTO})
    message("-- Found Environment variable JPACPHOTO: ($ENV{JPACPHOTO})")
else()
    message(WARNING "-- JPACPHOTO environment variable not set!")
endif()

##-----------------------------------------------------------------------
## If DYNAMIC_AMPTOOLS is set, look for the library

if ( DYNAMIC_AMPTOOLS )
    message("-- Building cling loadable Amptools")
    ## First make sure the AMPTOOLS environment variable is set
    if (DEFINED ENV{AMPTOOLS})
        message("-- Environment variable AMPTOOLS found ($ENV{AMPTOOLS})")
        set(AMPTOOLS_SRC  $ENV{AMPTOOLS})
        set(AMPTOOLS_LIB  $ENV{AMPTOOLS}/lib)
    else()
        message(SEND_ERROR "-- AMPTOOLS environment variable not set")
    endif()

    find_library(STATIC_AMPTOOLS REQUIRED NAMES  AmpTools libAmpTools
                                 HINTS "${AMPTOOLS_LIB}"  )

    if ( STATIC_AMPTOOLS )
        message("-- AmpTools found (${STATIC_AMPTOOLS})")
    else()
        message(SEND_ERROR "-- AmpTools not found")
    endif()
endif()

##-----------------------------------------------------------------------
# Build core library 

add_subdirectory(jpacPhoto)