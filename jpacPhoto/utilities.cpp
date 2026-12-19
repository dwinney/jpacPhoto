// Header file with useful functions
//
// ---------------------------------------------------------------------------
// Author:       Daniel Winney (2019)
// Affiliation:  Joint Physics Analysis Center (JPAC)
// Email:        dwinney@iu.edu
// ---------------------------------------------------------------------------

#include "utilities.hpp"

namespace jpacPhoto
{
    // ---------------------------------------------------------------------------
    // Importing data sets we'll need to be able to find the main directory from the 
    // top level one. Thus we need to be able to access the appropriate environment variable
    std::string main_dir()
    {
       // Find the correct data file using the top level repo directory
        char const * env = std::getenv("JPACPHOTO");
        if ( env == NULL || std::string(env) == "" )
        {
            return error("main_dir(): Cannot find environment variable JPACPHOTO!", "");
        }
        return std::string(env);  
    };

    // Same as above but looks for DESKTOP
    std::string desktop()
    {
       // Find the correct data file using the top level repo directory
        char const * env = std::getenv("DESKTOP");
        if ( env == NULL || std::string(env) == "" )
        {
            return error("desktop(): Cannot find environment variable DESKTOP!", "");
        }
        return std::string(env);  
    };

    // Sometimes we'll want to work on an analysis outside the main JPACPHOTO directory
    // this looks for the variable JPACPHOTO_WORKING_DIR
    std::string working_dir()
    {
       // Find the correct data file using the top level repo directory
        char const * env = std::getenv("JPACPHOTO_WORKING_DIR");
        if ( env == NULL || std::string(env) == "" )
        {
            return error("desktop(): Cannot find environment variable JPACPHOTO_WORKING_DIR!", "");
        }
        return std::string(env);  
    };
};