// __BEGIN_LICENSE__
//  Copyright (c) 2006-2026, United States Government as represented by the
//  Administrator of the National Aeronautics and Space Administration. All
//  rights reserved.
//
//  The NASA Vision Workbench is licensed under the Apache License,
//  Version 2.0 (the "License"); you may not use this file except in
//  compliance with the License. You may obtain a copy of the License at
//  http://www.apache.org/licenses/LICENSE-2.0
//
//  Unless required by applicable law or agreed to in writing, software
//  distributed under the License is distributed on an "AS IS" BASIS,
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
//  See the License for the specific language governing permissions and
//  limitations under the License.
// __END_LICENSE__

// Environment variables that GDAL, PROJ, and other dependencies need at run time

#ifndef __VW_FILEIO_ENVUTILS_H__
#define __VW_FILEIO_ENVUTILS_H__

#include <string>

namespace vw {

  // Set an environment variable, or fail
  void setEnvVar(std::string const& var, std::string const& val);

  // Set GDAL_DATA and GDAL_DRIVER_PATH from the base directory of an install.
  // The GDAL plugins may be in lib/gdalplugins or lib.
  void setGdalEnvVars(std::string const& base_dir);

  // Set PROJ_LIB and PROJ_DATA from the base directory of an install
  void setProjEnvVars(std::string const& base_dir);

  // Use the US English locale, so a decimal point is never read as a comma
  void setLocaleEnvVars();

  // The base directory of the install the program runs from, as the program
  // is in bin/ or libexec/
  std::string programBaseDir();

  // Set the GDAL, PROJ, and locale variables for the VW tools. The data is
  // taken from the install the program runs from, or else, as for a dev build,
  // from the dependencies directory set at build time. A missing directory is
  // not an error, as GDAL and PROJ may find their data on their own.
  void setVwEnvVars();

} // namespace vw

#endif // __VW_FILEIO_ENVUTILS_H__
