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
#include <vw/FileIO/EnvUtils.h>
#include <vw/Core/Exception.h>

#include <boost/dll.hpp>
#include <boost/filesystem.hpp>

#include <cstdlib>

namespace fs = boost::filesystem;

namespace vw {

void setEnvVar(std::string const& var, std::string const& val) {
  bool overwrite = true;
  if (setenv(var.c_str(), val.c_str(), overwrite) != 0)
    vw::vw_throw(vw::ArgumentErr() << "Failed to set environment variable: " << var
                 << " to value: " << val << ".\n");
}

void setGdalEnvVars(std::string const& base_dir) {
  setEnvVar("GDAL_DATA", base_dir + "/share/gdal");
  setEnvVar("GDAL_DRIVER_PATH", base_dir + "/lib/gdalplugins:" + base_dir + "/lib");
}

void setProjEnvVars(std::string const& base_dir) {
  setEnvVar("PROJ_LIB", base_dir + "/share/proj");
  setEnvVar("PROJ_DATA", base_dir + "/share/proj");
}

void setLocaleEnvVars() {
  setEnvVar("LC_ALL", "en_US.UTF-8");
  setEnvVar("LANG", "en_US.UTF-8");
}

std::string programBaseDir() {
  return boost::dll::program_location().parent_path().parent_path().string();
}

void setVwEnvVars() {

  std::string base_dir = programBaseDir();
  if (!fs::exists(base_dir + "/share/gdal"))
    base_dir = VW_DEPS_DIR;

  if (fs::exists(base_dir + "/share/gdal"))
    setGdalEnvVars(base_dir);
  if (fs::exists(base_dir + "/share/proj"))
    setProjEnvVars(base_dir);

  setLocaleEnvVars();
}

} // namespace vw
