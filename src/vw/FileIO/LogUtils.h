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

// Write a log file with the program version, the command, and system info, and
// copy the console output to it

#ifndef __VW_FILEIO_LOGUTILS_H__
#define __VW_FILEIO_LOGUTILS_H__

#include <string>
#include <vector>

namespace vw {

  // Run a command and append the command and its output to a file. A failure
  // is not an error, as not all commands work on all machines.
  void runCmdAppToFile(std::string const& cmd, std::string const& file);

  // The program name, without the path and a leading "lt-"
  std::string extractProgName(std::string const& prog_str);

  // Write <out_prefix>-log-<program>-<time>-<pid>.txt with the given version
  // text, the command, system info, ~/.vwrc, and the contents of any existing
  // extra files. Then copy the console output to it, except the progress bar.
  void logToFile(int argc, char *argv[], std::string const& out_prefix,
                 std::string const& version_text,
                 std::vector<std::string> const& extra_files);

} // namespace vw

#endif // __VW_FILEIO_LOGUTILS_H__
