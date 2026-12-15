# Generate vw_config.h from vw_config.h.in, and vw_date_config.h, which
# changes often, from vw_date_config.h.in.

message("Generating config file: ${CMAKE_BINARY_DIR}/src/vw/vw_config.h")
configure_file(${CMAKE_SOURCE_DIR}/src/vw/vw_config.h.in ${CMAKE_BINARY_DIR}/src/vw/vw_config.h)

# The commit is regenerated on every build, so it is current after a pull.
set(VW_SOURCE_DIR ${CMAKE_SOURCE_DIR})
set(VW_DATE_CONFIG_FILE ${CMAKE_BINARY_DIR}/src/vw/vw_date_config.h)
message("Generating config file: ${VW_DATE_CONFIG_FILE}")
include(${CMAKE_SOURCE_DIR}/src/vw/GenerateDateConfig.cmake)
add_custom_target(vw_date_config ALL
                  COMMAND ${CMAKE_COMMAND}
                          -DVW_SOURCE_DIR=${VW_SOURCE_DIR}
                          -DVW_DATE_CONFIG_FILE=${VW_DATE_CONFIG_FILE}
                          -P ${CMAKE_SOURCE_DIR}/src/vw/GenerateDateConfig.cmake
                  BYPRODUCTS ${VW_DATE_CONFIG_FILE})
