# Write vw_date_config.h with the current commit. Runs at configure time and in
# script mode on every build (target vw_date_config). The file is rewritten
# only when its content changes.
# Inputs: VW_SOURCE_DIR, VW_DATE_CONFIG_FILE.

execute_process(COMMAND git log -1 --format=%h
                WORKING_DIRECTORY ${VW_SOURCE_DIR}
                OUTPUT_VARIABLE VW_COMMIT_ID
                OUTPUT_STRIP_TRAILING_WHITESPACE
                ERROR_QUIET)

configure_file(${VW_SOURCE_DIR}/src/vw/vw_date_config.h.in
               ${VW_DATE_CONFIG_FILE})
