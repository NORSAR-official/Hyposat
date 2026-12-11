cmake_minimum_required(VERSION 3.26)

set(report_path "${RUN_DIR}/${PROGRAM}-out")
set(reference_path "${EXAMPLE_DIR}/${PROGRAM}-out.${EXAMPLE}")
set(parameter_file "${EXAMPLE_DIR}/hyposat-parameter.${EXAMPLE}")
if(PROGRAM STREQUAL "hypomod")
    string(APPEND parameter_file ".mod")
endif()

file(MAKE_DIRECTORY "${RUN_DIR}")
file(REMOVE "${report_path}" "${report_path}.isf")
configure_file("${EXAMPLE_DIR}/hyposat-in.${EXAMPLE}" "${RUN_DIR}/${PROGRAM}-in" COPYONLY)
configure_file("${parameter_file}" "${RUN_DIR}/hyposat-parameter" COPYONLY)

if(EXAMPLE STREQUAL "single_array")
    file(COPY "${EXAMPLE_DIR}/loc.dat" DESTINATION "${RUN_DIR}")
elseif(EXAMPLE STREQUAL "tele")
    file(COPY "${EXAMPLE_DIR}/stations.cor" DESTINATION "${RUN_DIR}")
endif()

set(ENV{HYPOSAT_DATA} "${DATA_DIR}")
execute_process(COMMAND "${EXECUTABLE}"
    WORKING_DIRECTORY "${RUN_DIR}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE stdout
    ERROR_VARIABLE stderr)
if(NOT status STREQUAL "0" OR NOT EXISTS "${report_path}")
    message(FATAL_ERROR "${PROGRAM} ${EXAMPLE} did not produce a report (exit ${status}).\n${stdout}\n${stderr}")
endif()

function(read_solution_rows report output)
    # Each T0 table summarizes a completed solution. Some examples have several.
    string(REGEX MATCHALL "\nT0 +LAT [^\n]*\n[^\n]+" tables "${report}")
    set(rows)
    foreach(table IN LISTS tables)
        string(REGEX REPLACE "^\n[^\n]*\n" "" row "${table}")
        string(STRIP "${row}" row)
        string(REGEX REPLACE " +" " " row "${row}")
        list(APPEND rows "${row}")
    endforeach()
    set(${output} "${rows}" PARENT_SCOPE)
endfunction()

file(READ "${reference_path}" reference_report)
file(READ "${report_path}" actual_report)
read_solution_rows("${reference_report}" expected)
read_solution_rows("${actual_report}" actual)
if(NOT expected OR NOT actual STREQUAL expected)
    string(REPLACE ";" "\n" expected "${expected}")
    string(REPLACE ";" "\n" actual "${actual}")
    message(FATAL_ERROR
        "Unexpected solution rows in ${report_path}.\nExpected:\n${expected}\nActual:\n${actual}\n${stderr}")
endif()

if(PROGRAM STREQUAL "hypomod")
    # Compare the onset, backazimuth, ray-parameter, and travel-time residual statistics.
    set(residual_pattern "\nResiduals of defining data[^\n]*(\n[^\n]+)+")
    string(REGEX MATCH "${residual_pattern}" expected "${reference_report}")
    string(REGEX MATCH "${residual_pattern}" actual "${actual_report}")
    if(NOT expected OR NOT actual STREQUAL expected)
        message(FATAL_ERROR
            "Unexpected residual statistics in ${report_path}.\nExpected:${expected}\nActual:${actual}")
    endif()
elseif(EXAMPLE STREQUAL "net")
    execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files --ignore-eol
        "${report_path}.isf" "${EXAMPLE_DIR}/hyposat-out.isf.net"
        RESULT_VARIABLE status)
    if(NOT status STREQUAL "0")
        message(FATAL_ERROR "The ISF bulletin in ${RUN_DIR} is missing or differs from the network example.")
    endif()
endif()
