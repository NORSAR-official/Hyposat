set(example_dir "${PROJECT_SOURCE_DIR}/examples")
set(data_dir "${PROJECT_SOURCE_DIR}/data")

# The example parameter files refer to ../data/stations.dat.
configure_file("${data_dir}/stations.dat" data/stations.dat COPYONLY)

# On Windows, the build-tree executable needs the same Intel runtime as the installer.
set(runtime_path_changes)
foreach(runtime_library IN LISTS INTEL_FORTRAN_RUNTIME_LIBS)
    cmake_path(GET runtime_library PARENT_PATH runtime_dir)
    list(APPEND runtime_path_changes "PATH=path_list_prepend:${runtime_dir}")
endforeach()
list(REMOVE_DUPLICATES runtime_path_changes)

function(add_example_test program example)
    set(test_name "${program}.${example}")
    add_test(NAME "${test_name}"
        COMMAND "${CMAKE_COMMAND}"
            "-DPROGRAM=${program}"
            "-DEXECUTABLE=$<TARGET_FILE:${program}>"
            "-DEXAMPLE=${example}"
            "-DEXAMPLE_DIR=${example_dir}"
            "-DDATA_DIR=${data_dir}"
            "-DRUN_DIR=${CMAKE_CURRENT_BINARY_DIR}/${test_name}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/run_example.cmake")
    set_tests_properties("${test_name}" PROPERTIES
        TIMEOUT 120
        ENVIRONMENT_MODIFICATION "${runtime_path_changes}")
endfunction()

foreach(example IN ITEMS single_array net regional tele)
    add_example_test(hyposat "${example}")
endforeach()
add_example_test(hypomod tele)
