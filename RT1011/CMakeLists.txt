# ============================================================
# RT1011 compute core — aggregate of all compute modules
# ------------------------------------------------------------
# Every module is platform-independent C++ and is reused by both
# the GTK simulator and the RT1011 firmware. CAS carries its own
# build logic; the other modules are minimal skeletons to be
# filled in as the calculator feature set grows.
# ============================================================

# CAS core (honours CAS_BUILD_TESTS; tests only on host)
set(CAS_BUILD_TESTS ${CAO2_BUILD_CAS_TESTS} CACHE BOOL "" FORCE)
add_subdirectory(cas)

# Additional calculator modules (each in its own directory/target)
foreach(mod statistics distribution plotting circuit digital)
    if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${mod}/CMakeLists.txt)
        add_subdirectory(${mod})
    endif()
endforeach()
