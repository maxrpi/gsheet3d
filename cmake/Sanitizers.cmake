function(gsheet3d_enable_sanitizers target)

    if (NOT GSHEET3D_ENABLE_SANITIZERS)
        return()
    endif()

    if (NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
        message(WARNING "Sanitizers enabled but build type is not Debug.")
    endif()

    if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")

        target_compile_options(${target} PRIVATE
            -fsanitize=address
            -fsanitize=undefined
            -fno-omit-frame-pointer
        )

        target_link_options(${target} PRIVATE
            -fsanitize=address
            -fsanitize=undefined
        )

    else()
        message(WARNING "Sanitizers requested but unsupported compiler.")
    endif()

endfunction()