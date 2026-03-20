function(gsheet3d_set_warnings target)

    if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")

        target_compile_options(${target} PRIVATE
            -Wall
            -Wextra
            -Wpedantic
            -Wshadow
            -Wconversion
            -Wno-sign-conversion
            -Wno-unused-parameter
            -Wdouble-promotion
            -Wformat=2
            -Wimplicit-fallthrough
        )

        if (GSHEET3D_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE -Werror)
        endif()

    elseif (MSVC)

        target_compile_options(${target} PRIVATE /W4)

        if (GSHEET3D_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE /WX)
        endif()

    endif()

endfunction()