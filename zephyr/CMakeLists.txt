# SPDX-License-Identifier: MIT

if(CONFIG_SFWA_UKF)
    zephyr_include_directories(../include)
    if(CONFIG_SFWA_UKF_PRECISION_SINGLE)
        zephyr_compile_definitions(UKF_SINGLE_PRECISION)
    elseif(CONFIG_SFWA_UKF_PRECISION_DOUBLE)
        zephyr_compile_definitions(UKF_DOUBLE_PRECISION)
    endif()
    if(DEFINED CONFIG_SFWA_UKF_EIGEN_UNROLLING_LIMIT AND CONFIG_SFWA_UKF_EIGEN_UNROLLING_LIMIT GREATER_EQUAL 0)
        zephyr_compile_definitions(EIGEN_UNROLLING_LIMIT=${CONFIG_SFWA_UKF_EIGEN_UNROLLING_LIMIT})
    endif()
endif()
