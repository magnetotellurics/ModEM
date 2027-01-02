# f90 CMakeLists.txt

if (MODEM_BUILD_DIMS STREQUAL 2D)
    set(MODEM_EXE Mod2DMT_${FORWARD_FORMULATION})
    set(MODEM_MAIN_FILE Mod2DMT.f90)
    set(DIM_DIR 2D_MT)
elseif (MODEM_BUILD_DIMS STREQUAL 3D)
    set(MODEM_EXE Mod3DMT_${FORWARD_FORMULATION})
    set(MODEM_MAIN_FILE Mod3DMT.f90)
    set(DIM_DIR 3D_MT)

    message(STATUS "Spherical ${BUILD_SPHERICAL}")

    if (BUILD_SPHERICAL)
        string(APPEND MODEM_EXE "_SPH")
    endif()
endif()

add_executable(${MODEM_EXE} ${MODEM_MAIN_FILE})
set_target_properties(${MODEM_EXE} PROPERTIES
    Fortran_PREPROCESS ON
    Fortran_MODULE_DIRECTORY obj
)

message(STATUS "ENV{MKLROOT} at configure time: '$ENV{MKLROOT}'")
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(
        ${MODEM_EXE}
        PRIVATE
        $<$<CONFIG:RELEASE>:-O3>
        $<$<CONFIG:DEBUG>:-O0>
        $<$<CONFIG:DEBUG>:-g>
        $<$<COMPILE_LANGUAGE:Fortran>:-cpp>
        $<$<COMPILE_LANGUAGE:Fortran>:-ffree-line-length-none>
        $<$<COMPILE_LANGUAGE:Fortran>:-fallow-argument-mismatch>
        $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:-fbacktrace>
        $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:-fbounds-check>
    )
elseif (CMAKE_Fortran_COMPILER_ID STREQUAL "Intel"
    OR CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")

    enable_language(C)

    find_library(MKL_INTEL_LP64   mkl_intel_lp64
        HINTS $ENV{MKLROOT}/lib $ENV{MKLROOT}/lib/intel64 ...)
    find_library(MKL_INTEL_THREAD mkl_intel_thread
        HINTS $ENV{MKLROOT}/lib $ENV{MKLROOT}/lib/intel64 ...)
    find_library(MKL_CORE_LIB     mkl_core
        HINTS $ENV{MKLROOT}/lib $ENV{MKLROOT}/lib/intel64 ...)

    find_package(Threads REQUIRED)

    if (WIN32)
        # ---- Windows (Visual Studio + ifx/ifort) ----
        target_compile_options(
            ${MODEM_EXE}
            PRIVATE
            $<$<CONFIG:RELEASE>:/O3>
            $<$<CONFIG:RELEASE>:/warn:none>        # similar to -w
            $<$<CONFIG:DEBUG>:/Od>
            $<$<CONFIG:DEBUG>:/Zi>
            $<$<COMPILE_LANGUAGE:Fortran>:/fpp>
            $<$<COMPILE_LANGUAGE:Fortran>:/Qparallel>
            $<$<COMPILE_LANGUAGE:Fortran>:/heap-arrays>
            $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:/check:stack>
            $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:/traceback>
            $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:/debug:full>
            $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:/check:bounds>
        )

        # Intel OpenMP runtime (needed by mkl_intel_thread)
        find_library(IOMP5_LIBRARY NAMES libiomp5md iomp5md
            HINTS $ENV{ONEAPI_ROOT}/compiler/latest/lib ...)

        target_link_libraries(
            ${MODEM_EXE}
            PRIVATE
            ${MKL_INTEL_LP64}
            ${MKL_INTEL_THREAD}
            ${MKL_CORE_LIB}
            ${IOMP5_LIBRARY}
            Threads::Threads
        )

        target_link_options(
            ${MODEM_EXE}
            PRIVATE
            /Qopenmp
        )

        if (BUILD_MPI)
            find_library(IMPI_LIBRARY
                NAMES impi
                HINTS
                "$ENV{I_MPI_ROOT}/lib"
                "$ENV{I_MPI_ROOT}/lib/mpi/debug"
            )
            target_link_libraries(
                ${MODEM_EXE}
                PRIVATE
                ${IMPI_LIBRARY}
            )
            target_include_directories(
                ${MODEM_EXE}
                PRIVATE
                "$ENV{I_MPI_ROOT}/include"
                "$ENV{I_MPI_ROOT}/include/mpi"
            )
        endif()

    else()
        # ---- Linux / macOS (Intel ifx/ifort with GCC/Clang-style flags) ----
        target_compile_options(
            ${MODEM_EXE}
            PRIVATE
            $<$<CONFIG:RELEASE>:-O3>
            $<$<CONFIG:RELEASE>:-w>
            $<$<CONFIG:DEBUG>:-O0>
            $<$<CONFIG:DEBUG>:-g>
            $<$<COMPILE_LANGUAGE:Fortran>:-fpp>
            $<$<COMPILE_LANGUAGE:Fortran>:-parallel>
            $<$<COMPILE_LANGUAGE:Fortran>:-heap-arrays>
            $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:-fp-stack-check>
            $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:-traceback>
            $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:-debug full>
            $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:DEBUG>>:-check bounds>
        )

        target_link_libraries(
            ${MODEM_EXE}
            PRIVATE
            ${MKL_INTEL_LP64}
            ${MKL_INTEL_THREAD}
            ${MKL_CORE_LIB}
            Threads::Threads
        )

        target_link_options(
            ${MODEM_EXE}
            PRIVATE
            -qopenmp
        )
    endif()

else()
    message(FATAL_ERROR
        "Unknown/Unsupported Fortran Compiler: '${CMAKE_Fortran_COMPILER_ID}'\n"
        "- Supported compilers are < GNU | ifort (Legacy Intel compiler) | ifx (Intel OneAPI compiler)>\n"
        "- Of course you will need to specify the MPI wrapper: `-DCMAKE_Fortran_COMPILER=mpifort`")
endif()

add_subdirectory("MPI")
add_subdirectory(${DIM_DIR})
add_subdirectory("FIELDS/FiniteDiff3D")
add_subdirectory("INV")
add_subdirectory("SENS")
add_subdirectory("UTILS")

target_sources(${MODEM_EXE} PRIVATE UserCtrl.f90)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    include(FindBLAS)
    if (NOT BLAS_FOUND)
        message(FATAL_ERROR "We could not find the BLAS Library")
    endif()

    include(FindLAPACK)
    if (NOT LAPACK_FOUND)
        message(FATAL_ERROR "We could not find the LAPACK library")
    endif()

    target_link_libraries(${MODEM_EXE} PRIVATE ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
endif()

if (BUILD_GPU STREQUAL "CUDA")
    find_package(CUDAToolkit REQUIRED COMPONENTS cublas cudart cusparse nvml)
    target_link_libraries(${MODEM_EXE} PRIVATE CUDA::cublas CUDA::cudart CUDA::cusparse CUDA::nvml)

    if (FG)
        find_path(NCCL_INCLUDE_DIR nccl.h
            HINTS
                $ENV{NCCL_HOME}/include
                $ENV{NCCL_ROOT}/include
                /usr/local/include
                /usr/include
        )
        find_library(NCCL_LIBRARY nccl
            HINTS
                $ENV{NCCL_HOME}/lib
                $ENV{NCCL_ROOT}/lib
                /usr/local/lib
                /usr/lib
                /usr/lib/x86_64-linux-gnu
        )
        if (NOT NCCL_INCLUDE_DIR OR NOT NCCL_LIBRARY)
            message(FATAL_ERROR
                "FG CUDA build requires NCCL: could not find nccl.h and libnccl.\n"
                "Set NCCL_INCLUDE_DIR and NCCL_LIBRARY, or NCCL_HOME/NCCL_ROOT.")
        endif()
        message(STATUS "FG NCCL include: ${NCCL_INCLUDE_DIR}")
        message(STATUS "FG NCCL library: ${NCCL_LIBRARY}")
        target_include_directories(${MODEM_EXE} PRIVATE ${NCCL_INCLUDE_DIR})
        target_link_libraries(${MODEM_EXE} PRIVATE ${NCCL_LIBRARY})
    endif()
elseif (BUILD_GPU STREQUAL "HIP")
    target_link_libraries(${MODEM_EXE} PRIVATE "-lamdhip64 -lhipblas -lhipsparse -lstdc++")

    if (FG)
        find_path(RCCL_INCLUDE_DIR rccl/rccl.h
            HINTS
                $ENV{ROCM_PATH}/include
                $ENV{ROCM_HOME}/include
                /opt/rocm/include
                /opt/rocm/core-10.2/include
        )
        find_library(RCCL_LIBRARY rccl
            HINTS
                $ENV{ROCM_PATH}/lib
                $ENV{ROCM_HOME}/lib
                /opt/rocm/lib
                /opt/rocm/core-10.2/lib
        )
        if (NOT RCCL_INCLUDE_DIR OR NOT RCCL_LIBRARY)
            message(FATAL_ERROR
                "FG HIP build requires RCCL: could not find rccl/rccl.h and librccl.\n"
                "Set RCCL_INCLUDE_DIR and RCCL_LIBRARY, or ROCM_PATH/ROCM_HOME.")
        endif()
        message(STATUS "FG RCCL include: ${RCCL_INCLUDE_DIR}")
        message(STATUS "FG RCCL library: ${RCCL_LIBRARY}")
        target_include_directories(${MODEM_EXE} PRIVATE ${RCCL_INCLUDE_DIR})
        target_link_libraries(${MODEM_EXE} PRIVATE ${RCCL_LIBRARY})
    endif()
endif()

if (BUILD_HDF5)
    find_package(HDF5 REQUIRED COMPONENTS Fortran)
    target_link_libraries(${MODEM_EXE} PRIVATE hdf5::hdf5_fortran)
endif()
