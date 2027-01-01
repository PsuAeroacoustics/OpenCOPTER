cmake_minimum_required(VERSION 3.24)
project(OpenCOPTER CXX)

# BUILD_TYPE comes from dub and carries dub's build type verbatim, e.g.
# "release-native", hence the substring matches rather than equality.
if("${BUILD_TYPE}" STREQUAL "")
	set(CMAKE_BUILD_TYPE "Debug")
elseif("${BUILD_TYPE}" MATCHES "debug")
	set(CMAKE_BUILD_TYPE "Debug")
elseif("${BUILD_TYPE}" MATCHES "release")
	set(CMAKE_BUILD_TYPE "Release")
endif()

# Everything here ends up inside libopencopter, a shared library.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# libNeuralFoil is optional: it is built when its submodule is checked out,
# unless switched off. Without it the shim still compiles to stubs, so the D
# side links either way and NeuralFoil airfoils fail at construction instead.
set(OPENCOPTER_LIBNEURALFOIL_DIR "${CMAKE_SOURCE_DIR}/dependencies/libNeuralFoil")
if(EXISTS "${OPENCOPTER_LIBNEURALFOIL_DIR}/CMakeLists.txt")
	set(_oc_lnf_default ON)
else()
	set(_oc_lnf_default OFF)
endif()
option(OPENCOPTER_ENABLE_LIBNEURALFOIL "Build the libNeuralFoil airfoil model" ${_oc_lnf_default})

add_library(cppbindings OBJECT ${CMAKE_SOURCE_DIR}/source/opencopter/cppbindings.cpp)
target_compile_options(cppbindings PRIVATE -fPIE -fPIC)
target_compile_features(cppbindings PUBLIC cxx_std_23)
target_include_directories(cppbindings PRIVATE ${CMAKE_SOURCE_DIR}/include)

add_library(neuralfoil_shim OBJECT ${CMAKE_SOURCE_DIR}/source/opencopter/neuralfoil_shim.cpp)
target_compile_features(neuralfoil_shim PRIVATE cxx_std_17)

set(_oc_native_deps cppbindings neuralfoil_shim)
set(_oc_native_objects $<TARGET_OBJECTS:cppbindings> $<TARGET_OBJECTS:neuralfoil_shim>)

if(OPENCOPTER_ENABLE_LIBNEURALFOIL)
	if(NOT EXISTS "${OPENCOPTER_LIBNEURALFOIL_DIR}/CMakeLists.txt")
		message(FATAL_ERROR "OPENCOPTER_ENABLE_LIBNEURALFOIL=ON needs the libNeuralFoil submodule: "
			"git submodule update --init dependencies/libNeuralFoil")
	endif()
	set(LNF_BUILD_TESTS OFF CACHE BOOL "" FORCE)
	set(LNF_BUILD_DOCUMENTATION OFF CACHE BOOL "" FORCE)
	add_subdirectory(${OPENCOPTER_LIBNEURALFOIL_DIR} ${CMAKE_BINARY_DIR}/libNeuralFoil EXCLUDE_FROM_ALL)
	# Always optimize the network evaluation, whatever OpenCOPTER's own build
	# type: at -O0 (debug and unittest builds) it is about 15x slower, which
	# turns each airfoil's table build from seconds into most of a minute.
	target_compile_options(neuralfoil PRIVATE -O2)
	target_compile_options(npy PRIVATE -O2)
	get_target_property(OPENCOPTER_LIBNEURALFOIL_RESOURCE_DIR neuralfoil RESOURCE_DIR)
	target_link_libraries(neuralfoil_shim PRIVATE neuralfoil)
	target_compile_definitions(neuralfoil_shim PRIVATE
		OPENCOPTER_HAVE_LIBNEURALFOIL=1
		OPENCOPTER_LIBNEURALFOIL_RESOURCE_DIR="${OPENCOPTER_LIBNEURALFOIL_RESOURCE_DIR}")
	list(APPEND _oc_native_deps neuralfoil npy)
	list(APPEND _oc_native_objects $<TARGET_OBJECTS:neuralfoil> $<TARGET_OBJECTS:npy>)
	message(STATUS "OpenCOPTER: libNeuralFoil enabled (weights in ${OPENCOPTER_LIBNEURALFOIL_RESOURCE_DIR})")
else()
	target_compile_definitions(neuralfoil_shim PRIVATE OPENCOPTER_HAVE_LIBNEURALFOIL=0)
	message(STATUS "OpenCOPTER: libNeuralFoil disabled")
endif()

# dub links exactly one prebuilt object (dub.json "sourceFiles"). Linking the
# bindings, the shim and the libNeuralFoil/libnpy objects into one relocatable
# object keeps it that way, and sidesteps static-archive ordering on the final
# link line.
set(OPENCOPTER_NATIVE_OBJECT ${CMAKE_BINARY_DIR}/opencopter_native.o)
add_custom_command(
	OUTPUT ${OPENCOPTER_NATIVE_OBJECT}
	COMMAND ${CMAKE_LINKER} -r -o ${OPENCOPTER_NATIVE_OBJECT} ${_oc_native_objects}
	DEPENDS ${_oc_native_deps} ${_oc_native_objects}
	COMMAND_EXPAND_LISTS
	VERBATIM
	COMMENT "Linking relocatable opencopter_native.o")
add_custom_target(opencopter_native ALL DEPENDS ${OPENCOPTER_NATIVE_OBJECT})
