cmake_minimum_required(VERSION 3.10)
if(POLICY CMP0091)
	cmake_policy(SET CMP0091 NEW)
endif()
project(OpenCOPTER CXX)

# D code always links the release C runtime DLL, so the bindings must use it too,
# including in debug builds. Ignored by compilers other than MSVC.
set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreadedDLL")

# BUILD_TYPE comes from dub and carries dub's build type verbatim, e.g.
# "release-native", hence the substring matches rather than equality.
if("${BUILD_TYPE}" STREQUAL "")
	set(CMAKE_BUILD_TYPE "Debug")
elseif("${BUILD_TYPE}" MATCHES "debug")
	set(CMAKE_BUILD_TYPE "Debug")
elseif("${BUILD_TYPE}" MATCHES "release")
	set(CMAKE_BUILD_TYPE "Release")
endif()

add_library(cppbindings OBJECT ${CMAKE_SOURCE_DIR}/source/opencopter/cppbindings.cpp)
if(NOT MSVC)
	target_compile_options(cppbindings PRIVATE -fPIE -fPIC)
endif()
target_compile_features(cppbindings PUBLIC cxx_std_23)
target_compile_definitions(cppbindings PRIVATE OPENCOPTER_BUILDING)
target_include_directories(cppbindings PRIVATE ${CMAKE_SOURCE_DIR}/include)
