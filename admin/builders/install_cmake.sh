#!/bin/bash
# Downloads a pinned CMake release into the <build_dir>/tools directory, if not present yet,
# and prints the path to the cmake binary, e.g. CMAKE_BINARY=$(install_cmake.sh ${build_dir}/tools)
# Keep the version in sync with CMAKE_VERSION in _urls_and_file_names_.bat
tools_dir=$1

CMAKE_VERSION=4.5.1
CMAKE_BASE=cmake-${CMAKE_VERSION}-linux-x86_64

mkdir -p ${tools_dir}
cd ${tools_dir}

if [ ! -x ${CMAKE_BASE}/bin/cmake ]; then
  echo "Downloading CMake ${CMAKE_VERSION}" >&2
  wget --no-verbose -O ${CMAKE_BASE}.tar.gz https://github.com/Kitware/CMake/releases/download/v${CMAKE_VERSION}/${CMAKE_BASE}.tar.gz >&2
  tar -xzf ${CMAKE_BASE}.tar.gz >&2
fi

if [ ! -x ${CMAKE_BASE}/bin/cmake ]; then
  echo "❌ Could not install CMake ${CMAKE_VERSION}" >&2
  exit 1
fi

echo ${tools_dir}/${CMAKE_BASE}/bin/cmake
