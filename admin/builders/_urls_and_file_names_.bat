::: Centralized place for urls and files for all windows builders ...
::: please do not change compression type in urls, since decompression is
::: hardcoded in the respective buiding scripts

::: 7-zip
set ZIP_BASE=7zip
set ZIP_URL=https://sourceforge.net/projects/sevenzip/files/7-Zip/24.09/7z2409.exe/download

::: CMake
set CMAKE_VERSION=4.4.5
set CMAKE_BASE=cmake-%CMAKE_VERSION%-windows-x86_64
set CMAKE_URL=https://github.com/Kitware/CMake/releases/download/v%CMAKE_VERSION%/%CMAKE_BASE%.zip

::: Proteowizard
::: ProteoWizard no longer publishes source tarballs (the TeamCity bt81 configuration), so we
::: check out a pinned commit from GitHub instead, keep in sync with install_proteowizard.sh
::: monthly release 2026-09-29, version 3.0.26272 (latest 3.x)
set PWIZ_GIT_URL=https://github.com/ProteoWizard/pwiz.git
set PWIZ_COMMIT=10aac2d94868c4dc83f9ae5ac349a6970dc976af

::: remember to update the boost and zlib version when ProteoWizard updates their versions
set BOOST_BASE=boost_1_86_0
set ZLIB_BASE=zlib-1.2.3

::: Boost asio library (note the additional %%% before %20 to prevent interpretation as a variable)
set BOOST_ASIO_BASE=boost_asio_1_30_2
set BOOST_ASIO_URL=https://sourceforge.net/projects/asio/files/asio/1.30.2%%%%20(Stable)/%BOOST_ASIO_BASE%.zip/download

::: Boost unordered library
set BOOST_UNORDERED_BASE=unordered-boost-1.86.0
set BOOST_UNORDERED_URL=https://github.com/boostorg/unordered/archive/refs/tags/boost-1.86.0.zip

::: Qt
set QT_BASE=qtbase-opensource-src-5.9.9
set QT_URL=https://download.qt.io/archive/qt/5.9/5.9.9/submodules/%QT_BASE%.zip
set JOM_URL=http://download.qt.io/official_releases/jom/jom_1_1_3.zip

::: NSIS (note the additional %%% before %20 to prevent interpretation as a variable)
set NSIS_URL=https://sourceforge.net/projects/nsis/files/NSIS%%%%203/3.11/nsis-3.11-setup.exe/download

EXIT /B
