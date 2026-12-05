tools_dir=$1

# change directory to the <build_dir>/tools directory
cd ${tools_dir}

# ProteoWizard no longer publishes source tarballs (the TeamCity bt81 configuration), so we
# check out a pinned commit from GitHub instead. Only the directories needed to build the
# libraries below are checked out; pwiz_aux and pwiz_tools are skipped by Jamroot.jam if absent.
PWIZ_COMMIT=10aac2d94868c4dc83f9ae5ac349a6970dc976af # monthly release 2026-09-29, version 3.0.26272 (latest 3.x)

if [ ! -f proteowizard/Jamroot.jam ]; then
  echo "Download source code for ProteoWizard from GitHub"
  rm -rf proteowizard
  mkdir proteowizard
  cd proteowizard
  git init -q
  git remote add origin https://github.com/ProteoWizard/pwiz.git
  git fetch -q --depth 1 --filter=blob:none origin ${PWIZ_COMMIT}
  git sparse-checkout init --cone # cone mode also checks out the top-level files, it is not the default for git < 2.37
  git sparse-checkout set libraries pwiz scripts
  git checkout -q FETCH_HEAD
  cd ${tools_dir}
fi

if [ ! -f proteowizard/Jamroot.jam ]; then
  echo "❌ Could not check out the ProteoWizard source code, is git installed?"
  exit 1
fi

cd proteowizard

# undo position independent code fix introduced here: https://github.com/ProteoWizard/pwiz/pull/1980
sed -i.bak 's/ -no-pie -fno-pie//g' Jamroot.jam

# zstd (needed since ProteoWizard 3.0.26xxx) cannot be requested as /ext/zstd//zstd on the
# command line, as bjam parses the trailing "zstd" as a feature value, so we add an alias for it
if ! grep -q "alias zstd_library" Jamroot.jam; then
  printf '\nalias zstd_library : /ext/zstd//zstd ;\nexplicit zstd_library ;\n' >> Jamroot.jam
fi

echo "Building ProteoWizard and Boost, this may take some time.."

# if you have more than 4GB of memory available, you could try to use more than 2 cores to speed things up
# add -d2 flag to get verbose output with compiler and linker commands
./quickbuild.sh ${toolset} -j2 --prefix=../ \
                pwiz/data/common//pwiz_data_common \
                pwiz/data/identdata//pwiz_data_identdata \
                pwiz/data/identdata//pwiz_data_identdata_version \
                pwiz/data/msdata//pwiz_data_msdata_core \
                pwiz/data/msdata//pwiz_data_msdata \
                pwiz/data/msdata//pwiz_data_msdata_version \
                pwiz/data/msdata/mzmlb//pwiz_data_msdata_mzmlb \
                pwiz/data/msdata/mz5//pwiz_data_msdata_mz5 \
                pwiz/data/proteome//pwiz_data_proteome \
                pwiz/utility/chemistry//pwiz_utility_chemistry \
                pwiz/utility/minimxml//pwiz_utility_minimxml \
                pwiz/utility/misc//SHA1 \
                pwiz/utility/misc//pwiz_utility_misc \
                /ext/zlib//z \
                zstd_library \
                /ext/hdf5//hdf5 \
                /ext/hdf5//hdf5pp \
                /ext/boost//system \
                /ext/boost//thread \
                /ext/boost//chrono \
                /ext/boost//regex \
                /ext/boost//filesystem \
                /ext/boost//iostreams \
                /ext/boost//program_options \
                /ext/boost//serialization \
                libraries \
                > ../pwiz_installation.log 2>&1

status=$?
if [ $status -ne 0 ]; then
    echo "❌ Build failed with status $status. Showing log:"
    cat ../pwiz_installation.log
    exit $status
else
    echo "✅ Build succeeded."
fi

echo "Updating Proteowizard and Boost libraries and include files."

# copy the static libraries ourselves: the "libraries" target only installs the headers when
# building from a git checkout, as some of the (unbuildable) unit tests are part of the pwiz project
mkdir -p ../lib
find build-*/ -type f -name "*.a" -exec cp {} ../lib \;

rsync -ap --include "*/" --include "*.h" --include "*.hpp" --exclude "*"  libraries/zlib-1.2.3/ ../include
rsync -ap --include "*/" --include "*.h" --include "*.hpp" --exclude "*" libraries/boost_aux/boost/ ../include/boost
rsync -ap --include "*/" --include '*.ipp' --exclude '*' libraries/boost_1_86_0/boost/ ../include/boost

ls ../lib

# the boost libraries' naming convention does not always work well with cmake, so we force a more simple naming convention
for component in system thread chrono regex filesystem iostreams program_options serialization; do
  ln -s -f $(ls ../lib/libboost_${component}-*.a | head -n1) ../lib/libboost_${component}.a
done

# zstd needs the same treatment. Current ProteoWizard compresses binary data
# with it, so libpwiz_data_msdata_core references ZSTD_compress and friends,
# while bjam names its output libzstd-gcc11-mt-s.a and -lzstd finds nothing.
if ls ../lib/libzstd-*.a > /dev/null 2>&1; then
  ln -s -f $(ls ../lib/libzstd-*.a | head -n1) ../lib/libzstd.a
fi

# copy the boost::asio and boost::unordered library, which are not included by the ProteoWizard boost tar but are needed for maracluster
# curl comes with macOS, the Linux build containers install wget
download() {  # url, file
  if command -v curl > /dev/null; then
    curl -fsSL --retry 3 -o "$2" "$1"
  else
    wget --no-verbose --no-check-certificate -O "$2" "$1"
  fi
}
cd ${tools_dir}
download https://sourceforge.net/projects/asio/files/asio/1.18.2%20%28Stable%29/boost_asio_1_18_2.tar.gz/download boost_asio.tar.gz
tar -xzf boost_asio.tar.gz
rsync -ap --include "*/" --include "*.hpp" --include '*.ipp' --exclude '*' boost_asio_1_18_2/boost/ include/boost

download https://github.com/boostorg/unordered/archive/refs/tags/boost-1.86.0.tar.gz boost_unordered.tar.gz
tar -xzf boost_unordered.tar.gz
rsync -ap --include "*/" --include "*.hpp" --include '*.ipp' --exclude '*' unordered-boost-1.86.0/include/boost/ include/boost

touch pwiz_successful.txt
echo "✅ Update libraries and include files succeeded."