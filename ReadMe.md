This repository holds the source code for clustering and merging of fragment spectra from shotgun proteomics experiments.

## MaRaCluster

### Installation

Installers for several operating systems can be found on the [Release page](https://github.com/statisticalbiotechnology/maracluster/releases). The command line packages are named after the platform (e.g. `ubuntu.tar.gz`); the graphical user interface (GUI) installers are `maracluster-gui*` (`.deb`/`.rpm` for Linux, `.dmg` for macOS on Apple Silicon, `-setup.exe` for Windows). The GUI installers bring their own copy of the command line program, outside the PATH, so on Linux the GUI package can be installed next to the command line package.

If you prefer to compile from source, or are running on a different operating system, [click here](#installation-from-source).

### Example

An example, including spectrum files and a shell script, can be downloaded from [Zenodo](https://zenodo.org/records/15724167/files/maracluster_sample.zip?download=1).

### Graphical User Interface (GUI)

To run the example, add the spectrum files with the `Add files…` button, select an output folder and click the `Run MaRaCluster` button. Hover over the ⓘ next to an option for what it does; the `Help` button explains the steps.

The GUI installers are not signed, so the operating system warns before the first start:

- macOS: right-click the app and choose `Open`, or run `xattr -dr com.apple.quarantine /Applications/maracluster-gui.app`.
- Windows: in the SmartScreen dialog, click `More info` and then `Run anyway`.

The GUI is built with [Tauri](https://tauri.app) from `src/gui`. The options it shows are listed in `src/gui/ui/options.json`: each entry names a command line flag and the type of input for it (`file-list`, `number`, `number-unit`, `select`, `checkbox`, `text`, `folder` or `save-file`). To build it yourself, install the [Tauri prerequisites](https://tauri.app/start/prerequisites/) and the Tauri CLI (`cargo install tauri-cli --version "^2"`), copy a `maracluster` executable to `src/gui/src-tauri/binaries/maracluster` (Windows: `maracluster.exe`, with the DLLs from the same folder in `binaries/dlls`), and run `cargo tauri dev` or `cargo tauri build` in `src/gui/src-tauri`.

### Command Line Interface (CLI)

The main functionality of MaRaCluster is provided by the `maracluster` command. This command has several sub-commands to execute different parts of the clustering and merging. The most important ones are `maracluster batch` and `maracluster consensus`. The first takes a list of ms2 spectra as input and outputs a list of clusters, the second takes one of these outputs and creates consensus spectra for each cluster.

To run `maracluster batch`, a flat text file with the absolute/relative path to each of the ms2 spectrum files (one per line) is needed. Such a file can easily be generated using a `ls -1` command, *e.g.* `ls -1 ms2/* > files.txt` on Linux or `dir <path> /b /s > files.txt` on Windows. Any ms2 spectrum format readable by ProteoWizard can be used as input. Use the following command to start clustering:
```
maracluster batch -b files.txt
```
This will create several files called `MaRaCluster.clusters_p<x>.tsv` in a subdirectory called `maracluster_output`, for a range of p-value thresholds `10e-<x>`. These output files contain one spectrum per line, with different clusters separated by an empty line. The spectrum is listed with the path to the spectrum file in the first column, the unmerged scannr (or scan index if no scannr is available) in the second column and the cluster index in the third column, all separated by tabs.

To run `maracluster consensus`, we take one of the cluster files as input, e.g.:
```
maracluster consensus -l maracluster_output/MaraCluster.clusters_p10.tsv
```

For more information and options run `maracluster -h` on the command line.

### Installation with pip

MaRaCluster is on PyPI as a binaries-only package for Linux (x86-64), macOS (Apple Silicon) and Windows (x86-64):
```
pip install maracluster
```
This puts the `maracluster` command on the PATH. The wheels hold the executables of the GitHub release; the Wheels workflow (`.github/workflows/wheels.yml`) repackages them (`admin/wheels/make_wheel.py`) and uploads them after each release.

### Installation from source

To install MaRaCluster, you can use the provided installation script `./quickbuild.sh`, which will build the package in `./bin/build`, and install the executables in the `/usr/bin` folder (needs superuser rights). If you do not have superuser rights, or want to install the executable somewhere else, modify the script accordingly by setting the `-DCMAKE_INSTALL_PREFIX` flag to the desired location, and change the last line from `sudo make install` to `make install`.
