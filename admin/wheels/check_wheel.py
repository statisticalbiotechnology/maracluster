#!/usr/bin/env python3
"""Checks of the binaries-only wheel (admin/wheels/make_wheel.py).

  check_wheel.py --wheel <file.whl>...
      The contents of each wheel: the launcher package with bin/maracluster
      (on Windows with the MSVC runtime DLLs),
      the console command and a platform tag that is not tied to a Python
      version.

  check_wheel.py --installed
      The installed wheel: runs the maracluster command found on the PATH,
      which must be the launcher of the wheel, on a generated MGF file with
      replicate spectra, and checks the exit status, that no cluster mixes
      spectra of different peptides and that most replicates are clustered
      together. cibuildwheel runs this as its test command.

Python standard library only. Exits with status 1 at the first failure.
"""

import os
import random
import shutil
import subprocess
import sys
import tempfile
import zipfile

PACKAGE = "maracluster_launcher"


def fail(message):
    sys.exit("check_wheel: FAILED: " + message)


def check_wheel(path):
    name = os.path.basename(path)
    parts = name[:-len(".whl")].split("-")
    if len(parts) != 5:
        fail("%s: unexpected file name" % name)
    python_tag, abi_tag, platform_tag = parts[2:]
    if (python_tag, abi_tag) != ("py3", "none") or platform_tag == "any":
        fail("%s: the tags must be py3-none-<platform>" % name)
    windows = platform_tag.startswith("win")
    binary = "%s/bin/maracluster%s" % (PACKAGE, ".exe" if windows else "")
    with zipfile.ZipFile(path) as wheel:
        names = wheel.namelist()
        entry_points = [n for n in names
                        if n.endswith(".dist-info/entry_points.txt")]
        if len(entry_points) != 1:
            fail("%s: no entry_points.txt" % name)
        scripts = wheel.read(entry_points[0]).decode("utf-8")
        modes = dict((info.filename, info.external_attr >> 16)
                     for info in wheel.infolist())
    if "maracluster = %s:maracluster" % PACKAGE not in scripts:
        fail("%s: no console command maracluster" % name)
    required = [PACKAGE + "/__init__.py", binary]
    if windows:
        # maracluster.exe needs the OpenMP and C++ runtime of MSVC
        required += ["%s/bin/%s" % (PACKAGE, dll)
                     for dll in ("vcomp140.dll", "vcruntime140.dll", "msvcp140.dll")]
    for member in required:
        if member not in names:
            fail("%s: %s is missing" % (name, member))
    if not windows and not modes[binary] & 0o111:
        fail("%s: %s is not executable" % (name, binary))
    print("check_wheel: %s ok (%d files)" % (name, len(names)))
    for member in sorted(names):
        print("  " + member)


def write_mgf(path, peptides=20, replicates=3):
    """Replicate spectra of each 'peptide': the same peaks, slightly jittered.
    Returns the title of each spectrum mapped to its peptide."""
    rng = random.Random(1)
    truth = {}
    with open(path, "w") as out:
        for p in range(peptides):
            precursor = 400.0 + 37.3 * p
            peaks = sorted(rng.uniform(150.0, 1200.0) for _ in range(40))
            for r in range(replicates):
                title = "pep%d_rep%d" % (p, r)
                truth[title] = p
                out.write("BEGIN IONS\nTITLE=%s\nPEPMASS=%.4f\nCHARGE=2+\n"
                          % (title, precursor))
                for mz in peaks:
                    out.write("%.4f %.1f\n" % (mz + rng.uniform(-0.002, 0.002),
                                               rng.uniform(100.0, 1000.0)))
                out.write("END IONS\n")
    return truth


def run(command):
    print("+ " + " ".join(command))
    sys.stdout.flush()
    status = subprocess.call(command)
    if status != 0:
        fail("%s ended with status %d" % (command[0], status))


def check_installed():
    import maracluster_launcher
    maracluster_launcher.executable()  # raises if it is missing
    if shutil.which("maracluster") is None:
        fail("the command maracluster is not on the PATH")
    work = tempfile.mkdtemp()
    try:
        mgf = os.path.join(work, "spectra.mgf")
        truth = write_mgf(mgf)
        batch = os.path.join(work, "files.txt")
        with open(batch, "w") as out:
            out.write(mgf + "\n")
        output = os.path.join(work, "out")
        run(["maracluster", "batch", "-b", batch, "-f", output, "-I"])
        clusters_file = os.path.join(output, "MaRaCluster.clusters_p10.tsv")
        if not os.path.isfile(clusters_file):
            fail("%s was not written" % clusters_file)
        # rows: file, scan, cluster index, spectrum title (-I); an empty
        # line ends a cluster
        clusters, current = [], []
        with open(clusters_file) as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 4:
                    if current:
                        clusters.append(current)
                    current = []
                else:
                    current.append(truth[fields[3]])
        if current:
            clusters.append(current)
        if sum(len(c) for c in clusters) != len(truth):
            fail("%d spectra in, %d clustered"
                 % (len(truth), sum(len(c) for c in clusters)))
        if any(len(set(c)) != 1 for c in clusters):
            fail("a cluster mixes spectra of different peptides")
        # some replicates can stay single at this threshold
        grouped = len([c for c in clusters if len(c) > 1])
        if grouped < len(set(truth.values())) // 2:
            fail("only %d clusters hold more than one spectrum" % grouped)
        # the launcher passes the exit status on
        with open(os.devnull, "w") as null:
            status = subprocess.call(
                ["maracluster", "batch", "-b", os.path.join(work, "missing.txt"),
                 "-f", output], stdout=null, stderr=null)
        if status == 0:
            fail("maracluster on a missing input ended with status 0")
    finally:
        shutil.rmtree(work, ignore_errors=True)
    print("check_wheel: the installed command works")


def main(argv):
    if len(argv) >= 3 and argv[1] == "--wheel":
        for path in argv[2:]:
            check_wheel(path)
    elif len(argv) == 2 and argv[1] == "--installed":
        check_installed()
    else:
        sys.stderr.write(__doc__)
        sys.exit(2)


if __name__ == "__main__":
    main(sys.argv)
