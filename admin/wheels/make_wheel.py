#!/usr/bin/env python3
"""Writes the binaries-only wheel of MaRaCluster from a released binary.

  make_wheel.py --binary <path> --release <tag> --platform <tag> --out <dir>

  --binary    the maracluster executable unpacked from a release installer;
              the DLLs beside it (Windows: OpenMP, runtime) go along
  --release   the GitHub release tag, e.g. rel-1-05, which gives the version
              (1.5 in Python's form)
  --platform  the wheel's platform tag, e.g. linux_x86_64, win_amd64,
              macosx_10_9_x86_64

The wheel holds the launcher package (python/maracluster_launcher) with the
files in maracluster_launcher/bin and the console command maracluster
(.github/workflows/wheels.yml). Python standard library only.
"""

import argparse
import base64
import hashlib
import os
import re
import zipfile

NAME = "maracluster"
PACKAGE = "maracluster_launcher"
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")


def version_from_tag(tag):
    match = re.match(r"rel-(\d+(?:-\d+)*)$", tag)
    if not match:
        raise SystemExit("make_wheel: %s is not a release tag rel-<x>-<y>" % tag)
    return ".".join(str(int(n)) for n in match.group(1).split("-"))


def read(path):
    with open(path, "rb") as handle:
        return handle.read()


def metadata(version):
    readme = read(os.path.join(ROOT, "ReadMe.md")).decode("utf-8")
    return ("Metadata-Version: 2.1\n"
            "Name: %s\n"
            "Version: %s\n"
            "Summary: MaRaCluster: fragment rarity metric for clustering fragment spectra in shotgun proteomics (command line program)\n"
            "Home-page: https://github.com/statisticalbiotechnology/maracluster\n"
            "License: Apache-2.0\n"
            "Classifier: Environment :: Console\n"
            "Classifier: Intended Audience :: Science/Research\n"
            "Classifier: Topic :: Scientific/Engineering :: Bio-Informatics\n"
            "Requires-Python: >=3.8\n"
            "Description-Content-Type: text/markdown\n"
            "\n%s" % (NAME, version, readme)).encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--binary", required=True)
    parser.add_argument("--release", required=True)
    parser.add_argument("--platform", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    version = version_from_tag(args.release)
    dist_info = "%s-%s.dist-info" % (NAME, version)
    bin_dir = os.path.dirname(os.path.abspath(args.binary))
    # (path in the wheel, contents, executable)
    files = [(PACKAGE + "/__init__.py",
              read(os.path.join(ROOT, "python", PACKAGE, "__init__.py")), False)]
    for name in sorted(os.listdir(bin_dir)):
        path = os.path.join(bin_dir, name)
        if path == os.path.abspath(args.binary) or name.lower().endswith(".dll"):
            files.append(("%s/bin/%s" % (PACKAGE, name), read(path),
                          os.access(path, os.X_OK)))
    files += [
        (dist_info + "/METADATA", metadata(version), False),
        (dist_info + "/WHEEL", ("Wheel-Version: 1.0\nGenerator: make_wheel.py\n"
                                "Root-Is-Purelib: false\nTag: py3-none-%s\n"
                                % args.platform).encode("ascii"), False),
        (dist_info + "/entry_points.txt",
         ("[console_scripts]\n%s = %s:maracluster\n" % (NAME, PACKAGE)).encode("ascii"), False),
        (dist_info + "/LICENSE", read(os.path.join(ROOT, "LICENSE")), False),
        (dist_info + "/NOTICE", read(os.path.join(ROOT, "NOTICE")), False),
    ]
    record = []
    for path, data, _ in files:
        digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=")
        record.append("%s,sha256=%s,%d" % (path, digest.decode("ascii"), len(data)))
    record.append(dist_info + "/RECORD,,")
    files.append((dist_info + "/RECORD", ("\n".join(record) + "\n").encode("ascii"), False))

    os.makedirs(args.out, exist_ok=True)
    wheel = os.path.join(args.out, "%s-%s-py3-none-%s.whl" % (NAME, version, args.platform))
    with zipfile.ZipFile(wheel, "w", zipfile.ZIP_DEFLATED) as out:
        for path, data, executable in files:
            info = zipfile.ZipInfo(path, date_time=(2020, 1, 1, 0, 0, 0))
            info.external_attr = (0o100755 if executable else 0o100644) << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            out.writestr(info, data)
    print(wheel)


if __name__ == "__main__":
    main()
