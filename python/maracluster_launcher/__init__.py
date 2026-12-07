"""Starts the maracluster executable that the wheel bundles.

The wheel holds the binary of the CMake build in the bin directory of this
package (see admin/wheels/make_wheel.py). The console command "maracluster"
calls the function of the same name below. There is no Python API: it passes the
command line on and ends with the exit status of the program.
"""

import os
import subprocess
import sys

__all__ = ["executable", "maracluster"]


def executable(name="maracluster"):
    """Returns the path of the bundled program."""
    suffix = ".exe" if os.name == "nt" else ""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bin",
                        name + suffix)
    if not os.path.isfile(path):
        raise FileNotFoundError("the bundled program %s is missing" % path)
    return path


def maracluster():
    exe = executable()
    args = [exe] + sys.argv[1:]
    if os.name != "nt":
        # replaces this process, so signals and the exit status are the
        # program's own
        os.execv(exe, args)
    # Windows has no exec that keeps the console waiting: start the program
    # and wait for it, also after Ctrl-C, which reaches the child as well
    process = subprocess.Popen(args)
    while True:
        try:
            sys.exit(process.wait())
        except KeyboardInterrupt:
            pass
