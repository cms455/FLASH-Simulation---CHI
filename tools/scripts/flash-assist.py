#!/usr/bin/env python3
import re
import sys
import time
import subprocess
from glob import glob
from argparse import ArgumentParser

RED = "\u001b[31m"
GREEN = "\u001b[32m"
RESET = "\u001b[0m"
RE_PLTFILE_LINE = re.compile(r" \[ [0-9-]+  [0-9:.]+ \] \[IO_writePlotfile\] close: type=plotfile name=(\w+_hdf5_plt_cnt_\d+)")


def follow(filename, whence=2):
    with open(filename) as f:
        f.seek(0, whence)
        while True:
            line = f.readline()
            if not line:
                time.sleep(0.1)
                continue
            yield line


def run(args):
    return subprocess.check_call(args)


def main_loop(dirname, logfile=None):
    # get the logfile
    if logfile is None:
        g = glob(f"{dirname}/*.log")
        if not g:
            print(f"{RED}Error{RESET} No log file found in {dirname}, please use --logfile", file=sys.stderr)
            return False
        elif len(g) == 1:
            logfile = g[0]
            print(f"{GREEN}Found{RESET} log file {logfile}", file=sys.stderr)
        else:
            print(f"{RED}Error{RESET} Too many log files found in {dirname}, please use --logfile", file=sys.stderr)
            return False
    # enter the main loop
    for line in follow(logfile, 0):
        m = RE_PLTFILE_LINE.match(line)
        if m is None:
            continue
        pltbase = m.group(1)
        pltfile = f"{dirname}/{pltbase}"
        print(f"{GREEN}Found{RESET} {pltfile}")
        # repack the file
        run(["ls", "-lh", pltfile])
        run(["mv", pltfile, f"{pltfile}-orig.h5"])
        run(["h5repack", "-v", "-f", "GZIP=1", f"{pltfile}-orig.h5", pltfile])
        run(["rm", "-f" f"{pltfile}-orig.h5"])
        run(["ls", "-lh", pltfile])


def make_parser():
    p = ArgumentParser("flash-assist")
    p.add_argument("dirname", help="Path to directory where flash run is taking place.")
    p.add_argument("-l", "--logfile", help="Path to the logfile for the run.", default=None, dest="logfile")
    return p


def main(args=None):
    p = make_parser()
    ns = p.parse_args(args=args)
    status = main_loop(ns.dirname, logfile=ns.logfile)

    if not status:
        sys.exit(1)


if __name__ == "__main__":
    main()