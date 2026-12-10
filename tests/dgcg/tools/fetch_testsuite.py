#!/usr/bin/env python3
"""Download one adcirc-testsuite case directory, resolving Git LFS files.

    python3 tools/fetch_testsuite.py adcirc_katrina-2d cases/katrina
    python3 tools/fetch_testsuite.py adcirc_irene_holland_new cases/irene --skip fort.15

Files come from https://github.com/adcirc/adcirc-testsuite (branch main,
directory adcirc/CASE). Files stored in Git LFS (e.g. Katrina's fort.2xx wind
files) arrive as ~130-byte pointers from the raw URL; they are fetched again
from the LFS media URL. Subdirectories (e.g. "control") are skipped. --skip
keeps existing local files, e.g. the committed DG-adapted fort.15.
"""
import argparse
import json
import os
import urllib.request

API = "https://api.github.com/repos/adcirc/adcirc-testsuite/contents/adcirc/"
MEDIA = "https://media.githubusercontent.com/media/adcirc/adcirc-testsuite/main/adcirc/"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", help="testsuite directory under adcirc/, e.g. adcirc_katrina-2d")
    ap.add_argument("dest", help="local directory to write to")
    ap.add_argument("--skip", nargs="*", default=[], help="file names not to download")
    a = ap.parse_args()
    os.makedirs(a.dest, exist_ok=True)
    for item in json.load(urllib.request.urlopen(API + a.case, timeout=60)):
        name = item["name"]
        if item["type"] != "file" or name in a.skip:
            print("skip", name)
            continue
        data = urllib.request.urlopen(item["download_url"], timeout=300).read()
        if data.startswith(b"version https://") and b"lfs" in data[:60]:
            data = urllib.request.urlopen(MEDIA + a.case + "/" + name, timeout=600).read()
            print("lfs ", name, len(data))
        else:
            print("get ", name, len(data))
        with open(os.path.join(a.dest, name), "wb") as f:
            f.write(data)


if __name__ == "__main__":
    main()
