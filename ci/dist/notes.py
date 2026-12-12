"""Print the CHANGELOG.md section of one version (the release notes).
usage: python3 ci/dist/notes.py VERSION"""
import os
import re
import sys

v = sys.argv[1]
root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
text = open(os.path.join(root, "CHANGELOG.md"), encoding="utf-8").read()
m = re.search(r"^## \[" + re.escape(v) + r"\][^\n]*\n(.*?)(?=^## \[|\Z)", text, re.S | re.M)
if not m:
    sys.exit(f"no CHANGELOG.md section for {v}")
body = m.group(1).strip()
print(body)
print()
print(f"Install this version: `curl -fsSL https://raw.githubusercontent.com/siril-teja/FEBio-Rust/v{v}/install.sh | bash -s -- {v}` "
      "(see README.md, Installation).")
