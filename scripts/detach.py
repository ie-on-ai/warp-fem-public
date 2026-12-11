"""Start one command in a new session (survives a restart of the parent session); log to a file."""
import os
import subprocess
import sys
from pathlib import Path

_REPO = Path(__file__).resolve().parents[1]

fh = open(sys.argv[1], "w")
p = subprocess.Popen(sys.argv[2:], stdout=fh, stderr=subprocess.STDOUT, start_new_session=True,
                     cwd=str(_REPO),
                     env={"PATH": "/usr/bin:/bin:/usr/sbin:/opt/local/bin", "HOME": os.path.expanduser("~")})
print(p.pid, sys.argv[1])
