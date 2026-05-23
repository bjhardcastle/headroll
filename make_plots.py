from __future__ import annotations

import sys

from headroll.cli import main


if __name__ == "__main__":
    raise SystemExit(main(["plots", *sys.argv[1:]]))
