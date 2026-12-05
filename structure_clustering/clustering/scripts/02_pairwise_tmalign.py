#!/usr/bin/env python3
# Contributors: Zi Jia Goh and Siyou He
"""Stage 2: pairwise tmalign."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow import stage_main


if __name__ == "__main__":
    stage_main(2)
