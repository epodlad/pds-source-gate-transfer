"""Rebuild all ten PDFs from the included inputs, using one fresh process per figure."""
from pathlib import Path
import subprocess
import sys
here=Path(__file__).resolve().parent
for number in range(2,12):
    subprocess.run([sys.executable,str(here/f'fig{number:02d}.py')],check=True)
subprocess.run([sys.executable, str(here / 'verify_figures.py')], check=True)
