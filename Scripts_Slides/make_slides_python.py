"""
make_slides_python.py  -  PowerPoint of the observer and lab figures and maps made by Python. Run after the Python scripts (observer 00-13, lab L01-L06).
Same as:  python make_figure_slides.py python
"""
import os
import runpy
from pathlib import Path

os.environ["SLIDE_SET"] = "python"
try:
    _here = Path(__file__).resolve().parent
except NameError:                      # %run in a notebook from this folder
    _here = Path(os.getcwd())
try:
    runpy.run_path(str(_here / "make_figure_slides.py"), run_name="__main__")
finally:
    os.environ.pop("SLIDE_SET", None)   # so a later run of make_figure_slides.py is not affected
