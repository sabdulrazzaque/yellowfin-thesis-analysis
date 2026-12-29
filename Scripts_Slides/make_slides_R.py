"""
make_slides_R.py  -  PowerPoint of the BLICC and the other R figures and maps. Run after the R scripts (run_all_R_checks.R or the R notebook).
Same as:  python make_figure_slides.py r
"""
import os
import runpy
from pathlib import Path

os.environ["SLIDE_SET"] = "r"
try:
    _here = Path(__file__).resolve().parent
except NameError:                      # %run in a notebook from this folder
    _here = Path(os.getcwd())
try:
    runpy.run_path(str(_here / "make_figure_slides.py"), run_name="__main__")
finally:
    os.environ.pop("SLIDE_SET", None)   # so a later run of make_figure_slides.py is not affected
