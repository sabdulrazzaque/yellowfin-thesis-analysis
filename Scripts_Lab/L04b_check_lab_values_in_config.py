"""
L04b_check_lab_values_in_config.py  -  are the lab results typed into cbop_config.py still the current lab results?

The observer analysis (scripts 01-13) uses two lab results, typed into Scripts_Observers/cbop_config.py:
    SFL_FROM_CFL = (a, b)          length conversion  FL = a + b x CFL      (lab L02, sheet KEY)
    LAB_LWR_SFL  = a_kg, b         length-weight      W = a x FL^b          (lab L03, sheet KEY)
Run this after L01-L04 and BEFORE observer script 01. It reads the lab KEY sheets and compares.
    OK       -> go on with the observer scripts
    MISMATCH -> copy the lab values into cbop_config.py, then go on (nothing is changed automatically)
"""
import os
import re
import sys

import pandas as pd

import lab_config as cfg

OBS_DIR = os.environ.get("CBOP_SCRIPTS", os.path.join(os.path.dirname(os.path.abspath(cfg.__file__)), "..",
                                                     "Scripts_Observers"))
sys.path.insert(0, os.path.abspath(OBS_DIR))
import cbop_config as C   # noqa: E402

NUM = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"


def key_value(book, item_start):
    path = os.path.join(cfg.TAB_DIR, book)
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} not found - run the lab scripts L01-L04 first")
    k = pd.read_excel(path, sheet_name="KEY")
    r = k[k["Item"].astype(str).str.startswith(item_start)]
    if r.empty:
        raise KeyError(f"'{item_start}' not found in sheet KEY of {book}")
    return str(r["Value"].iloc[0])


def compare(name, lab, conf, rel_tol):
    ok = abs(lab - conf) <= rel_tol * max(abs(conf), 1e-12)
    print(f"  {'OK      ' if ok else 'MISMATCH'} {name:<28} lab {lab:<12.6g} cbop_config {conf:.6g}")
    return ok


print("L04b - lab values used by the observer analysis")
results = []

# conversion: "SFL = 0.781 + 0.9326·CFL"
txt = key_value("L02_lab_morphometrics.xlsx", "Conversion SFL")
a_, b_ = [float(v) for v in re.findall(NUM, txt.split("=", 1)[1])[:2]]
results.append(compare("conversion intercept a", a_, C.SFL_FROM_CFL[0], 0.005))
results.append(compare("conversion slope b", b_, C.SFL_FROM_CFL[1], 0.0005))

# length-weight: "LWR a (kg, cm)" = "1.684e-05", "LWR b (95% CI)" = "3.040 (3.025–3.055)"
a_w = float(re.findall(NUM, key_value("L03_lab_length_weight.xlsx", "LWR a"))[0])
b_w = float(re.findall(NUM, key_value("L03_lab_length_weight.xlsx", "LWR b"))[0])
results.append(compare("LWR a (kg)", a_w, C.LAB_LWR_SFL["a_kg"], 0.005))
results.append(compare("LWR b", b_w, C.LAB_LWR_SFL["b"], 0.0005))

if all(results):
    print("All lab values in cbop_config.py are current. Go on with the observer scripts (00-13).")
else:
    print("\nMISMATCH: copy the lab values above into Scripts_Observers/cbop_config.py "
          "(SFL_FROM_CFL and LAB_LWR_SFL), save, then run the observer scripts.")
