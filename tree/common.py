"""Basic imports, native pointers and JSON. The only third party Python package is NumPy."""
from pathlib import Path
import sys,os,json,math,ctypes as ct
from functools import lru_cache
from itertools import product,combinations
from math import comb
from fractions import Fraction as R
from time import perf_counter
from collections import Counter
import numpy as np
root=Path(__file__).resolve().parent
FOLDER=root/'treedata'
FOLDER.mkdir(exist_ok=True)
pi=np.pi
def pointer(a):return a.ctypes.data
def jread(f):return json.loads(Path(f).read_text(encoding="utf8"))
def jwrite(f,v):Path(f).write_text(json.dumps(v,allow_nan=False),encoding="utf8")
