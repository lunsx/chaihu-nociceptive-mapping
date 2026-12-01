import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import PATHS, REPO_ROOT
import gzip
import scipy.io
import pandas as pd

D = os.path.join(str(PATHS["work"]), "geo_external", "GSE139103", "extracted")
samples = {"CON": "GSM4131028_CON", "INJ": "GSM4131029_INJ",
           "Con2": "GSM4131030_Con2", "Inj2": "GSM4131031_Inj2"}
for tag, pre in samples.items():
    mtx = scipy.io.mmread(os.path.join(D, pre + "_matrix.mtx.txt.gz")).tocsr()
    with gzip.open(os.path.join(D, pre + "_genes.tsv.gz"), "rt") as fh:
        genes = [g.strip().split("\t") for g in fh]
    with gzip.open(os.path.join(D, pre + "_barcodes.tsv.gz"), "rt") as fh:
        nb = sum(1 for _ in fh)
    print(tag, "矩阵(基因x细胞):", mtx.shape, " 细胞数:", nb,
          " 基因格式:", genes[0])
