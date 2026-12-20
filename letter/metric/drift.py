"""Compare half-run and full/empty starts in units of a two-SE difference."""
import numpy as np
import pandas as pd
from pathlib import Path
for path in sorted(Path("data").glob("*_0.dat")):
    if not path.stem.startswith("metric"):continue
    a=np.array([np.loadtxt(p) for p in sorted(path.parent.glob(path.stem[:-1]+"*.dat"))])
    _,_,_,_,_,D,mu,_=path.stem.split("_")
    r=pd.read_csv("summary.csv").query('label=="metric" and Delta==@Dval and mu==@m', local_dict={"Dval":float(D),"m":float(mu)}).iloc[0]
    def offsets(b):
        return (b[0]/8/r.se/2,b[6]*8/96/r.seD/2)
    print(D,mu, "time", *offsets((a[:,10:]-a[:,:10]).mean((0,1))), "start", *offsets((a[1::2]-a[::2]).mean((0,1))))
