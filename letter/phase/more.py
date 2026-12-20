from jobs2 import batch
jobs=[]
for v,m in [(0,.66),(.4,.65),(.8,.64)]:
 for L in [8,16,32]:
    for r in range(2):jobs.append(('low',L,3*L,.6,.45,v,m,r,5000,15,2000))
for L in [8,16,24,32,48]:
 for m in [.38,.80]:
    for r in range(4):jobs.append(('fluid',L,5*L,.6,.45,2,m,r,8000,16,1200))
for L in [8,16,32]:
 for m in [.315,.34,.38,.42,.46,.48,.51,.55,.70,.73,.76,.78,.82,.86]:
    for r in range(2):jobs.append(('eos',L,3*L,.6,.45,2,m,r,6000,14,1000))
batch(jobs,4)
