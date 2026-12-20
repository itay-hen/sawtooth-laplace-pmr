from jobs2 import batch
jobs=[]
for L in [12,24,36,48,64]:
 for v,m in [(.3,.644),(.4,.643),(.2,.644),(.5,.642),(.8,.64),(0,.645)]:
    if L==64 and v not in [.2,.3,.4,.5]:continue
    for r in range(4):
        jobs.append(('bkt',L,3*L,.6,.45,v,m,r,4000,16,1600 if L<36 else (800 if L<48 else 500)))
batch(jobs,4)
