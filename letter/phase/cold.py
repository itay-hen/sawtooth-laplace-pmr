from jobs2 import batch
jobs=[('ed',3,64,.6,.45,v,.34,r,5000,32,6000) for v in [1,2] for r in range(6)]
for L in [8,12,16,24,32,48]:
 for mu in [.499,.756]:
    for B in [128,256,512]:
        if B>256 and L>24:continue
        for r in range(4):jobs.append(('edge',L,B,.6,.45,2,mu,r,9000+int(L*B*4),16,2000))
batch(jobs,5)
