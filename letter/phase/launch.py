from jobs import batch
jobs=[]
for L in [8,16,32,48]:
 for mu in [.49,.745,.62]:
    for B in ([48,96,192] if L<=16 else [96,192]):
        if mu==.62 and B==192:continue
        for r in range(4):
            jobs.append(('gap',L,B,.6,.45,2,mu,r,12000+L*400,24,3000))
for L in [8,12,16,24,32,48]:
 for r in range(4):
    jobs.append(('mott',L,4*L,.6,.45,2,.62,r,15000+L*800,24,4000))
for v,m in [(1,.637),(1.2,.635),(1.4,.63),(1.5,.628),(1.6,.623),(1.7,.622),(1.8,.62)]:
 for L in [8,16,24,32]:
    for r in range(3):
        jobs.append(('tip',L,3*L,.6,.45,v,m,r,12000,20,2000))
batch(jobs,7)
