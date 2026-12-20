from jobs2 import batch
jobs=[]
for L in [6,8,10,12,16,20,24,32]:
 for B in [256,512,1024]:
    if (L>16 and B==1024) or (L>24 and B==512): continue
    for r in range(4):jobs.append(('hole',L,B,.6,.45,2,.477,r,6000+int(L*B),16,1000))
for L in [6,8,10,12,16,20,24]:
 for B in [512,1024]:
    if L>16 and B==1024: continue
    for r in range(4):jobs.append(('part',L,B,.6,.45,2,.755,r,6000+int(L*B),16,900))
batch(jobs,4)
