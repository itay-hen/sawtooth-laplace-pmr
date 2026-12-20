from jobs2 import batch
jobs=[]
for L in [8,16,24,32]:
 for m in [.378,.834]:
    for r in range(4):jobs.append(('comm',L,6*L,.6,.45,2,m,r,5000,20,1000 if L<=16 else 500))
for L in [8,16]:
 for v in [1.8,1]:
    for m in [.85,.9,.94,.96]:
        for r in range(3):jobs.append(('off',L,5*L,.6,.45,v,m,r,1600,16,400))
batch(jobs,4)
