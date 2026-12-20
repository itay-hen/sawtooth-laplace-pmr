from jobs2 import batch
jobs=[]
for L,B,m in [(32,160,.94),(32,160,.96),(24,192,.98),(16,256,.98),(48,384,.378),(48,384,.834),(24,384,.834),(24,384,.378)]:
 for r in range(6): jobs.append(('deep',L,B,.6,.45,2,m,r,4200,16,480 if m>=.94 else 1000))
batch(jobs,8)
