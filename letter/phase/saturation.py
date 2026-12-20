from jobs2 import batch
jobs=[]
for L,B in [(8,48),(16,80),(12,144)]:
 for m in [.8,.85,.88,.90,.92,.94,.96,.97,.98]:
    for r in range(4):
        jobs.append(('sat',L,B,.6,.45,2,m,r,2000,20,600 if L==8 else 350))
batch(jobs,3)
