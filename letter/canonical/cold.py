from run import run,cf
jobs=[]
for i,b in enumerate([8,10]):
 for r,p in enumerate([.34,.38,.42,.46,.5,.54,.58,.62]):
  jobs.append((f'cold{i}_{r}',64,64,b,.6,.45,985731+4517*i+139*r,100,600000,p))
with cf.ThreadPoolExecutor(8) as e:list(e.map(run,jobs))
