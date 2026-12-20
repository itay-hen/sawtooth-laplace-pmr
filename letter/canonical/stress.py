from run import run,cf
jobs=[]
for i,(L,N,b) in enumerate([(64,64,8),(64,64,10),(64,64,6),(128,128,6),(256,256,6),(1024,1024,2),(3,2,3),(5,2,1.5),(3,4,2.5)]):
 for r,p in enumerate([.39,.52,.65,.72]):
  jobs.append((f'test{i}_{r}',L,N,b,.6,.45,775713+135*i+28761*r,100,200000 if i<6 else 40000,p))
with cf.ThreadPoolExecutor(7) as e:list(e.map(run,jobs))
