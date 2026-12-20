from run import cases,run,jobs,ThreadPoolExecutor,Path
if __name__=='__main__':
 Path('data').mkdir(exist_ok=True)
 plan=[(a,L,N,b,ns,'hen',seed,nb,par) for a,L,N,b,ns,alg,seed,nb,par in jobs() if alg=='pmr']
 plan.extend([('j',4,2,2,60000,'hen',1040101+i,60,1) for i in range(6)])
 plan.sort(key=lambda j:-j[1]*j[3])
 with ThreadPoolExecutor(7) as ex:
  for j in ex.map(run,plan):pass
