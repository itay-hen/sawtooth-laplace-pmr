from run import *
with ThreadPoolExecutor(7) as ex:
 list(ex.map(run,[(a,l,n,b,p//2,'factor',seed+300000,nb,par) for a,l,n,b,p,alg,seed,nb,par in jobs() if alg=='pmr']))
