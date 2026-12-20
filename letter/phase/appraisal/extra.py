from recheck import *
with ThreadPoolExecutor(7) as t:list(t.map(mc,[(v,r) for v in [1,2] for r in range(8,40)]))
for k,c in sorted(groups('l4').items()):
 p=run(k,c); v=k[5];print(v,len(c))
 vals=[.29810664,2.94914098,.21606447,.14757780,.09260984] if v==1 else [.35966873,3.36372560,.26123888,.11822368,.02475291]
 for name,target in zip(['n','kap','atom','C1','D'],vals):print(name,target,p[name],p[name+'_se'],(p[name]-target)/p[name+'_se'])
