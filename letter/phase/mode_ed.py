exec(open("ed.py").read().split("for v in [1,2]:")[0].replace('V+=V.T.conj()','V+=V.T.conj();V[:L,:L]+=shift/L').replace('H[i,i]=3*N-2.4*n;', 'H[i,i]=3*N-2.4*n+(N-n)*shift/L;').replace('if q>=2*L and q in s:', 'if q==p or q>=2*L and q in s:'))
for v in [1,2]:
 z=[]
 for shift in [-1e-5,1e-5]:
    z.append(np.log(calc(v,0)[0]))
 print(v,-np.diff(z)[0]/(2e-5*B))
