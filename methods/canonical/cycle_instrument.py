from pathlib import Path
s=Path('gas.cpp').read_text()
s=s.replace('accept=0;double pairs','auto t0=chrono::steady_clock::now();accept=0;double atom2=0,pairs')
s=s.replace('atom+=T/B+(n&&k?k*e*F[k-1][n-1]/F[k][n]:0);','double aa=T/B+(n&&k?k*e*F[k-1][n-1]/F[k][n]:0); atom+=aa;atom2+=aa*aa;')
s=s[:s.index('  if(i>=0)cout')] + '''  if(i>=0)cout<<i<<" "<<pairs/ns<<" "<<sq/ns<<" "<<atom/ns/L<<" "<<atom2/ns/L/L<<" "<<nonlocal/ns<<" "<<empty/ns<<" "<<cycles/ns<<" "<<1.*accept/ns<<" "<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<"\\n";
 }
}
'''
Path('cycle.cpp').write_text(s)
