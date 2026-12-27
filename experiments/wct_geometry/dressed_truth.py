"""Generator-level Drell-Yan masses from CMS NanoAODSIM: Born (LHE), dressed (photons within dR < 0.1 of a lepton added, the
definition of arXiv:1812.10529), bare, and with all prompt photons.  python dressed_truth.py URL OUT START STOP"""
import sys,uproot,numpy as np,awkward as ak
u,o,a,b=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4])
t=uproot.open(u,client_kwargs={"trust_env":True})["Events"]
E=np.geomspace(5,200,1476); K=("pt","eta","phi","pdgId","status","statusFlags")
R={}; N=0; keep=[]
def p4(p,y,f): return np.stack([p*np.cosh(y),p*np.cos(f),p*np.sin(f),p*np.sinh(y)],-1)
def mass(x): 
    s=x.sum(1); return np.sqrt(np.maximum(s[:,0]**2-(s[:,1:]**2).sum(1),0))
for lo in range(a,min(b,t.num_entries),50000):
    e=t.arrays(["GenPart_"+k for k in K]+["LHEPart_"+k for k in K[:4]],entry_start=lo,entry_stop=min(lo+50000,b,t.num_entries)); N+=len(e)
    for nm,pid in (("mu",13),("e",11)):
        l=abs(e.LHEPart_pdgId)==pid; pr=(e.GenPart_statusFlags>>0)&1==1
        g=(abs(e.GenPart_pdgId)==pid)&(e.GenPart_status==1)&pr
        ok=(ak.sum(l,axis=1)==2)&(ak.sum(g,axis=1)==2); x=e[ok]; l=l[ok]; g=g[ok]
        f=(x.GenPart_pdgId==22)&(x.GenPart_status==1)&pr[ok]
        B=p4(*(ak.to_numpy(x["LHEPart_"+k][l]).astype(float) for k in K[:3])); G=[ak.to_numpy(x["GenPart_"+k][g]).astype(float) for k in K[:3]]; Q=p4(*G)
        n=ak.to_numpy(ak.sum(f,axis=1)); own=np.repeat(np.arange(len(n)),n); P=[ak.to_numpy(ak.flatten(x["GenPart_"+k][f])).astype(float) for k in K[:3]]
        D=Q.copy()
        if len(own):
            dr=np.stack([np.hypot(P[1]-G[1][own,i],(P[2]-G[2][own,i]+np.pi)%(2*np.pi)-np.pi) for i in (0,1)],1); i=dr.argmin(1); near=dr.min(1)<0.1
            np.add.at(D,(own[near],i[near]),p4(*P)[near])
            S=Q.sum(1); np.add.at(S,own,p4(*P)); ms=np.sqrt(np.maximum(S[:,0]**2-(S[:,1:]**2).sum(1),0))
        for k,m in (("born",mass(B)),("dressed",mass(D)),("bare",mass(Q)),("allphotons",ms)): R[nm+"_"+k]=R.get(nm+"_"+k,0)+np.histogram(m,E)[0]
np.savez_compressed(o,E=E,N=N,**R); print(o,N,{k:int(v.sum()) for k,v in R.items()},flush=True)
