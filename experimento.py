from pathlib import Path
import csv, math, time, platform
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import lil_matrix, csr_matrix
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'resultados'; OUT.mkdir(exist_ok=True)
def puntos(seed,n):
    return np.vstack(([5.,5.],np.random.default_rng(seed).uniform(0,10,(20,2))[:n]))
def costos(p,g=0):
    d=np.linalg.norm(p[:,None]-p[None,:],axis=2)
    # Congestión fija en enlaces entre dos zonas, no tráfico en tiempo real.
    cross=(p[:,0,None]<5)!=(p[None,:,0]<5)
    # Corredor central: penaliza cruces próximos al eje horizontal, no todos por igual.
    central=(np.abs((p[:,1,None]+p[None,:,1])/2-5)<2.5)
    return 3*d*(1+g*cross*central)
def valor(r,c): return sum(c[a,b] for a,b in zip(r,r[1:]+r[:1]))
def exacto(c):
    t=time.perf_counter(); N=len(c); e=[(i,j) for i in range(N) for j in range(i+1,N)]; m=len(e)
    A=lil_matrix((N,m));
    for k,(i,j) in enumerate(e): A[i,k]=A[j,k]=1
    constraints=[LinearConstraint(A.tocsr(),2,2)]; it=0
    while True:
        it+=1; res=milp(np.array([c[i,j] for i,j in e]),integrality=np.ones(m),bounds=Bounds(0,1),constraints=constraints,options={'mip_rel_gap':0.0,'time_limit':60})
        if not res.success: raise RuntimeError(res.message)
        adj=[[] for _ in range(N)]
        for (i,j),x in zip(e,res.x):
            if x>.5: adj[i].append(j); adj[j].append(i)
        unseen=set(range(N)); comps=[]
        while unseen:
            a=min(unseen); comp=[a]; unseen.remove(a); prev=-1; cur=a
            while True:
                nxt=next(x for x in adj[cur] if x!=prev)
                if nxt==a: break
                comp.append(nxt); unseen.remove(nxt); prev,cur=cur,nxt
            comps.append(comp)
        if len(comps)==1:
            r=comps[0]; assert len(r)==N and set(r)==set(range(N)); assert abs(valor(r,c)-res.fun)<1e-6
            return r,valor(r,c),time.perf_counter()-t,it
        for comp in comps:
            s=set(comp); row=csr_matrix([[int(i in s and j in s) for i,j in e]])
            constraints.append(LinearConstraint(row,-np.inf,len(s)-1))
def sa(c,seed,steps=2500):
    t=time.perf_counter(); rng=np.random.default_rng(seed); N=len(c); r=[0]; rem=set(range(1,N))
    while rem:
        j=min(rem,key=lambda j:(c[r[-1],j],j)); r.append(j); rem.remove(j)
    v=valor(r,c); best=r[:]; bv=v; T=max(float(np.mean(c))/3,0.01); alpha=(0.005/T)**(1/steps)
    for _ in range(steps):
        i,j=sorted(rng.choice(np.arange(1,N),2,replace=False)); a,b=r[i-1],r[i]; u,w=r[j],r[(j+1)%N]
        delta=c[a,u]+c[b,w]-c[a,b]-c[u,w]
        if delta<=0 or rng.random()<math.exp(-delta/T):
            r[i:j+1]=r[i:j+1][::-1]; v+=delta
            if v<bv-1e-8: best=r[:]; bv=v
        T*=alpha
    assert set(best)==set(range(N)) and len(best)==N
    return best,valor(best,c),time.perf_counter()-t

def edges(r): return {tuple(sorted((a,b))) for a,b in zip(r,r[1:]+r[:1])}
def save(name,rows):
    with open(OUT/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    rows=[]; sens=[]; coords=[]
    for n in [5,10,15,20]:
        for seed in [42,43,44]:
            p=puntos(seed,n); c=costos(p); r,v,t,k=exacto(c)
            for i,(x,y) in enumerate(p): coords.append(dict(n=n,seed=seed,nodo=i,x=x,y=y))
            rows.append(dict(n=n,seed=seed,metodo='MILP',rep=0,costo=v,segundos=t,brecha=0,ruta='-'.join(map(str,r+[0])),cortes=k))
            for rep in range(5):
                q,w,s=sa(c,seed*100+rep); assert w>=v-1e-7
                rows.append(dict(n=n,seed=seed,metodo='SA',rep=rep,costo=w,segundos=s,brecha=100*(w-v)/v,ruta='-'.join(map(str,q+[0])),cortes=''))
    for n in [5,10,15,20]:
        p=puntos(42,n); base,_,_,_=exacto(costos(p))
        for g in [0,.5,1,2]:
            c=costos(p,g); r,v,t,k=exacto(c); q,w,s=sa(c,4200)
            sens.append(dict(n=n,g=g,costo=v,costo_sa=w,brecha_sa=100*(w-v)/v,base_en_escenario=valor(base,c),aristas_cambiadas=len(edges(r)-edges(base)),ruta='-'.join(map(str,r+[0]))))
    save('corridas.csv',rows);save('sensibilidad.csv',sens);save('coordenadas.csv',coords)
    summary=[]
    for n in [5,10,15,20]:
        x=[r for r in rows if r['n']==n and r['metodo']=='MILP']; y=[r for r in rows if r['n']==n and r['metodo']=='SA']
        summary.append(dict(n=n,milp_costo=np.mean([r['costo'] for r in x]),sa_costo=np.mean([r['costo'] for r in y]),milp_seg=np.median([r['segundos'] for r in x]),sa_seg=np.median([r['segundos'] for r in y]),brecha_media=np.mean([r['brecha'] for r in y]),brecha_max=max(r['brecha'] for r in y),optimos=sum(r['brecha']<1e-7 for r in y),corridas_sa=len(y)))
    save('resumen.csv',summary)
    for field,ylabel,name in [('brecha_media','Brecha media SA (%)','brechas'),('milp_seg','Tiempo mediano (s)','tiempos')]:
        fig,ax=plt.subplots(figsize=(6,3.4)); ax.plot([r['n'] for r in summary],[r[field] for r in summary],'o-',label='SA' if field=='brecha_media' else 'MILP')
        if field=='milp_seg': ax.plot([r['n'] for r in summary],[r['sa_seg'] for r in summary],'s-',label='SA'); ax.set_yscale('log')
        ax.set(xlabel='Clientes',ylabel=ylabel,xticks=[5,10,15,20]);ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(OUT/f'{name}.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(6,3.4));
    for n in [5,10,15,20]:
        z=[r for r in sens if r['n']==n];ax.plot([r['g'] for r in z],[r['costo'] for r in z],'o-',label=f'{n} clientes')
    ax.set(xlabel='Factor adicional de congestión',ylabel='Tiempo de recorrido (min)');ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(OUT/'sensibilidad.png',dpi=180);plt.close(fig)
    for g in [0,2]:
        p=puntos(42,20); r,_,_,_=exacto(costos(p,g)); route=p[r+[0]];fig,ax=plt.subplots(figsize=(5,4));ax.plot(route[:,0],route[:,1],'-o',ms=4);ax.scatter(*p[0],marker='s',s=75,label='Depósito');ax.axvline(5,alpha=.4);ax.axhspan(2.5,7.5,alpha=.08)
        for i,(x,y) in enumerate(p): ax.annotate(str(i),(x,y),fontsize=7,xytext=(3,3),textcoords='offset points')
        ax.set(xlabel='x (km)',ylabel='y (km)',aspect='equal',title=f'20 clientes, congestión g={g}');ax.legend();fig.tight_layout();fig.savefig(OUT/f'ruta_g{g}.png',dpi=180);plt.close(fig)
    (OUT/'entorno.txt').write_text(f'Python {platform.python_version()}\nSciPy {scipy.__version__}\nNumPy {np.__version__}\n{platform.platform()}\n')
    print(summary);print([x for x in sens if x['n']==20])
if __name__=='__main__': main()
