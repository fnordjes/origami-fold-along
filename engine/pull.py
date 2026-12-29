"""Paper boat, last move: one octant of the hull as a bendable sheet (sail O-M-N, flap P-M-N, joined at crease M-N)."""
import numpy as np
from scipy.optimize import least_squares
K=5;q=2**-.5
O,M,N=np.array([0,0,0.]),np.array([0,0,-q]),np.array([q/2,0,-q/2])
idx={};pts=[]
def node(s,i,j):                      # i,j weights of M,N ; rest O (sail) or P (flap)
    k=('c',j) if i+j==K else (s,i,j)
    if k not in idx:idx[k]=len(pts);pts.append((O*(K-i-j)+M*i+N*j)/K+np.array([0,.012*(1-(i+j)/K)*(s=='f'),0]))
    return idx[k]
T=[];
for s in 'sf':
    for i in range(K):
        for j in range(K-i):
            T.append((node(s,i,j),node(s,i+1,j),node(s,i,j+1),s))
            if i+j<K-1:T.append((node(s,i+1,j+1),node(s,i,j+1),node(s,i+1,j),s))
X=np.array(pts);R0=np.array([(O*(K-k[1]-k[2])+M*k[1]+N*k[2])/K if k[0]!='c' else (M*(K-k[1])+N*k[1])/K for k in idx])
E={}
for a,b,c,s in T:
    for u,v,w in((a,b,c),(b,c,a),(c,a,b)):E.setdefault((min(u,v),max(u,v)),[]).append((w,s))
ed=np.array(list(E));L=np.linalg.norm(R0[ed[:,0]]-R0[ed[:,1]],axis=1)
bd=np.array([(u,v,l[0][0],l[1][0]) for (u,v),l in E.items() if len(l)==2 and l[0][1]==l[1][1]])
keys=list(idx);y0=[];x0=[]
for k,n in idx.items():
    s,i,j=(k[0],k[1],k[2]) if k[0]!='c' else ('c',K-k[1],k[1])
    if i==0 or (s=='c' and i==0):y0.append(n)          # O-N, N-P: mirror plane y=0
    if (j==0 and s!='f') or (s=='c' and j==0):x0.append(n)   # O-M: mirror plane x=0
P=idx[('f',0,0)];Oi=idx[('s',0,0)];Mi=idx[('c',0)];Ni=idx[('c',K)]
rest=np.linalg.norm
def res(z,px,prev,kb):
    x=z.reshape(-1,3);d=x[ed[:,0]]-x[ed[:,1]]
    r=[30*(np.sqrt((d*d).sum(1)+1e-12)-L)]
    a,b,c,e=(x[bd[:,t]] for t in range(4))
    n1=np.cross(b-a,c-a);n2=np.cross(e-a,b-a)
    n1/=np.sqrt((n1**2).sum(1)+1e-14)[:,None];n2/=np.sqrt((n2**2).sum(1)+1e-14)[:,None]
    r.append(kb*(n1-n2).ravel())
    r+= [20*x[y0,1],20*x[x0,0],[20*(x[P,0]-px),5*x[Oi,2]]]
    r.append(20*np.minimum(0,x[:,1])) ; r.append(.01*(x-prev).ravel())
    r.append(25*np.minimum(0,gap(x,Ft,sl_)-.012));r.append(25*np.minimum(0,-gap(x,St,fl_)-.012))   # hull walls stay outside the sail
    return np.concatenate([np.ravel(t) for t in r])
fl=[n for k,n in idx.items() if k[0]=='f'];sl=[idx[('s',)+k[1:]] for k in idx if k[0]=='f']
Ft=np.array([t[:3] for t in T if t[3]=='f']);St=np.array([t[:3] for t in T if t[3]=='s'])
sl_=np.array([n for k,n in idx.items() if k[0]=='s']);fl_=np.array([n for k,n in idx.items() if k[0]=='f'])
def gap(x,tri,nodes):
    """signed sideways distance surface - node, for nodes that the triangles cover in side view (0 clearance elsewhere)"""
    a,b,c=(x[tri[:,t]][None] for t in range(3));p=x[nodes][:,None]
    cr=lambda u,v:u[...,0]*v[...,2]-u[...,2]*v[...,0]
    D=cr(b-a,c-a);D=np.where(abs(D)<1e-6,1e-6,D);u=cr(p-a,c-a)/D;v=cr(b-a,p-a)/D
    m=np.minimum(np.minimum(u,v),1-u-v);y=a[...,1]+u*(b-a)[...,1]+v*(c-a)[...,1]-p[...,1]
    on=np.clip(m/.08,0,1)                        # fade in at triangle borders keeps the solver smooth
    sg=1 if tri is Ft else -1
    return np.where(on>0,sg*np.minimum(0,sg*y-.012)*on+sg*.012,sg*.012)
def simulate(end=.58,n=16):
    out=[X];rng=np.random.RandomState(0)
    for px in np.linspace(0,end,n)[1:]:
        s=least_squares(res,(out[-1]+rng.randn(*X.shape)*.001).ravel(),args=(px,out[-1],.12),max_nfev=40);out.append(s.x.reshape(-1,3))
    return out
if __name__=='__main__':
    out=[X];rng=np.random.RandomState(0)
    for px in np.linspace(0,.70,24)[1:]:
        s=least_squares(res,(out[-1]+rng.randn(*X.shape)*.001).ravel(),args=(px,out[-1],.12),max_nfev=40);x=s.x.reshape(-1,3);out.append(x)
        d=np.linalg.norm(x[ed[:,0]]-x[ed[:,1]],axis=1)
        print(f'P.x {px:.2f} strain max {abs(d/L-1).max():.3f} mean {abs(d/L-1).mean():.3f} O{x[Oi].round(2)} M{x[Mi].round(2)} N{x[Ni].round(2)} P{x[P].round(2)}')
    np.savez('pull.npz',X=np.array(out),T=np.array([t[:3] for t in T]),s=[t[3] for t in T])
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    f=plt.figure(figsize=(20,9))
    for c,k in enumerate((4,9,14,19,23)):
        for r,(el,az) in enumerate(((5,-90),(35,-60))):
            ax=f.add_subplot(2,5,r*5+c+1,projection='3d');x=out[k]
            for sx in(1,-1):
                for sy in(1,-1):
                    Y=x*[sx,sy,1]
                    ax.add_collection3d(Poly3DCollection([Y[list(t[:3])] for t in T],facecolors=['#fff' if t[3]=='s' else '#6af' for t in T],edgecolor='k',lw=.3))
            ax.set(xlim=(-.6,.6),ylim=(-.6,.6),zlim=(-.9,.3));ax.view_init(el,az);ax.set_box_aspect((1,1,1));ax.set_title(f'px={x[P,0]:.2f}')
    plt.tight_layout();plt.savefig('pull.png',dpi=60)
