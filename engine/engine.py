"""Origami folding engine: flat-folded states with proven layer order + near-rigid animation of complex folds."""
import math, itertools, numpy as np
from collections import defaultdict
from scipy.optimize import least_squares
from pysat.solvers import Cadical153 as Sat
EPS=1e-6
def cross(a,b): return a[0]*b[1]-a[1]*b[0]
def rot2(d): a=math.radians(d); return np.array([[math.cos(a),-math.sin(a)],[math.sin(a),math.cos(a)]])
def refl(p,q):
    p=np.array(p,float);d=np.array(q,float)-p;d/=np.linalg.norm(d)
    A=2*np.outer(d,d)-np.eye(2); return A,p-A@p
def area(P): return .5*sum(cross(P[i],P[(i+1)%len(P)]) for i in range(len(P)))
def clip_half(P,p,d,sgn):
    """part of polygon P with sgn*cross(d,x-p)>=0"""
    out=[];n=len(P);s=[sgn*cross(d,x-p) for x in P]
    s=[0 if abs(v)<EPS else v for v in s]
    for i in range(n):
        a,b,sa,sb=P[i],P[(i+1)%n],s[i],s[(i+1)%n]
        if sa>=0: out.append(a)
        if sa*sb<0: out.append(a+(b-a)*(sa/(sa-sb)))
    return out if len(out)>2 and max(s)>0 else None
def inter_area(P,Q):
    if area(Q)<0:Q=Q[::-1]
    for i in range(len(Q)):
        P=clip_half(P,Q[i],(Q[(i+1)%len(Q)]-Q[i])/np.linalg.norm(Q[(i+1)%len(Q)]-Q[i]),1)
        if P is None:return None
    return P if abs(area(P))>1e-5 else None
def seg_in(P,a,b,strict=True):
    """length interval of segment ab inside polygon's interior"""
    if area(P)<0:P=P[::-1]
    t0,t1=0.,1.
    L=np.linalg.norm(b-a)
    for i in range(len(P)):
        e=P[(i+1)%len(P)]-P[i];e=e/np.linalg.norm(e)
        fa,fb=cross(e,a-P[i])-1e-5,cross(e,b-P[i])-1e-5
        if fa<0 and fb<0:return 0
        if fa<0:t0=max(t0,fa/(fa-fb))
        elif fb<0:t1=min(t1,fa/(fa-fb))
    return max(0,(t1-t0)*L)
class Face:
    __slots__=('v','A','b','parent','moved','up')
    def __init__(s,v,A,b,parent=None):s.v=tuple(v);s.A=A;s.b=b;s.parent=parent;s.moved=False
    @property
    def s(s):return 1 if np.linalg.det(s.A)>0 else -1
    def same(s,o):return np.allclose(s.A,o.A,atol=1e-5) and np.allclose(s.b,o.b,atol=1e-5)
class Model:
    def __init__(m,id,name,w=1,h=1,up='white',rot=0,**meta):
        m.id,m.name,m.meta=id,name,meta;m.up=up;m.w,m.h=w,h
        m.pts=[];m.steps=[];m.marks=[];m.R0=rot2(rot);m.log=[]
        v=[m.vid(np.array(p,float)) for p in[(-w,-h),(w,-h),(w,h),(-w,h)]]
        m.F=[Face(v,m.R0,np.zeros(2))];m.pose=None;m.fr=0
    # --- geometry
    def vid(m,p):
        for i,q in enumerate(m.pts):
            if abs(q[0]-p[0])<2e-6 and abs(q[1]-p[1])<2e-6:return i
        m.pts.append(np.array(p,float));return len(m.pts)-1
    def P(m,f):return [m.pts[i] for i in f.v]
    def G(m,f):return [f.A@m.pts[i]+f.b for i in f.v]
    def paper(m,x,y): return m.R0.T@np.array([x,y],float)   # start-frame coords -> paper coords
    def split(m,f,p,d,paper=False):
        """split along line (folded coords unless paper) -> (left,right)"""
        p=np.array(p,float);d=np.array(d,float)
        if not paper:
            Ai=np.linalg.inv(f.A);p2=Ai@(p-f.b);d2=Ai@d
        else:p2,d2=p,d
        d2=d2/np.linalg.norm(d2);sg=1 if paper else f.s
        r=[]
        for k in(1,-1):
            c=clip_half(m.P(f),p2,d2,k*sg)
            r.append(Face([m.vid(x) for x in c],f.A,f.b,f) if c else None)
        return r
    def hinges(m,F):
        E=defaultdict(list)
        for i,f in enumerate(F):
            for k in range(len(f.v)):
                a,b=f.v[k],f.v[(k+1)%len(f.v)];E[(min(a,b),max(a,b))].append(i)
        H=[];
        for (a,b),l in E.items():
            if len(l)==2:H.append((l[0],l[1],a,b))
            else:
                p,q=m.pts[a],m.pts[b]
                on=any(abs(p[k]-s)<1e-5 and abs(q[k]-s)<1e-5 for k,S in((0,m.w),(1,m.h)) for s in(S,-S))
                assert on,f'{m.id}: T-junction {p} {q}'
        return H
    # --- layer constraints
    def cons(m,F):
        n=len(F);G=[m.G(f) for f in F];H=m.hinges(F)
        ov={}
        for i,j in itertools.combinations(range(n),2):
            X=inter_area(G[i],G[j])
            if X:ov[(i,j)]=X
        var={k:t+1 for t,k in enumerate(ov)}
        def L(a,b):return var[(a,b)] if (a,b) in var else -var[(b,a)] if (b,a) in var else None  # true: a above b
        C=[]
        def eq(x,y):C.append([x,-y]);C.append([-x,y])
        pos=lambda f,v:F[f].A@m.pts[v]+F[f].b
        S=[(i,j,pos(i,a),pos(i,b),F[i].s!=F[j].s) for i,j,a,b in H]
        for i,j,a,b,fo in S:
            for k in range(n):
                if k in(i,j):continue
                if seg_in(G[k],a,b)>1e-4:
                    x,y=L(i,k),L(j,k)
                    if x and y:eq(x,y)
        for (i,j,a,b,f1),(k,l,c,d,f2) in itertools.combinations(S,2):
            if len({i,j,k,l})<4 and not(f1 and f2):pass
            u=(b-a)/np.linalg.norm(b-a)
            if abs(cross(u,c-a))>1e-5 or abs(cross(u,d-a))>1e-5:continue
            ta,tb=0,np.linalg.norm(b-a);tc,td=sorted((u@(c-a),u@(d-a)))
            if min(tb,td)-max(ta,tc)<1e-4:continue
            side=lambda f:np.sign(cross(u,np.mean(G[f],axis=0)-a))
            if f1 and f2:
                if side(i)==side(k) and len({i,j,k,l})==4:
                    v=[L(i,k),L(j,k),L(i,l),L(j,l)]
                    if all(v):
                        for bits in itertools.product((1,-1),repeat=4):
                            if bits.count(-1)%2:C.append([-b*x for b,x in zip(bits,v)])
            elif f1!=f2:
                if f2:(i2,j2),(k2,l2)=(k,l),(i,j)
                else:(i2,j2),(k2,l2)=(i,j),(k,l)
                w=k2 if side(k2)==side(i2) else l2
                if w not in(i2,j2):
                    x,y=L(i2,w),L(j2,w)
                    if x and y:eq(x,y)
            else:
                k2,l2=(k,l) if side(k)==side(i) else (l,k)
                if i!=k2 and j!=l2:
                    x,y=L(i,k2),L(j,l2)
                    if x and y:eq(x,y)
        nb=defaultdict(set)
        for i,j in ov:nb[i].add(j);nb[j].add(i)
        for (i,j),X in ov.items():
            for k in nb[i]&nb[j]:
                if k>j and inter_area(X,G[k]):
                    x,y,z=L(i,j),L(j,k),L(k,i);C.append([-x,-y,-z]);C.append([x,y,z])
        return L,C,ov,H
    def check(m,F,what=''):
        L,C,ov,H=m.cons(F)
        bad=sum(1 for c in C if not any((x>0)==(True) for x in [m._lit(x,ov) for x in c]))
        if bad:
            for c in C:
                if not any(x>0 for x in [m._lit(x,ov) for x in c]):
                    ks=sorted({t for x in c for t in list(ov)[abs(x)-1]});m.log.append('    '+' | '.join(str(np.mean(m.P(F[t]),axis=0).round(2)) for t in ks))
        if bad:m.log.append(f'!! {m.id} step {len(m.steps)} {what}: {bad} layer violations')
        return ov
    def _lit(m,x,ov):   # list order: later index = higher
        k=list(ov)[abs(x)-1] if not hasattr(m,'_k') or m._k[0] is not ov else m._k[1][abs(x)-1]
        if not hasattr(m,'_k') or m._k[0] is not ov:m._k=(ov,list(ov))
        return (1 if k[0]>k[1] else -1)*(1 if x>0 else -1)
    def heights(m,F):
        """compact layer heights; flat-connected faces share one height where possible"""
        n=len(F);G=[m.G(f) for f in F];par=list(range(n))
        def fd(x):
            while par[x]!=x:x=par[x]
            return x
        E=[(i,j) for i,j in itertools.combinations(range(n),2) if inter_area(G[i],G[j])]
        def lv(par_):
            N={fd(i) for i in range(n)};up=defaultdict(set);dg=dict.fromkeys(N,0)
            for i,j in E:
                a,b=fd(i),fd(j)
                if a==b:return None
                if b not in up[a]:up[a].add(b);dg[b]+=1
            q=[x for x in N if dg[x]==0];h=dict.fromkeys(N,0);c=0
            while q:
                x=q.pop();c+=1
                for y in up[x]:
                    h[y]=max(h[y],h[x]+1);dg[y]-=1
                    if dg[y]==0:q.append(y)
            return h if c==len(N) else None
        for i,j,a,b in m.hinges(F):
            if F[i].s==F[j].s:
                a,b=fd(i),fd(j)
                if a!=b:
                    par[b]=a
                    if lv(par) is None:par[b]=b
        h=lv(par);return [h[fd(i)] for i in range(n)]
    # --- steps
    def step(m,text,title=None,**k):m.steps.append(dict(text=text,subs=[],lines=[],arrows=[],**k));return m
    def cm(m,F):
        """crease marks attached to faces as affine coords"""
        out=[]
        for a,b in m.marks:
            for i,f in enumerate(F):
                P=m.P(f);d=b-a;t0,t1=0.,1.;ok=True
                for k in range(len(P)):
                    e=P[(k+1)%len(P)]-P[k];fa,fb=cross(e,a-P[k]),cross(e,b-P[k])
                    if max(fa,fb)<1e-7 : ok=False;break
                    if fa<0:t0=max(t0,fa/(fa-fb))
                    if fb<0:t1=min(t1,fa/(fa-fb))
                if ok and (t1-t0)*np.linalg.norm(d)>1e-3:
                    M=np.linalg.inv(np.array([P[1]-P[0],P[2]-P[0]]).T)
                    out.append([i]+[round(float(x),4) for t in(t0,t1) for x in M@(a+d*t-P[0])])
        return out
    def mesh(m,F0):
        u=sorted({v for f in F0 for v in f.v});ix={v:i for i,v in enumerate(u)}
        pos={}
        for f in F0:
            for v in f.v:
                x=f.A@m.pts[v]+f.b
                if v in pos:assert np.allclose(pos[v],x,atol=1e-4),f'{m.id} step {len(m.steps)} torn at {m.pts[v]}'
                pos[v]=x
        return u,ix,np.array([pos[v] for v in u])
    def emit(m,k,F0,h0,h1,**x):
        u,ix,X=m.mesh(F0)
        d=dict(k=k,F=[[ix[v] for v in f.v] for f in F0],s=[f.s for f in F0],h0=h0,h1=h1,V=np.round(X,4).tolist(),
               hg=[[ix[a],ix[b],i,j] for i,j,a,b in m.hinges(F0)],cm=m.cm(F0),**x)
        m.steps[-1]['subs'].append(d);return d
    def fold(m,p,q,at,n=None,dir='v',unfold=False,skip=0,arrow=None,ring=None,place=None,mark=True,line=True):
        """simple fold along p-q; `at`: point on the moving flap; n: how many layers from the top ('v') / bottom ('m')"""
        p,q,at=[np.array(x,float) for x in(p,q,at)];d=(q-p)/np.linalg.norm(q-p)
        if cross(d,at-p)<0:d=-d
        sp=[m.split(f,p,d) for f in m.F]          # (moving, static)
        def inside(f):
            G=m.G(f);G=G if f.s>0 else G[::-1]
            return all(cross(G[(i+1)%len(G)]-G[i],at-G[i])>-1e-9 for i in range(len(G)))
        c=[i for i,(a,b) in enumerate(sp) if a and inside(a)]
        c=c[::-1] if dir=='v' else c
        if n=='half':n=len(c)//2
        c=c[skip:skip+n] if n else c[skip:]
        assert c,f'{m.id} step {len(m.steps)}: nothing at {at}'
        E=defaultdict(list)
        online=lambda f,v:abs(cross(d,f.A@m.pts[v]+f.b-p))<1e-5
        for i,(a,b) in enumerate(sp):
            if a:
                for k in range(len(a.v)):
                    u,w=a.v[k],a.v[(k+1)%len(a.v)]
                    if n is None or not(online(a,u) and online(a,w)):E[(min(u,w),max(u,w))].append(i)
        nb=defaultdict(set)
        for l in E.values():
            if len(l)==2:nb[l[0]].add(l[1]);nb[l[1]].add(l[0])
        sel=set(c);st=list(c)
        while st:
            for y in nb[st.pop()]:
                if y not in sel:sel.add(y);st.append(y)
        A,b=refl(p,p+d)
        F0=[];mv=[]
        for i,f in enumerate(m.F):
            if i in sel:
                if sp[i][1]:F0.append(sp[i][1]);mv.append(0)
                F0.append(sp[i][0]);mv.append(1)
            else:F0.append(f);mv.append(0)
        F1=[Face(f.v,A@f.A,A@f.b+b,f.parent) if k else f for f,k in zip(F0,mv)]
        st_=[i for i,k in enumerate(mv) if not k];mo=[i for i,k in enumerate(mv) if k][::-1]
        order=st_+mo if dir=='v' else mo+st_
        if place is not None:   # tuck: number of static layers at the landing spot that stay above
            tgt=A@at+b;hit=[i for i in st_ if m._in(F0[i],tgt)]
            cut=st_.index(hit[len(hit)-place]) if dir=='v' else st_.index(hit[place-1])+1
            order=st_[:cut]+mo+st_[cut:]
        for f,k in zip(F1,mv):f.moved=bool(k)
        F2=[F1[i] for i in order]
        m.check(F2,'fold')
        g=m.heights(F2);h1=[0]*len(F0)
        for k,i in enumerate(order):h1[i]=g[k]
        h0=m.heights(F0)
        m.emit('rot',F0,h0,h1,mv=mv,ax=[*np.round(p,4).tolist(),*np.round(d,4).tolist()],sg=1 if dir=='v' else -1,un=unfold)
        # diagram
        segs=[]
        for i,j,a_,b_ in m.hinges(F0):
            if mv[i]!=mv[j]:
                segs.append((F0[i].A@m.pts[a_]+F0[i].b,F0[i].A@m.pts[b_]+F0[i].b))
        S=m.steps[-1];ts=sorted((d@(x-p)) for s in segs for x in s)
        if segs and line:S['lines'].append([*(p+d*ts[0]).round(4).tolist(),*(p+d*ts[-1]).round(4).tolist(),dir])
        vs=[F0[i].A@m.pts[v]+F0[i].b for i,k in enumerate(mv) if k for v in F0[i].v]
        fr=np.array(arrow,float) if arrow is not None else max(vs,key=lambda x:round(cross(d,x-p),4)-1e-3*abs(d@(x-at)))
        to=A@fr+b
        if ring is None:
            tg=[f.A@m.pts[v]+f.b for f in m.F for v in f.v]+[f.A@(x if t==0 else y if t==1 else(x+y)/2)+f.b for x,y in m.marks for f in m.F for t in(0,1,2)]
            ring=any(np.linalg.norm(t-to)<1e-3 for t in tg)
        if mark:S['arrows'].append([*fr.round(4).tolist(),*to.round(4).tolist(),('u' if unfold else '')+dir,int(ring)])
        if unfold:
            for i,j,a_,b_ in m.hinges(F0):
                if mv[i]!=mv[j]:m.marks.append((m.pts[a_],m.pts[b_]))
        else:
            for f in F2:f.parent=None
            m.F=F2
        return m
    def _in(m,f,x):
        G=m.G(f);G=G if f.s>0 else G[::-1]
        return all(cross(G[(i+1)%len(G)]-G[i],x-G[i])>1e-6 for i in range(len(G)))
    def unfold(m,p,q,at,n=None,dir='v',**k): return m.fold(p,q,at,n,dir,line=False,**k)
    def turn(m):
        h=m.heights(m.F);H=max(h);S=np.diag([-1.,1.])
        m.emit('turn',m.F,h,[H-x for x in h])
        m.F=[Face(f.v,S@f.A,S@f.b) for f in m.F][::-1];m.steps[-1]['sym']='turn';return m
    def spin(m,deg):
        h=m.heights(m.F);m.emit('spin',m.F,h,h,ang=deg);R=rot2(deg)
        m.F=[Face(f.v,R@f.A,R@f.b) for f in m.F];m.steps[-1]['sym']='spin%+d'%deg;return m
    # --- complex folds
    def cut(m,F,segs):
        for s in segs:
            p,q=np.array(s[0],float),np.array(s[1],float);o=[]
            for f in F:
                if seg_in(m.P(f),p,q)>1e-4:
                    a,b=m.split(f,p,q-p,paper=True)
                    r=[x for x in(a,b) if x]
                    for x in r:x.parent=f.parent or f
                    o+=r
                else:o.append(f)
            F=o
        return F
    def onseg(m,s,a,b):
        p,q=np.array(s[0],float),np.array(s[1],float);u=(q-p);L=np.linalg.norm(u);u/=L;x=(m.pts[a]+m.pts[b])/2-p
        e=m.pts[b]-m.pts[a];e=e/np.linalg.norm(e)
        return abs(cross(u,x))<1e-4 and -1e-4<u@x<L+1e-4 and abs(cross(u,e))<1e-3
    def reverse(m,p,q,at,kind='in',n=None,upper=None,hint=(),arrow=None,skip=0,**k):
        """inside / outside reverse fold of the flap at `at`"""
        p,q,at=[np.array(x,float) for x in(p,q,at)];d=(q-p)/np.linalg.norm(q-p)
        if cross(d,at-p)<0:d=-d
        sp=[m.split(f,p,d) for f in m.F]
        c=[i for i,(a,b) in enumerate(sp) if a and m._in(a,at)][::-1]
        c=c[skip:skip+n] if n else c[skip:]
        nb=defaultdict(set);E=defaultdict(list)
        for i,(a,b) in enumerate(sp):
            if a:
                for z in range(len(a.v)):
                    u,w=a.v[z],a.v[(z+1)%len(a.v)]
                    if not all(abs(cross(d,a.A@m.pts[v]+a.b-p))<1e-5 for v in(u,w)):E[(min(u,w),max(u,w))].append(i)
        for l in E.values():
            if len(l)==2:nb[l[0]].add(l[1]);nb[l[1]].add(l[0])
        sel=set(c);st=list(c)
        while st:
            for y in nb[st.pop()]:
                if y not in sel:sel.add(y);st.append(y)
        half=upper if upper else len(c)//2
        mid=(c[half-1]+c[half])/2          # list index between upper and lower half
        A,b=refl(p,p+d);F0=[];mvd=[];old=[]
        for i,f in enumerate(m.F):
            if i in sel:
                if sp[i][1]:F0.append(sp[i][1]);mvd.append(0);old.append(i)
                F0.append(sp[i][0]);mvd.append(1);old.append(i)
            else:F0.append(f);mvd.append(0);old.append(i)
        F1=[Face(f.v,A@f.A,A@f.b+b) if k_ else f for f,k_ in zip(F0,mvd)]
        units=[]
        for i,j,a_,b_ in m.hinges(F0):
            if mvd[i]!=mvd[j] and old[i]==old[j]:
                s_,m_=(i,j) if mvd[j] else(j,i)
                up=old[i]>mid
                units.append((s_,m_) if up==(kind=='in') else (m_,s_))
        # layers of one half keep their mutual order as seen from outside
        for i,j in itertools.combinations(range(len(F0)),2):
            if mvd[i] and mvd[j] and (old[i]>mid)==(old[j]>mid):units.append(('?',i,j,old[i],old[j]))
        for i in range(len(F0)):
            for j in range(len(F0)):
                if mvd[i] and not mvd[j] and (kind=='in' or j in[t for t in range(len(F0)) if old[t] in sel]):
                    o=(j,i) if (old[j]>mid)==(kind=='in') else (i,j)
                    units.append(('s',*o))
        # The two halves of the tip turn inside out around the spine while the spine swings about its pivot Q.
        # half-turn about the spine, then in-plane rotation = reflection in the fold line, so this is exact.
        up={v for i,f in enumerate(F0) if mvd[i] and old[i]>mid for v in f.v};lo={v for i,f in enumerate(F0) if mvd[i] and old[i]<mid for v in f.v}
        sp_=[(a_,b_) for i,j,a_,b_ in m.hinges(F0) if mvd[i] and mvd[j] and (old[i]>mid)!=(old[j]>mid)]
        at2={v:f.A@m.pts[v]+f.b for i,f in enumerate(F0) for v in f.v}
        ps=[at2[v] for s_ in sp_ for v in s_];Q=min(ps,key=lambda x:abs(cross(d,x-p)));Z=max(ps,key=lambda x:abs(cross(d,x-p)))
        assert abs(cross(d,Q-p))<1e-4,'spine does not reach the fold line'
        ax=(Z-Q)/np.linalg.norm(Z-Q);assert all(abs(cross(ax,x-Q))<1e-4 for x in ps),'spine not straight'
        ax1=A@ax;al=math.atan2(cross(ax,ax1),ax@ax1);pe=np.array([-ax[1],ax[0]]);sgk=1 if kind=='in' else -1
        def kin(t,u,X):
            t=t*t*(3-2*t);R=rot2(math.degrees(al*t));Y=X.copy()
            for r_,v in enumerate(u):
                if (v in up or v in lo) and abs(cross(d,at2[v]-p))>1e-5:   # points on the crease stay put
                    x=at2[v]-Q;s_,w_=x@ax,x@pe;zz=abs(w_)*math.sin(math.pi*t)*(0 if v in up and v in lo else 1 if v in up else -1)*sgk
                    if abs(w_)<1e-6:zz=0
                    Y[r_]=[*(Q+R@(s_*ax+w_*math.cos(math.pi*t)*pe)),zz]
            return Y
        m._finish(F0,F1,old,units,hint,kind='rev',kin=kin,lines=[(p,q)],**k)
        S=m.steps[-1];seg=[F0[i].A@m.pts[v]+F0[i].b for i,j,a_,b_ in m.hinges(F0) if mvd[i]!=mvd[j] for v in(a_,b_)]
        ts=sorted(d@(x-p) for x in seg);S['lines'].append([*(p+d*ts[0]).round(4).tolist(),*(p+d*ts[-1]).round(4).tolist(),'m' if kind=='in' else 'v'])
        vs=[F0[i].A@m.pts[v]+F0[i].b for i,k_ in enumerate(mvd) if k_ for v in F0[i].v]
        fr=np.array(arrow,float) if arrow is not None else max(vs,key=lambda x:cross(d,x-p));to=A@fr+b
        S['arrows'].append([*fr.round(4).tolist(),*to.round(4).tolist(),'r'+kind[0],0]);return m
    def collapse(m,segs,fix,hint=(),arrows=(),push=(),show=None,**k):
        """complex move given as crease changes in paper coords: (p,q,'V'|'M'|'?'|'-')"""
        idx={id(f):i for i,f in enumerate(m.F)}
        for f in m.F:f.parent=None
        F0=m.cut(m.F,segs);old=[idx[id(f.parent or f)] for f in F0]
        mv={};H=m.hinges(F0)
        for h,(i,j,a,b) in enumerate(H):
            r='0' if F0[i].s==F0[j].s else 'old'
            for s in segs:
                if m.onseg(s,a,b):r=s[2]
            mv[h]=r
        fx=next(i for i,f in enumerate(F0) if m._inp(f,fix))
        T={fx:(F0[fx].A,F0[fx].b)};st=[fx];nb=defaultdict(list)
        for h,(i,j,a,b) in enumerate(H):nb[i].append((j,h));nb[j].append((i,h))
        while st:
            i=st.pop();A,b=T[i]
            for j,h in nb[i]:
                if mv[h] in('0','-'):N=(A,b)
                else:
                    B,c=refl(m.pts[H[h][2]],m.pts[H[h][3]]);N=(A@B,A@c+b)
                if j not in T:T[j]=N;st.append(j)
                else:
                    e=max(np.abs(T[j][0]-N[0]).max(),np.abs(T[j][1]-N[1]).max())
                    assert e<1e-3,f'{m.id} step {len(m.steps)}: creases do not fold flat near {m.pts[H[h][2]]}-{m.pts[H[h][3]]}'
        F1=[Face(f.v,*T[i]) for i,f in enumerate(F0)];units=[]
        for h,(i,j,a,b) in enumerate(H):
            if mv[h] in('V','M'):
                above=(mv[h]=='V')==(F1[i].s>0);units.append((j,i) if above else (i,j))
            elif mv[h]=='old' :units.append(('mv',i,j,old[i],old[j],F0[i].s==F1[i].s))
        S=m.steps[-1]
        for s in (segs if show is None else show):
            for h,(i,j,a,b) in enumerate(H):
                if m.onseg(s,a,b) and s[2]!='-':
                    pass
        m._finish(F0,F1,old,units,hint,kind='col',**k)
        # diagram lines: new creases on visible faces
        G=[m.G(f) for f in F0]
        for h,(i,j,a,b) in enumerate(H):
            if mv[h] in('0','old') : continue
            if mv[h]=='-' or F0[i].s!=F0[j].s:continue
            x,y=F0[i].A@m.pts[a]+F0[i].b,F0[i].A@m.pts[b]+F0[i].b
            top=max(i,j)
            if any(old[t]>old[top] and seg_in(G[t],x,y)>1e-3 for t in range(len(F0))):continue
            i1,j1=i,j;ab=S['_o1'][j]>S['_o1'][i]     # j above i afterwards
            V=ab==(F1[i].s>0);see='v' if V==(F0[i].s>0) else 'm'
            S['lines'].append([*x.round(4).tolist(),*y.round(4).tolist(),see])
        for a in arrows:S['arrows'].append([*map(float,a[:4]),a[4] if len(a)>4 else 'v',0])
        for a in push:S['arrows'].append([*map(float,a),'p',0])
        return m
    def _inp(m,f,x):
        P=m.P(f);return all(cross(P[(i+1)%len(P)]-P[i],np.array(x,float)-P[i])>1e-6 for i in range(len(P)))
    def _finish(m,F0,F1,old,units,hint,kind,lines=(),frames=18,w=.25,kin=None,**k):
        L,C,ov,H=m.cons(F1);n=len(F1);sat=Sat(bootstrap_with=C);A=[]
        soft=[]
        for u in units:
            if u[0]=='mv':
                _,i,j,oi,oj,same=u
                if oi!=oj:
                    x=L(i,j) if (oi>oj)==same else L(j,i)
                    if x:A.append(x)
            elif u[0]=='s':
                x=L(u[1],u[2])
                if x:soft.append(x)
            elif u[0]=='?':
                _,i,j,oi,oj=u
                if oi!=oj:
                    x=L(j,i) if oi>oj else L(i,j)      # nested tacos: order inside a half flips
                    if x:soft.append(x)
            else:
                x=L(*u)
                assert x,f'hinge faces do not overlap';A.append(x)
        for a,b in hint:
            i=next(t for t,f in enumerate(F1) if m._inp(f,a));j=next(t for t,f in enumerate(F1) if m._inp(f,b))
            x=L(i,j);assert x,f'hint {a}{b} no overlap';A.append(x)
        for i,j in ov:
            if F1[i].same(F0[i]) and F1[j].same(F0[j]) and old[i]!=old[j]:
                soft.append(L(i,j) if old[i]>old[j] else L(j,i))
        assert sat.solve(assumptions=A),f'{m.id} step {len(m.steps)}: no valid layer order'
        keep=[]
        drop=0
        if sat.solve(assumptions=A+soft):keep=soft
        else:
            for s in soft:
                if sat.solve(assumptions=A+keep+[s]):keep.append(s)
                else:drop+=1
        cnt=0;first=None;s2=Sat(bootstrap_with=C+[[x] for x in A+keep])
        amb=set()
        while cnt<4 and s2.solve():
            M=s2.get_model()[:len(ov)];cnt+=1
            if first is None:first=M
            else:amb|={list(ov)[abs(x)-1] for x,y in zip(M,first) if x!=y}
            s2.add_clause([-x for x in M]) if M else None
            if not M:break
        up=defaultdict(set);dg=[0]*n
        for x,(i,j) in zip(first or [],ov):
            a,b=(j,i) if x>0 else(i,j)
            up[a].add(b);dg[b]+=1
        q=[i for i in range(n) if not dg[i]];o=[]
        while q:
            q.sort(key=lambda i:-old[i]);i=q.pop();o.append(i)
            for y in up[i]:
                dg[y]-=1
                if not dg[y]:q.append(y)
        assert len(o)==n,'cyclic layers'
        F2=[F1[i] for i in o];m.check(F2,kind)
        g=m.heights(F2);h1=[0]*n
        for r,i in enumerate(o):h1[i]=g[r]
        o1=[0]*n
        for r,i in enumerate(o):o1[i]=r
        # animation
        S=m.steps[-1];S['_o1']=o1
        ang=lambda F,od,i,j:0 if F[i].s==F[j].s else (180 if (od[j]>od[i])==(F[i].s>0) else -180)
        a0=[ang(F0,old if old[i]!=old[j] else old,i,j) for i,j,_,_ in H];a1=[ang(F1,o1,i,j) for i,j,_,_ in H]
        fx=next((i for i in range(n) if F0[i].same(F1[i])),0)
        u,ix,X0=m.mesh(F0);_,_,X1=m.mesh(F1)
        E=np.c_[X1,np.zeros(len(X1))];X=np.c_[X0,np.zeros(len(X0))]
        mvf={i for i in range(n) if not F0[i].same(F1[i])}
        gape=[(36 if kind=='rev' else 22) if abs(p_)==180 and p_==q_ and (i in mvf or j in mvf or (kind=='rev' and any(t in mvf for t in range(n) for (x_,y_,_,_) in H if (t,i) in((x_,y_),(y_,x_)) or (t,j) in((x_,y_),(y_,x_))))) else 0 for (i,j,_,_),p_,q_ in zip(H,a0,a1)]
        fr,st=m.solve(F0,H,u,ix,X,a0,a1,fx,frames,w,end=E,gape=gape) if kin is None else (None,0)
        if kin is not None:
            fr=[];st=0
            for t in range(1,30):fr.append(kin(t/30,u,X))
        fr=[X]+fr+[E]
        m.emit('mesh',F0,m.heights(F0),h1,s1=[f.s for f in F1],fr=[np.round(x,3).ravel().tolist() for x in fr])
        m.log.append(f'{m.id} step {len(m.steps)} {kind}: faces {n}, orders {cnt}{amb if cnt>1 else ""}, dropped {drop}, strain {st:.3f}, end gap {np.abs(fr[-2]-E).max():.3f}')
        if cnt>1:
            for i,j in list(amb)[:4]:m.log.append(f'     ambiguous {np.mean(m.P(F1[i]),axis=0).round(2)} {np.mean(m.P(F1[j]),axis=0).round(2)}')
        for f in F2:f.parent=None
        m.F=F2
    def open_flat(m,at,n,arrows=(),frames=26):
        """open the pocket of a right-angled hat (apex at 0,0) and flatten it the other way.
        Front/back x left/right are four rigid 45 degree panels around the apex: an exact spherical four-bar linkage."""
        C2=[[i for i,f in enumerate(m.F) if m._in(f,np.array([s*at[0],at[1]],float))][::-1] for s in(1,-1)]
        if n=='half':assert all(len(c)%2==0 for c in C2);N2=[len(c)//2 for c in C2]
        else:N2=[n,n]
        thr=min(c[k-1] for c,k in zip(C2,N2));assert thr>max(c[k] for c,k in zip(C2,N2)),'pocket is not a clean split';F0=[];old=[]
        for i,f in enumerate(m.F):
            for x in m.split(f,(0,0),(0,1)):
                if x:F0.append(x);old.append(i)
        fr_=[o>=thr for o in old];rt=[np.mean(m.G(f),axis=0)[0]>0 for f in F0];q=math.sqrt(.5)
        co=lambda x:(-x[1]-abs(x[0]),abs(x[0])/q)                         # components along the centre line and the slanted edge
        F1=[]
        for f,a,b in zip(F0,fr_,rt):
            sg=1 if b else -1
            C=np.array([[-sg,-1],[sg/q,0]])                               # (x,y) -> (c1,c2)
            M_=np.array([[-q if a else q,0],[-q,-1]])@C;F1.append(Face(f.v,M_@f.A,M_@f.b))
        ix_=range(len(F0));part=lambda a,b:[i for i in ix_ if fr_[i]==a and rt[i]==b]
        order=part(1,0)[::-1]+part(0,0)+part(1,1)+part(0,1)[::-1]
        for f,b in zip(F1,rt):f.up=int(b)                                 # viewer's side of the flattened pocket
        F2=[F1[i] for i in order];m.check(F2,'open');g=m.heights(F2);h1=[0]*len(F0)
        for k_,i in enumerate(order):h1[i]=g[k_]
        u,ix,X0=m.mesh(F0);_,_,X1=m.mesh(F1);own={}
        for i,f in enumerate(F0):
            for v in f.v:own[v]=(fr_[i],rt[i])
        fr=[np.c_[X0,np.zeros(len(X0))]]
        for k_ in range(1,frames):
            t=k_/frames;be=math.pi/4*math.sin(math.pi*t/2);al=math.acos(min(1,q/math.cos(be)));ps=math.pi/2*t*t*(3-2*t);Y=[]
            for v,x in zip(u,X0):
                a,b=own[v];c1,c2=co(x);s_=1 if a else -1;t_=1 if b else -1
                p=c1*np.array([0,-math.cos(be),s_*math.sin(be)])+c2*np.array([t_*math.sin(al),-math.cos(al),0])
                Y.append([p[0]*math.cos(ps)-p[2]*math.sin(ps),p[1],p[0]*math.sin(ps)+p[2]*math.cos(ps)])
            fr.append(np.array(Y))
        fr.append(np.c_[X1,np.zeros(len(X1))])
        P=[np.array([m.pts[v] for v in f.v]) for f in F0];U={v:m.pts[v] for v in u};w_=0
        for Y in fr:
            for f in F0:
                for a,b in itertools.combinations(f.v,2):w_=max(w_,abs(np.linalg.norm(Y[ix[a]]-Y[ix[b]])-np.linalg.norm(U[a]-U[b])))
        m.log.append(f'{m.id} step {len(m.steps)} open: faces {len(F0)}, length error {w_:.1e}')
        m.emit('mesh',F0,m.heights(F0),h1,s1=[f.s for f in F1],fr=[np.round(x,3).ravel().tolist() for x in fr])
        for a in arrows:m.steps[-1]['arrows'].append([*map(float,a[:4]),a[4],0])
        for f in F2:f.parent=None
        m.F=F2;return m
    def pull(m,flap,arrows=(),stand=(90,0,0)):
        """last move of the paper boat: every layer follows the bent sheet simulated in pull.py"""
        import pull as S
        Z=S.simulate();K=S.K;q=math.sqrt(.5);h=m.heights(m.F);top=len(m.F)
        isf=[int(any(m._inp(g,np.mean(m.P(f),axis=0)) for g in flap)) for f in m.F]
        half=[f.up for f in m.F];pk=0                                       # which side of the pocket each layer is on
        for sx in(1,-1):
            I=[i for i,f in enumerate(m.F) if np.mean(m.G(f),axis=0)[0]*sx>0]
            lo,hi=max(h[i] for i in I if not half[i]),min(h[i] for i in I if half[i]);assert lo<hi;pk+=(lo+hi)/4
        F0=[(f,i) for i,f in enumerate(m.F)]
        L=[((j*q/2/K*s,0),(0,1)) for j in range(K) for s in((1,-1) if j else (1,))]
        L+=[((0,-j*q/K),(1,s)) for j in range(K+1) for s in(1,-1)]
        for p,d in L:
            N=[]
            for f,i in F0:
                for x in m.split(f,p,d):
                    if x:N.append((x,i))
            F0=N
        org=[i for f,i in F0];F0=[f for f,i in F0];u,ix,X=m.mesh(F0);own={}
        for f,i in zip(F0,org):
            sx=1 if np.mean(m.G(f),axis=0)[0]>0 else -1
            for v in f.v:own.setdefault(v,(sx,1 if half[i] else -1,isf[i]))
        W=[]
        for v,x in zip(u,X):                                                 # barycentric position in the simulation grid
            sx,sy,fl=own[v];n_=abs(x[0])/(q/2);m_=(-x[1]-abs(x[0]))/q
            a,b=max(0,m_*K),max(0,n_*K);i,j=min(int(a+1e-6),K),min(int(b+1e-6),K);fa,fb=max(0,a-i),max(0,b-j)
            if fa+fb<=1+1e-6:w=[((i,j),1-fa-fb),((i+1,j),fa),((i,j+1),fb)]
            else:w=[((i+1,j+1),fa+fb-1),((i,j+1),1-fa),((i+1,j),1-fb)]
            W.append((sx,sy,[(S.idx[('c',ij[1])] if sum(ij)==K else S.idx[('f' if fl else 's',*ij)],c) for ij,c in w if abs(c)>1e-5]))
        fr=[np.c_[X,np.zeros(len(X))]]
        for x in Z[1:]:fr.append(np.array([[sx*(y:=sum(c*x[k_] for k_,c in w))[0],y[2],sy*y[1]] for sx,sy,w in W]))
        from scipy.spatial.transform import Rotation as R
        c=fr[-1].mean(0);V=R.from_euler('xyz',stand,degrees=True).as_rotvec()
        fr=[(x-c)@R.from_rotvec(V*i/(len(fr)-1)).as_matrix().T+c for i,x in enumerate(fr)]
        H=m.hinges(F0);hh=[h[i] for i in org]
        m.steps[-1]['subs'].append(dict(k='mesh',F=[[ix[v] for v in f.v] for f in F0],s=[f.s for f in F0],s1=[f.s for f in F0],h0=hh,h1=hh,pose=1,p0=0,pk=pk,sheet=[4*half[i]+2*isf[i]+int(isf[i] and np.mean(m.G(f),axis=0)[0]>0) for f,i in zip(F0,org)],
            V=np.round(X,4).tolist(),hg=[[ix[a],ix[b],i,j]+([1] if org[i]==org[j] else []) for i,j,a,b in H],cm=m.cm(F0),fr=[np.round(x,3).ravel().tolist() for x in fr]))
        for a in arrows:m.steps[-1]['arrows'].append([*map(float,a[:4]),a[4],0])
        m.log.append(f'{m.id} step {len(m.steps)} pull: faces {len(F0)}, vertices {len(u)}');m.pose=True;return m
    def solve(m,F,H,u,ix,X,a0,a1,fx,frames,w,end=None,W=8,ts=None,gape=None):
        """drive hinges a0->a1 (deg) while keeping every facet rigid"""
        U=np.array([m.pts[v] for v in u]);pr=set()
        for f in F:
            for a,b in itertools.combinations([ix[v] for v in f.v],2):pr.add((min(a,b),max(a,b)))
        pr=np.array(sorted(pr));L0=np.linalg.norm(U[pr[:,0]]-U[pr[:,1]],axis=1)
        quads=[]
        for f in F:
            v=[ix[x] for x in f.v]
            for t in range(3,len(v)):quads.append((v[0],v[1],v[2],v[t]))
        quads=np.array(quads,int).reshape(-1,4)
        tri=[]
        for f in F:
            v=[ix[x] for x in f.v];best=max(itertools.combinations(range(len(v)),3),key=lambda t:abs(cross(U[v[t[1]]]-U[v[t[0]]],U[v[t[2]]]-U[v[t[0]]])));tri.append([v[t] for t in best])
        tri=np.array(tri)
        I=np.array([h[0] for h in H]);J=np.array([h[1] for h in H])
        ea=[];eb=[]
        for i,j,a,b in H:
            v=F[i].v;k=v.index(a)
            if v[(k+1)%len(v)]!=b:a,b=b,a
            ea.append(ix[a]);eb.append(ix[b])
        ea,eb=np.array(ea),np.array(eb);w=w*np.array([0.02 if x is None else 1 for x in a1]);a1=[y if x is None else x for x,y in zip(a1,a0)];a0,a1=np.radians(np.array(a0,float)),np.radians(np.array(a1,float))
        fv=np.array([ix[v] for v in F[fx].v]);X0=X.copy();nV=len(u)
        def vec(x,tg,prev,wp):
            d=x[pr[:,0]]-x[pr[:,1]];l=np.sqrt((d*d).sum(1)+1e-12)
            r=[W*(l-L0)]
            e1=x[tri[:,1]]-x[tri[:,0]];e2=x[tri[:,2]]-x[tri[:,0]];N=np.cross(e1,e2);N/=np.sqrt((N*N).sum(1)+1e-12)[:,None]
            if len(quads):
                q=quads;r.append(W*3*(np.cross(x[q[:,1]]-x[q[:,0]],x[q[:,2]]-x[q[:,0]])*(x[q[:,3]]-x[q[:,0]])).sum(1))
            e=x[eb]-x[ea];e/=np.sqrt((e*e).sum(1)+1e-12)[:,None]
            ni,nj=N[I],N[J];si=-(np.cross(ni,nj)*e).sum(1);co=(ni*nj).sum(1)
            r+= [w*(si-np.sin(tg)),w*(co-np.cos(tg))]
            r.append(5*(x[fv]-X0[fv]).ravel());r.append(wp*(x-prev).ravel())
            return np.concatenate(r)
        # sparse-ish jacobian by grouped differences: vertices are independent if they never share a residual
        out=[];worst=0;cur=X.copy();rng=np.random.RandomState(1);vel=np.zeros_like(cur)
        ts=ts if ts is not None else [(1-math.cos(math.pi*(i+1)/(frames+1)))/2 for i in range(frames)]
        gp=np.radians(np.array(gape if gape is not None else [0]*len(a0),float))*np.sign(a0)
        for t in ts:
            tg=a0+(a1-a0)*t-gp*math.sin(math.pi*t);prev=cur
            x0=cur+vel*.8+(rng.randn(*cur.shape)*.002)
            f=lambda z:vec(z.reshape(-1,3),tg,prev,.03)
            def jac(z):
                h=1e-6;f0=f(z);Jm=np.empty((len(f0),len(z)))
                for c in range(len(z)):
                    z2=z.copy();z2[c]+=h;Jm[:,c]=(f(z2)-f0)/h
                return Jm
            s=least_squares(f,x0.ravel(),jac=jac,method='trf',max_nfev=14,x_scale=1.0)
            new=s.x.reshape(-1,3);vel=new-cur;cur=new
            l=np.linalg.norm(cur[pr[:,0]]-cur[pr[:,1]],axis=1);worst=max(worst,np.abs(l/L0-1).max());out.append(cur.copy())
        return out,worst
    def crease(m,p,q,at,deg,n=None,dir='v'):
        """paper-space hinges (with sign) that a simple fold would create, for use in shape()"""
        import copy
        k=(m.F,list(m.marks),m.steps,list(m.log));m.steps=[dict(lines=[],arrows=[],subs=[])];F=m.F
        m.fold(p,q,at,n,dir);o=[]
        ps=[(f,m.G(f)) for f in m.F];H=m.hinges(m.F)
        P=np.array(p,float);d=np.array(q,float)-P;d/=np.linalg.norm(d)
        for i,j,a,b in H:
            x,y=m.F[i].A@m.pts[a]+m.F[i].b,m.F[i].A@m.pts[b]+m.F[i].b
            if m.F[i].s!=m.F[j].s and abs(cross(d,x-P))<1e-5 and abs(cross(d,y-P))<1e-5:
                o.append((m.pts[a],m.pts[b],deg*(1 if (j>i)==(m.F[i].s>0) else -1)))
        m.F,m.marks,m.steps,m.log=k;return o
    def shape(m,segs,fix,frames=14,w=.6,stand=None,arrows=(),lines=(),kin=None,hset=()):
        """bring the model into 3D: hinge angles in degrees, (p,q,deg) in paper coords, + = valley on the start side"""
        idx={id(f):i for i,f in enumerate(m.F)}
        for f in m.F:f.parent=None
        F0=m.cut(m.F,segs);H=m.hinges(F0);S=m.steps[-1]
        if m.pose is None:
            h0=m.heights(F0);u,ix,X=m.mesh(F0);X=np.c_[X,np.zeros(len(X))]
            od=[idx[id(f.parent or f)] for f in F0]
            a0=[0 if F0[i].s==F0[j].s else (180 if (od[j]>od[i])==(F0[i].s>0) else -180) for i,j,_,_ in H]
        else:
            u=sorted({v for f in F0 for v in f.v});ix={v:i for i,v in enumerate(u)};pos=dict(zip(m.pose['u'],m.pose['X']))
            for f in F0:
                for v in f.v:
                    if v not in pos:
                        P=m.P(f.parent);Q=[pos[w_] for w_ in f.parent.v]
                        M=np.linalg.lstsq(np.array([[*p_,1] for p_ in P]),np.array(Q),rcond=None)[0];pos[v]=np.array([*m.pts[v],1])@M
            X=np.array([pos[v] for v in u]);h0=[m.pose['h'][idx[id(f.parent or f)]] for f in F0]
            a0=[]
            for i,j,a,b in H:
                r=0
                for s in m.pose['set']:
                    if m.onseg(s,a,b):r=s[2]
                a0.append(r)
        a1=list(a0)
        for h,(i,j,a,b) in enumerate(H):
            for s in segs:
                if m.onseg(s,a,b):a1[h]=a0[h]*s[2][1] if isinstance(s[2],tuple) else s[2]
        fx=next(i for i,f in enumerate(F0) if m._inp(f,fix))
        fr,st=m.solve(F0,H,u,ix,X,a0,a1,fx,frames,w,ts=[(i+1)/frames for i in range(frames)]) if kin is None else ([kin(m,F0,(i+1)/frames,u,X) for i in range(frames)],0)
        h1=list(h0)
        for pt,hv in hset:
            for i,f in enumerate(F0):
                if m._inp(f,pt):h1[i]=hv
        N=[]
        for f in F0:
            P=[fr[-1][ix[v]] for v in f.v];c_=sum(np.cross(P[t]-P[0],P[t+1]-P[0]) for t in range(1,len(P)-1));N.append(c_/np.linalg.norm(c_))
        for h,(i,j,a,b) in enumerate(H):
            if a1[h] is None:
                v=F0[i].v;k=v.index(a);x,y=(a,b) if v[(k+1)%len(v)]==b else (b,a)
                e=fr[-1][ix[y]]-fr[-1][ix[x]];e/=np.linalg.norm(e);a1[h]=math.degrees(math.atan2(-(np.cross(N[i],N[j])@e),N[i]@N[j]))
        fr=[X]+fr
        if stand is not None:
            from scipy.spatial.transform import Rotation as R
            c=fr[-1].mean(0);V=R.from_euler('xyz',stand,degrees=True).as_rotvec()
            fr=[(x-c)@R.from_rotvec(V*i/(len(fr)-1)).as_matrix().T+c for i,x in enumerate(fr)]
        d=dict(k='mesh',F=[[ix[v] for v in f.v] for f in F0],s=[f.s for f in F0],s1=[f.s for f in F0],h0=h0,h1=h1,pose=1,p0=int(m.pose is not None),
            V=np.round(X[:,:2],4).tolist(),hg=[[ix[a],ix[b],i,j] for i,j,a,b in H],cm=m.cm(F0),fr=[np.round(x,3).ravel().tolist() for x in fr])
        S['subs'].append(d)
        for f in F0:f.parent=None
        m.F=F0;m.pose=dict(u=u,X=fr[-1],h=h1,set=[(m.pts[a],m.pts[b],a1[h]) for h,(i,j,a,b) in enumerate(H)])
        for a in arrows:S['arrows'].append([*map(float,a[:4]),a[4],0])
        S['lines']+=[[*map(float,l[:4]),l[4]] for l in lines]
        m.log.append(f'{m.id} step {len(m.steps)} shape: faces {len(F0)}, strain {st:.3f}')
        return m
    def out(m):
        for s in m.steps:s.pop('_o1',None)
        return dict(id=m.id,name=m.name,up=m.up,w=m.w,h=m.h,steps=m.steps,**m.meta)
