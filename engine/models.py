from engine import *
import json,sys,os
OUT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','models.json')   # the file the web page loads
r=2**.5;T=math.tan(math.radians(22.5));T2=math.tan(math.radians(11.25))
B={}
def model(f):B[f.__name__]=f;return f
def rl(p,ang): return p,(p[0]+math.cos(math.radians(ang)),p[1]+math.sin(math.radians(ang)))
def im(l,x): A,b=refl(*l);return A@np.array(x,float)+b

@model
def dog():
    m=Model('dog','Dog',up='white',rot=45,level=1,paper='Square',about='Two ears, one nose: the friendliest first fold there is.')
    m.step('Hold the paper like a diamond, white side up. Fold the top corner down to the bottom corner.');m.fold((-r,0),(r,0),(0,.7))
    m.step('Fold both side corners down at a slant. These are the ears, so choose the angle you like, but keep both sides equal.')
    m.fold((.42*r,0),(.8*r,-.2*r),(1.25,-.05));m.fold((-.42*r,0),(-.8*r,-.2*r),(-1.25,-.05))
    m.step('Fold the bottom tip up, top layer only. That is the nose.');m.fold((-1,-.76*r),(1,-.76*r),(0,-1.25),1)
    m.step('Fold the other bottom tip behind to round off the chin. Draw eyes and a mouth.');m.fold((-1,-.8*r),(1,-.8*r),(0,-1.25),dir='m')
    return m
@model
def cat():
    m=Model('cat','Cat',up='white',rot=45,level=1,paper='Square',about='Almost the same folds as the dog, but the ears point up and you finish on the other side.')
    m.step('Start as a diamond, white side up. Fold the bottom corner up to the top corner.');m.fold((-r,0),(r,0),(0,-.7))
    m.step('Fold the top corner down, both layers together, a little less than a third of the height.');m.fold((-1,.7*r),(1,.7*r),(0,1.2))
    m.step('Fold the left and right corners up so that they stick out past the top edge. These are the ears.')
    q=(.696*r,.304*r);m.fold((.3*r,0),q,(1.3,.03));m.fold((-.3*r,0),(-q[0],q[1]),(-1.3,.03))
    m.step('Turn the paper over. Draw a face and whiskers.');m.turn()
    return m
@model
def cup():
    m=Model('cup','Drinking cup',up='white',rot=45,level=1,paper='Square',about='A cup that really holds water for a few sips, if the paper is clean and strong.')
    P=(.4142136*r,.5857864*r);m.step('Start as a diamond, white side up. Fold the bottom corner up to the top corner.');m.fold((-r,0),(r,0),(0,-.7))
    A=(-.4142136*r,.5857864*r)
    m.step('Fold the left corner across to the right edge. The upper edge of the flap should lie level, parallel to the bottom.');l=(A,(-.171573*r,0));m.fold(*l,(-1.3,.03),ring=True)
    m.step('Fold the right corner across to the left edge in the same way.');m.fold(P,(.171573*r,0),(1.3,.03),ring=True)
    m.step('Fold the front triangle at the top down over the flaps. On your sheet you can slip it into the front pocket.');m.fold((-1,P[1]),(1,P[1]),(0,1.2),1)
    m.step('Fold the other triangle down behind. Squeeze the sides gently to open the cup.');m.fold((-1,P[1]),(1,P[1]),(0,1.2),dir='m')
    return m
@model
def hat():
    w=.70710678;m=Model('hat','Paper hat',w=w,h=1,up='white',level=1,paper='A4 sheet or newspaper page',about='The classic newspaper hat. A full newspaper spread makes one that fits a head.')
    m.step('Lay the sheet upright, inside facing up. Fold the top edge down to the bottom edge.');m.fold((-w,0),(w,0),(.2,.5))
    m.step('Fold in half sideways, crease, and unfold. You only need the centre line.');m.fold((0,-1),(0,0),(.4,-.5),unfold=True)
    m.step('Fold both top corners down to the centre line.');m.fold((0,0),(w,-w),(.6,-.1));m.fold((0,0),(-w,-w),(-.6,-.1))
    m.step('Fold the bottom strip up, top layer only.');m.fold((-w,-w),(w,-w),(.1,-.9),1)
    m.step('Fold the other strip up behind. Pull front and back apart from below to open the hat.');m.fold((-w,-w),(w,-w),(.1,-.9),dir='m')
    return m
@model
def kabuto():
    m=Model('kabuto','Samurai helmet',up='white',rot=45,level=1,paper='Square',about='Kabuto, folded in Japan for Children’s Day on 5 May. From a large sheet of newspaper it can be worn.')
    m.step('Start as a diamond, white side up. Fold the top corner down to the bottom corner.');m.fold((-r,0),(r,0),(0,.7))
    m.step('Fold the left and right corners down to the bottom corner.');m.fold((0,0),(.7071*1,-.7071*1),(1.2,-.05));m.fold((0,0),(-1,-1),(-1.2,-.05))
    m.step('Fold both loose tips up to the top corner.');m.fold((0,-r/2),(1,-r/2),(.08,-1.2),2);m.fold((0,-r/2),(-1,-r/2),(-.08,-1.2),2)
    m.step('Fold the tips outwards so that they stick out past the edge. These are the horns.')
    a=math.radians(67.5);m.fold((0,-r/2),(math.cos(a),-r/2+math.sin(a)),(.05,-.2),2);m.fold((0,-r/2),(-math.cos(a),-r/2+math.sin(a)),(-.05,-.2),2)
    m.step('Take only the top layer at the bottom and fold it up. Leave a narrow strip below the centre fold.');m.fold((-1,-.61*r),(1,-.61*r),(0.03,-1.2),1)
    m.step('Fold that strip up once more. It becomes the brim.');m.fold((-1,-r/2),(1,-r/2),(.03,-.8),2)
    m.step('Fold the remaining layer behind. Open the helmet from below.');m.fold((-1,-r/2),(1,-r/2),(.03,-1.),dir='m')
    return m
@model
def dart():
    w=.70710678;m=Model('dart','Paper dart',w=w,h=1,up='white',level=1,paper='A4 sheet',about='The schoolyard classic: narrow, fast and straight. Sharp creases make the difference.')
    m.step('Lay the sheet upright. Fold it in half lengthwise, crease, and unfold.');m.fold((0,-1),(0,1),(.4,0),unfold=True)
    m.step('Fold both top corners to the centre line.');m.fold((0,1),(w,1-w),(.6,.9));m.fold((0,1),(-w,1-w),(-.6,.9))
    m.step('Fold both slanted edges to the centre line.');m.fold((0,1),(T,0),(.6,.0));m.fold((0,1),(-T,0),(-.6,0))
    m.step('Fold the right half behind, along the centre line.');m.fold((0,-1),(0,1),(.2,0),dir='m')
    m.step('Fold the front wing across so that its slanted edge meets the straight centre edge.')
    c1=m.crease((0,1),(-T2,0),(-.2,.4),90,'half');m.fold((0,1),(-T2,0),(-.2,.4),'half')
    m.step('Fold the other wing behind in the same way.');c2=m.crease((0,1),(-T2,0),(-.2,.4),90,dir='m');m.fold((0,1),(-T2,0),(-.2,.4),dir='m')
    m.step('Open both wings until they are level. Hold it by the body and throw.');m.shape(c1+c2,(-.1,-.6) if 0 else (-.05,-.8),stand=(0,90,0),lines=[(0,1,-T2*1.9,-.9,'v')],arrows=[(.1,-1.05,-.45,-.7,'v')])
    return m
@model
def whale():
    m=Model('whale','Whale',up='white',rot=45,level=2,paper='Square',about='Starts from the kite base and teaches your first inside reverse fold, on the tail.')
    m.step('Start as a diamond, white side up. Fold left corner to right corner’s height: bring bottom to top, crease, and unfold.');m.steps[-1]['text']='Start as a diamond, white side up. Fold the bottom corner to the top corner, crease, and unfold.'
    m.fold((-r,0),(r,0),(0,-.7),unfold=True)
    m.step('Fold the upper-left and lower-left edges to the centre line. This is the kite base.');m.fold((-r,0),(0,r*T),(0,1.1));m.fold((-r,0),(0,-r*T),(0,-1.1))
    m.step('Fold the right corner in until its tip touches the two flaps.');m.fold((1,-1),(1,1),(1.2,0))
    m.step('Fold the lower half behind, along the centre line.');m.fold((-r,0),(r,0),(0,-.3),dir='m')
    m.step('Tail: make an inside reverse fold. Open the layers a little, push the tip up between them, and flatten.');m.reverse(*rl((-.72,0),138),(-1.3,.02),'in')
    m.step('Open the body slightly so the whale can stand. Draw an eye.');m.shape([],(.3,.2),frames=8,stand=(90,0,0))
    return m
@model
def house():
    m=Model('house','House',up='white',level=2,paper='Square',about='The model for learning the squash fold. The roof opens up like a small tent.')
    m.step('White side up. Fold the top edge down to the bottom edge.');m.fold((-1,0),(1,0),(.3,.5))
    m.step('Fold in half sideways, crease, and unfold.');m.fold((0,-1),(0,0),(.5,-.5),unfold=True)
    m.step('Fold both side edges to the centre line.');m.fold((.5,-1),(.5,0),(.8,-.5));m.fold((-.5,-1),(-.5,0),(-.8,-.5))
    for s in(1,-1):
        m.step('Squash fold on the right. Lift the top layer, pull it out to the right, and press the top corner flat into a triangle.' if s>0 else 'Do the same squash fold on the left. Draw a door and windows.')
        m.collapse([((s*.5,0),(s,0),'-'),((s*.5,-1),(s*.5,0),'-'),((s*.5,0),(s,-.5),'V'),((s*.5,0),(s,.5),'V')],(.1*s,-.5),arrows=[(s*.06,-.72,s*.92,-.72,'v')],push=[(s*.5,.2,s*.5,.03)])
    return m
@model
def boat():
    w=.70710678;m=Model('boat','Paper boat',w=w,h=1,up='white',level=2,paper='A4 sheet',about='It begins as the paper hat and ends with a small surprise, when a flat square pops open into a boat.')
    m.step('Lay the sheet upright, white side up. Fold the top edge down to the bottom edge.');m.fold((-w,0),(w,0),(.2,.5))
    m.step('Fold in half sideways, crease, and unfold. You only need the centre line.');m.fold((0,-1),(0,0),(.4,-.5),unfold=True)
    m.step('Fold both top corners down to the centre line.');m.fold((0,0),(w,-w),(.6,-.1));m.fold((0,0),(-w,-w),(-.6,-.1))
    m.step('Fold the bottom strip up, top layer only.');m.fold((-w,-w),(w,-w),(.1,-.9),1)
    m.step('The strip sticks out on both sides. Fold these small corners behind, around the slanted edges.');m.fold((0,0),(w,-w),(.65,-.5),1,'m');m.fold((0,0),(-w,-w),(-.65,-.5),1,'m')
    m.step('Fold the other strip up behind.');m.fold((-w,-w),(w,-w),(.1,-.9),1,'m')
    m.step('Fold its two small corners to the front. You now have a neat triangle: the hat.');m.fold((0,0),(w,-w),(.65,-.5),1);m.fold((0,0),(-w,-w),(-.65,-.5),1)
    m.step('Open the hat from below and pull front and back apart, until the left and right corners meet. Turn it a quarter and flatten it into a square.')
    m.open_flat((.1,-.3),3,arrows=[(w+.2,-w,w+.03,-w,'p'),(-w-.2,-w,-w-.03,-w,'p')])
    m.step('Fold the bottom corner up to the top, front layers only.');m.fold((-1,-.5),(1,-.5),(.1,-.9),'half');flap=[Face(f.v,f.A,f.b) for f in m.F if f.moved]
    m.step('Fold the other bottom corner up behind.');m.fold((-1,-.5),(1,-.5),(.1,-.9),dir='m');flap+=[Face(f.v,f.A,f.b) for f in m.F if f.moved]
    m.step('Open this smaller triangle from below in the same way and flatten it into a square again.');m.open_flat((.1,-.3),'half',arrows=[(.7,-.5,.53,-.5,'p'),(-.7,-.5,-.53,-.5,'p')])
    m.step('Hold the two loose tips at the top and pull them slowly apart. The boat opens by itself. Press the bottom flat so that it stands.');m.pull(flap,arrows=[(.05,-.02,.5,-.02,'v'),(-.05,-.02,-.5,-.02,'v')])
    return m
@model
def swan():
    m=Model('swan','Swan',up='color',rot=45,level=2,paper='Square',about='A long neck made from two inside reverse folds. Starting coloured side up gives a white swan.')
    m.step('Start as a diamond, coloured side up. Fold the bottom corner to the top corner, crease, and unfold.');m.fold((-r,0),(r,0),(0,-.7),unfold=True)
    m.step('Fold the upper-left and lower-left edges to the centre line. This is the kite base.');m.fold((-r,0),(0,r*T),(0,1.1));m.fold((-r,0),(0,-r*T),(0,-1.1))
    m.step('Turn the paper over from side to side.');m.turn()
    m.step('Fold the long edges to the centre line again.');m.fold((r,0),(r-1,T2),(-.4,.6));m.fold((r,0),(r-1,-T2),(-.4,-.6))
    m.step('Fold the lower half behind, along the centre line.');m.fold((-r,0),(r,0),(-.3,-.1),dir='m')
    l=rl((.05,0),50);m.step('Neck: make an inside reverse fold. Open the layers, push the long tip up between them, and flatten.');m.reverse(*l,(1.2,.02),'in')
    t=im(l,(r,0));u=t-np.array([.05,0]);u/=np.linalg.norm(u);c=t-.3*u;a=math.degrees(math.atan2(u[1],u[0]))
    m.step('Head: make a second, small inside reverse fold at the tip of the neck.');m.reverse(*rl(tuple(c),(a-12)/2),tuple(t-.04*u+np.array([.004,0])),'in')
    m.step('Stand the swan up.');m.shape([],(-.6,.2),frames=8,stand=(90,0,0))
    return m
@model
def pinwheel():
    m=Model('pinwheel','Pinwheel',up='white',level=2,paper='Square',about='Uses the windmill base. Pin it to a stick through the centre and blow.')
    m.step('White side up. Fold along both diagonals, crease, and unfold.');m.fold((-1,-1),(1,1),(.5,-.5),unfold=True);m.fold((-1,1),(1,-1),(-.5,-.5),unfold=True)
    m.step('Fold in half sideways, crease, and unfold.');m.fold((0,-1),(0,1),(.5,.1),unfold=True)
    m.step('Fold the left and right edges to the centre line.');m.fold((.5,-1),(.5,1),(.8,.1));m.fold((-.5,-1),(-.5,1),(-.8,.1))
    m.step('Fold the bottom edge up to the top, crease, and unfold.');m.fold((-1,0),(1,0),(.2,-.6),unfold=True)
    m.step('Fold the top and bottom edges to the centre, crease firmly, and unfold.');m.fold((-1,.5),(1,.5),(.2,.8),unfold=True);m.fold((-1,-.5),(1,-.5),(.2,-.8),unfold=True)
    for s in(1,-1):
        m.step(('Take hold of the two loose corners at the centre of the top edge. Pull them out to the sides while the top edge comes down to the centre, then flatten.' if s>0 else 'Do the same at the bottom. You now have the windmill base.'))
        g=[((-.5,.5*s),(.5,.5*s),'V')]
        for x in(1,-1):g+=[((x*.5,s*.5),(x*.5,s),'-'),((x*.5,s*.5),(x,s),'?'),((x*.5,s*.5),(x,0),'?')]
        m.collapse(g,(.1,-.2*s),arrows=[(.05,.95*s,.95,.08*s,'v'),(-.05,.95*s,-.95,.08*s,'v')])
    m.step('Swing the upper-right flap up and the lower-left flap down.');m.fold((0,0),(1,1),(.6,.2),2);m.fold((0,0),(1,1),(-.6,-.2),2)
    return m
@model
def fortune():
    m=Model('fortune','Fortune teller',up='white',level=2,paper='Square',about='Also called a cootie catcher, salt cellar or, in German, Himmel und Hölle. Write numbers and answers on the flaps.')
    m.step('White side up. Fold along both diagonals, crease, and unfold.');m.fold((-1,-1),(1,1),(.5,-.5),unfold=True);m.fold((-1,1),(1,-1),(-.5,-.5),unfold=True)
    m.step('Fold all four corners to the centre.')
    for x,y in((1,1),(-1,1),(-1,-1),(1,-1)):m.fold((x,0),(0,y),(.8*x,.8*y))
    m.step('Turn it over.');m.turn()
    m.step('Fold all four corners to the centre again.')
    for x,y in((1,0),(0,1),(-1,0),(0,-1)):m.fold((x*.5-y*.5,y*.5+x*.5),(x*.5+y*.5,y*.5-x*.5),(.85*x+.02*y,.85*y+.02*x))
    m.step('Fold in half both ways, crease, and unfold.');m.fold((0,-1),(0,1),(.3,.1),unfold=True);m.fold((-1,0),(1,0),(.1,-.3),unfold=True)
    m.step('Slide thumbs and index fingers under the four square flaps behind and push all four corners together.')
    g=[]
    for x in(1,-1):
        for y in(1,-1):
            g+=[((0,0),(.5*x,.5*y),78),((.5*x,.5*y),(x,.5*y),('*',.3)),((.5*x,.5*y),(.5*x,y),('*',.3)),((.5*x,.5*y),(x,y),None)]
    for x,y in((1,0),(0,1),(-1,0),(0,-1)):g+=[((0,0),(x*.5,y*.5),-62),((x*.5,y*.5),(x,y),None)]
    def kin(m,F,t,u,X):      # corners climb at angle a, edge middles at b, with cos a cos b + √2 sin a sin b = 1
        from scipy.optimize import brentq
        a=math.radians(66*t);b=brentq(lambda b:math.cos(a)*math.cos(b)+r*math.sin(a)*math.sin(b)-1,1e-9,a*.9) if t>.03 else a*0.35355*2
        Y=X.copy();quad={}
        for f in F:
            c=np.mean(m.G(f),axis=0)
            for v in f.v:
                if min(abs(m.pts[v]))>.99:quad[v]=np.sign(c)
        mid=lambda x,y:.5*np.array([x*math.cos(b),y*math.cos(b),math.sin(b)])
        cor=lambda q:np.array([q[0]*.5*math.cos(a),q[1]*.5*math.cos(a),.5*r*math.sin(a)])
        for i,v in enumerate(u):
            x,y=X[i][:2]
            if v in quad:
                q=quad[v];p1,p2,p3=mid(q[0],0),mid(0,q[1]),cor(q);n=np.cross(p2-p1,p3-p1);n/=np.linalg.norm(n);Y[i]=2*(p1@n)*n
            elif abs(x)<1e-6 and abs(y)<1e-6:Y[i]=0
            elif abs(x)<1e-6 or abs(y)<1e-6:Y[i]=mid(np.sign(round(x,5)),np.sign(round(y,5)))
            else:Y[i]=cor((np.sign(x),np.sign(y)))
        return Y
    m.shape(g,(.3,.1),kin=kin,frames=24,arrows=[(x*.72,y*.72,x*.4,y*.4,'p') for x in(1,-1) for y in(1,-1)])
    return m
@model
def frog():
    m=Model('frog','Jumping frog',w=.5,h=1,up='white',level=3,paper='Half a square (1:2), stiff paper or an index card',about='Press down on its back and let your finger slip off: the pleat works as a spring.')
    m.step('Cut a square in half and lay one half upright, white side up. In the upper half, crease both diagonals and unfold.');m.fold((-.5,0),(.5,1),(-.2,.6),unfold=True);m.fold((.5,0),(-.5,1),(.2,.6),unfold=True)
    m.step('Fold the top behind, through the crossing point of the diagonals. Crease and unfold.');m.fold((-.5,.5),(.5,.5),(.1,.8),dir='m',unfold=True)
    m.step('Push the sides inwards along the crease you just made. The top edge comes down and everything flattens into a triangle. This is the waterbomb base.')
    m.collapse([((0,.5),(x,y),'V') for x in(.5,-.5) for y in(0,1)]+[((0,.5),(.5,.5),'M'),((0,.5),(-.5,.5),'M')],(0.02,-.5),arrows=[(0,.95,0,.08,'v')],push=[(.72,.5,.54,.5),(-.72,.5,-.54,.5)])
    m.step('Fold the two loose corners of the triangle up to its tip. These are the front legs.');m.fold((0,0),(1,1),(.4,.05),2);m.fold((0,0),(-1,1),(-.4,.05),2)
    m.step('Fold both long sides to the centre.');m.fold((.25,-1),(.25,1),(.4,-.5));m.fold((-.25,-1),(-.25,1),(-.4,-.5))
    m.step('Fold the bottom edge up to where the front legs begin.');m.fold((-1,-.5),(1,-.5),(.1,-.8))
    m.step('Fold the same flap in half, back down to the bottom edge.');m.fold((-1,-.25),(1,-.25),(.1,-.1),2)
    m.step('Let the pleat open a little. Press here and slide your finger off to make it jump.')
    m.shape([((-.5,-.5),(.5,-.5),('*',.72)),((-.5,-.75),(.5,-.75),('*',.72))],(.02,.2),frames=10,arrows=[(.45,-.62,.29,-.5,'p')])
    return m
@model
def masu():
    c,a,e=r/4,r/2,r*.75
    m=Model('masu','Masu box',up='white',rot=45,level=3,paper='Square, a bit stiff',about='Masu are square Japanese measuring boxes. Fold a second one from a slightly larger sheet as a lid.')
    m.step('Start as a diamond, white side up. Fold corner to corner both ways, crease, and unfold.');m.fold((-r,0),(r,0),(0,-.7),unfold=True);m.fold((0,-r),(0,r),(.7,0.1),unfold=True)
    m.step('Fold all four corners to the centre.')
    for x,y in((1,0),(0,1),(-1,0),(0,-1)):m.fold((x*a-y*a,y*a+x*a),(x*a+y*a,y*a-x*a),(1.3*x+.02*y,1.3*y+.02*x))
    m.step('Fold the top and bottom edges to the centre, crease firmly, and unfold.');m.fold((-1,c),(1,c),(.1,.6),unfold=True);m.fold((-1,-c),(1,-c),(.1,-.6),unfold=True)
    m.step('Do the same with the left and right edges.');m.fold((c,-1),(c,1),(.6,.1),unfold=True);m.fold((-c,-1),(-c,1),(-.6,.1),unfold=True)
    m.step('Open out the top and bottom flaps completely.');m.unfold((-1,a),(1,a),(.03,.4),1);m.unfold((-1,-a),(1,-a),(.03,-.4),1)
    m.step('Raise the left and right sides until they stand upright. They are the first two walls.');g=m.crease((c,-1),(c,1),(.6,.1),90)+m.crease((-c,-1),(-c,1),(-.6,.1),90);m.shape(g,(.02,.1),frames=10,lines=[(c,-1.06,c,1.06,'v'),(-c,-1.06,-c,1.06,'v')],arrows=[(a,0,c+.06,0,'v'),(-a,0,-c-.06,0,'v')])
    P=lambda x,y:tuple(m.paper(x,y))
    for s in(1,-1):
        m.step('Third wall: lift the '+('far' if s>0 else 'near')+' side and push the corners inwards along their diagonal creases, so they lie flat against the new wall.' if s>0 else 'Fourth wall: do the same on the near side.')
        g=[(P(-c,s*c),P(c,s*c),90)]
        for x in(1,-1):g+=[(P(x*c,s*c),P(x*a,s*c),90),(P(x*a,s*c),P(x*e,s*c),-90),(P(x*c,s*c),P(x*a,s*a),-178),(P(x*c,s*c),P(x*c,s*a),178),(P(x*c,s*a),P(x*c,s*e),178)]
        tri=lambda ax,ay:[(P(x*ax,s*ay),0) for x in(1,-1)]
        HB=[(P(x*.40,s*.62),-1) for x in(1,-1)];HA=[(P(x*.62,s*.40),2) for x in(1,-1)];HL=[(P(x*(r-.62),s*.40),3) for x in(1,-1)]
        m.shape(g,P(.02,.1),frames=16,hset=HB+HA+HL+[(P(x*.42,s*.8),-1) for x in(1,-1)])
        m.step('Fold the long flap over the wall and down into the box. Its tip lands in the centre of the floor.')
        g=[(P(-c,s*a),P(c,s*a),178),(P(-c,s*e),P(c,s*e),-90)]
        for x in(1,-1):g+=[(P(x*c,s*a),P(x*a,s*a),-178)]
        m.shape(g,P(.02,.1),frames=16,hset=[(P(x*.42,s*.8),4) for x in(1,-1)]+[(P(x*.1,s*.8),-5) for x in(1,-1)]+[(P(x*.05,s*1.2),-3) for x in(1,-1)])
    return m
@model
def crane():
    k=2-r
    m=Model('crane','Crane',up='color',rot=45,level=3,paper='Square, 15 cm or larger',about='Orizuru, the best-known origami model. A thousand of them on strings, senbazuru, stand for a wish.')
    m.step('Start as a diamond, coloured side up. Fold corner to corner both ways, crease, and unfold.');m.fold((-r,0),(r,0),(0,-.7),unfold=True);m.fold((0,-r),(0,r),(.7,.1),unfold=True)
    m.step('Turn the paper over, white side up.');m.turn()
    m.step('Fold edge to edge both ways, crease, and unfold.');m.fold((-1,-1),(1,1),(.5,-.4),unfold=True);m.fold((-1,1),(1,-1),(-.5,-.4),unfold=True)
    m.step('Bring the left, right and top corners down to the bottom corner. The creases do the work. Flatten into a small diamond: the preliminary base.')
    m.collapse([((0,0),(1,0),'M'),((0,0),(-1,0),'M'),((0,0),(0,1),'M'),((0,0),(0,-1),'M'),((0,0),(1,-1),'V'),((0,0),(-1,1),'V')],(-.5,-.4),arrows=[(0,1.35,.0,-1.2,'v'),(1.35,.02,.12,-1.2,'v'),(-1.35,.02,-.12,-1.2,'v')])
    for s in(1,-1):
        if s<0:m.step('Turn it over.');m.turn()
        m.step('The open end points down. Fold the lower edges of the top layer to the centre line, crease, and unfold.' if s>0 else 'Repeat on this side: fold the lower edges of the top layer to the centre line, crease, and unfold.')
        m.fold((0,-r),(.4142,-.4142),(.5,-.65),2,unfold=True);m.fold((0,-r),(-.4142,-.4142),(-.5,-.65),2,unfold=True)
        if s>0:m.step('Fold the top corner down across the ends of those creases. Crease firmly and unfold.');m.fold((-1,-r*T),(1,-r*T),(.03,-.2),unfold=True,ring=False)
        m.step('Petal fold: lift the bottom corner of the top layer all the way up. The sides swing in to the centre. Flatten into a long diamond.' if s>0 else 'Petal fold again: lift the bottom corner up and let the sides swing in. You now have the bird base.')
        K1,K2=(s*k,0),(0,s*k);C=(s,s)
        m.collapse([(K1,C,'?'),(K2,C,'?'),(K1,K2,'V'),(K1,(s,-s),'?'),(K2,(-s,s),'?'),(K1,(s,0),'-'),(K2,(0,s),'-')],(-.2*s,-.15*s),hint=[((.86*s,.33*s),(.53*s,.53*s)),((.33*s,.86*s),(.53*s,.53*s))]+([] if s>0 else [(a_,b_) for a_ in((-.33,-.86),(-.86,-.33)) for b_ in((.2,.2),)]),arrows=[(0,-r,0,.5858,'v')],push=[(.72,-.98,.5,-.8),(-.72,-.98,-.5,-.8)])
    for s in(1,-1):
        if s<0:m.step('Turn it over.');m.turn()
        m.step('The split end points down. Fold the lower edges of the top layer to the centre line.' if s>0 else 'Repeat on this side.')
        m.fold((0,-r),(T2,1-r),(.25,-.6),1);m.fold((0,-r),(-T2,1-r),(-.25,-.6),1)
    l=((0,-.43),(1,-.43-.2867));l2=((0,-.43),(-1,-.43-.24))
    m.step('Neck: inside reverse fold. Open the right leg, push it up between the layers, and flatten.');m.reverse(*l,(.02,-1.2),'in')
    m.step('Tail: do the same with the left leg.');m.reverse(*l2,(-.02,-1.2),'in')
    t=im(l,(0,-r));o=im(l,(0.02,-.8));u=t-o;u/=np.linalg.norm(u);n_=np.array([-u[1],u[0]]);a=math.degrees(math.atan2(u[1],u[0]));q=t-.27*u
    m.step('Head: a small inside reverse fold at the tip of the neck.')
    pt=im(l,(.004,-r+.04));m.reverse(*rl(tuple(q),(a-35)/2),tuple(pt),'in')
    m.step('Fold both wings down and pull them gently apart. Your crane is finished.')
    g=m.crease((-1,-.04),(1,-.04),(.01,.4),66,1)+m.crease((-1,-.04),(1,-.04),(.01,.4),66,1,'m')
    m.shape(g,(-.2,-.15),stand=(90,0,0),lines=[(-.24,-.04,.24,-.04,'v')],arrows=[(.02,.56,.02,-.62,'v'),(-.02,.56,-.02,-.62,'m')])
    return m
def run(n):
    import traceback
    try:
        m=B[n]();return m.out(),m.log
    except Exception as e:return None,[f'XX {n}: '+traceback.format_exc()[-700:]]
if __name__=='__main__':
    from multiprocessing import Pool
    names=sys.argv[1:] or list(B)
    old={}
    if os.path.exists(OUT):old={x['id']:x for x in json.load(open(OUT))}
    with Pool(8) as p:
        for n,(o,l) in zip(names,p.map(run,names,1)):
            print('\n'.join(l))
            if o:old[n]=o
    json.dump([old[n] for n in B if n in old],open(OUT,'w'),separators=(',',':'))
    print(os.path.getsize(OUT)//1000,'KB',[n for n in B if n not in old])
