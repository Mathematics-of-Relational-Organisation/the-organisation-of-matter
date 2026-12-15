"""Word graphs, binding and release, sectors and transport."""
from cmath import exp
from collections import defaultdict
from fractions import Fraction
from itertools import product, combinations
from math import atanh, comb, cos, log, log1p, pi, prod, sin, sqrt, fsum
from pathlib import Path
import re


def close(a, b, tol=2e-11):
    if abs(a-b) > tol * max(1, abs(a), abs(b)):
        raise AssertionError((a, b))


def check(condition):
    if not condition:
        raise AssertionError('matter check failed')


def graphs():
    # Generate edges from vacant and occupied sites, without using R.
    count = 0
    for k in range(2,5):
        for ds in product((1,2,3),repeat=k):
            if sum(ds)>9:
                continue
            groups=[]
            for i,d in enumerate(ds):
                start=1+sum(ds[:i])
                groups.append(range(start,start+d))
            words=list(product((0,1),repeat=1+sum(ds)))
            edges=defaultdict(set)
            for w in words:
                for group in groups:
                    for i,j in combinations(group,2):
                        if w[i]!=w[j]:
                            p=list(w)
                            p[i],p[j]=p[j],p[i]
                            edges[w].add(tuple(p))
                if w[0]:
                    for vacant in product(*[[i for i in g if not w[i]] for g in groups]):
                        p=list(w)
                        p[0]=0
                        for i in vacant:
                            p[i]=1
                        edges[w].add(tuple(p))
                        edges[tuple(p)].add(w)
            seen=set()
            labels=set()
            for w in words:
                if w in seen:
                    continue
                connected={w}
                todo=[w]
                while todo:
                    neighbours=edges[todo.pop()]-connected
                    todo.extend(neighbours)
                    connected.update(neighbours)
                seen.update(connected)
                lab={tuple(y[0]+sum(y[i] for i in g) for g in groups) for y in connected}
                check(len(lab)==1)
                R=lab.pop()
                check(R not in labels)
                labels.add(R)
                size=sum(prod(comb(d,r-a) if r>=a else 0 for r,d in zip(R,ds)) for a in (0,1))
                check(len(connected)==size)
            check(len(labels)==2*prod(d+1 for d in ds)-prod(ds))
            for R in labels:
                if sum(R)>=2:
                    check(any(tuple(v-int(j==i) for j,v in enumerate(R)) in labels
                              for i in range(k)))
            count+=1
    # In the mixed two/three recipient graph, the vacuum and final
    # unit are both isolated. Compute additive weights on an integer grid.
    edges=[('1000','0110'),('1001','0111'),('1000','0111')]
    check(not {'0000','0001'} & {w for pair in edges for w in pair})
    for weights in product(range(-2,3),repeat=4):
        a,b,c,n=weights
        value=lambda word: sum(v*int(x) for x,v in zip(word,weights))
        check(all(value(p)==value(q) for p,q in edges) == (a==b+c and n==0))
    print(f'Volume V, Theorem 5.8 and Volume VII, Theorem 4.4 · all components in {count} complete word graphs and a mixed menu')


def inner(v,w):
    return sum(x.conjugate()*y for x,y in zip(v,w))


def mul(v,c):
    return [x*c for x in v]


def add(*vecs):
    return [sum(row) for row in zip(*vecs)]


def basis(n,i):
    return [int(j==i) for j in range(n)]


def step(ensemble, g, t=None):
    # Recompute on the unread density, then apply the same act to every component.
    check_ensemble=sum(w*inner(v,v) for w,v in ensemble)
    close(check_ensemble,1)
    s=sum(w*inner(v,g(v)) for w,v in ensemble)
    close(s.imag,0)
    for _,v in ensemble:
        for a,b in zip(v,g(g(v))):
            close(a,b)
    gap=log((1+s.real)/(1-s.real))
    angle=pi/2 if t is None else t*gap/2
    return [(w,add(mul(v,cos(angle)),mul(g(v),1j*sin(angle)))) for w,v in ensemble],s.real


def population(ensemble,j):
    return sum(w*abs(v[j])**2 for w,v in ensemble)


def turn(s,B,sign):
    def g(v):
        a,b=inner(s,v),inner(B,v)
        return add(v,mul(s,(sign*a+b)/sqrt(2)-a),mul(B,(a-sign*b)/sqrt(2)-b))
    return g


def selection_and_register():
    # Joint Q,L sectors on the full three-cell register.
    labels = [(b-c, 2*a+b+c) for a, b, c in product((0, 1), repeat=3)]
    s, t = 4, 3
    check({i for i, q in enumerate(labels) if q == (0, 2)} == {s, t})
    words = [basis(8, i) for i in range(8)]

    def edge(v):
        w = v[:]
        w[s] = .5*v[s] + sqrt(.75)*v[t]
        w[t] = sqrt(.75)*v[s] - .5*v[t]
        return w

    for transaction in (lambda v: v, edge):
        cols = [transaction(v) for v in words]
        for i, j in product(range(8), repeat=2):
            if labels[i] != labels[j]:
                close(cols[i][j], 0)
            else:
                # Each full diagonal block is unitary on its sector.
                close(sum(cols[i][k].conjugate()*cols[j][k] for k in range(8)
                          if labels[k] == labels[i]), int(i == j))
    close(inner(words[t], words[s]), 0)
    close(inner(words[t], edge(words[s])), sqrt(.75))

    # The ray (s+i t)/sqrt(2) has mean zero for all four bare tests.
    psi = mul(add(words[s], mul(words[t], 1j)), 1/sqrt(2))
    def sign(mask):
        return lambda v: [(-x if i & mask else x) for i, x in enumerate(v)]

    for g in (sign(4), sign(2), sign(1), edge):
        bare, m = step([(1., psi)], g, 1.)
        close(m, 0)
        close(abs(inner(psi, bare[0][1]))**2, 1)
        # Order amplitudes by register value. Apply the distinction only
        # on the second branch and test the original ray on both branches.
        initial = mul(psi, sqrt(.75)) + mul(psi, .5)
        controlled = lambda v: v[:8] + g(v[8:])
        out, m = step([(1., initial)], controlled, pi/log(7))
        close(m, .75)
        v = out[0][1]
        retained = sum(abs(inner(psi, block))**2 for block in (v[:8], v[8:]))
        close(1-retained, .25)
    print("Chapter 4 · selection inside a unitary block and escape with a binary register")


def binding():
    # The unguarded X is silent. Guarding it permits leakage.
    swap=lambda w:[w[1],w[0]]
    out,s=step([(1,[1,0])],swap,.8)
    close(s,0)
    close(population(out,1),0)
    out,s=step([(1,[sqrt(.75),0,.5,0])],lambda w:[w[0],w[1],w[3],w[2]])
    close(s,.75)
    close(population(out,3),.25)
    s=basis(5,0)
    for j in range(16):
        z=exp(2j*pi*j/16)
        B=mul([0,1,1,1,z],.5)
        ensemble=[(1,s)]
        for a in (1,-1):
            ensemble,bias=step(ensemble,turn(s,B,a))
            close(bias,1/sqrt(2))
        for i in range(1,5):
            close(population(ensemble,i),.25)
        _,v=ensemble[0]
        close(abs(inner(B,v)),1)
        u,w=v[1:3],v[3:]
        det=inner(u,u)*inner(w,w)-abs(inner(u,w))**2
        close(det,abs(z-1)**2/16)
        # Use the Hermitian gap formula at the repeated eigenvalue.
        gap=sqrt(abs(inner(u,u)-inner(w,w))**2+4*abs(inner(u,w))**2)
        close((1+gap)/2,(1+abs(1+z)/2)/2)
        for a in (-1,1):
            ensemble,_=step(ensemble,turn(s,B,a))
        close(population(ensemble,0),1)
    mixed=[(.25,basis(5,i)) for i in range(1,5)]
    for a in (1,-1):
        mixed,b=step(mixed,turn(basis(5,1),s,a))
        close(b,(3+1/sqrt(2))/4)
    close(population(mixed,0),.25)
    print('Construction 5.3 and Proposition 5.4 · 16 outgoing directions, intact return and recorded return')


def fresh():
    # Propagate all emission times and coherent tag strings. A time 0
    # means occupied source. The empty branch acts on the new tag only.
    for guarded in (False, True):
        half_turn = pi/log(3)
        for alpha,t in ((.5,half_turn),(.5,2*half_turn),(.25,1.7),(.65,.8)):
            state={(0,()):1.}
            p=(1-alpha**2)*sin(t*atanh(alpha))**2
            for turn_no in range(1,9):
                before={}
                for (j,tags),u in state.items():
                    for z in (-1,1):
                        before[j,tags+(z,)]=u*sqrt((1+z*alpha)/2)
                g=defaultdict(complex)
                for (j,tags),u in before.items():
                    if j:
                        g[j,tags]+=u*(tags[-1] if guarded else 1)
                    else:
                        g[0,tags]+=u*alpha
                        g[turn_no,tags]+=u*sqrt(1-alpha**2)
                mean=sum((u.conjugate()*g[key]).real for key,u in before.items())
                if guarded:
                    close(mean,alpha)
                angle=t*atanh(mean)
                state={key:cos(angle)*before.get(key,0)+1j*sin(angle)*v for key,v in g.items()}
                prob=[sum(abs(u)**2 for (j,tags),u in state.items() if j==r)
                      for r in range(turn_no+1)]
                close(sum(prob),1)
                if guarded:
                    close(prob[0],(1-p)**turn_no)
                    for r in range(1,turn_no+1):
                        close(prob[r],(1-p)**(r-1)*p)
                elif alpha==.5 and t==half_turn and turn_no==2:
                    close(mean,7/8)
                    close(prob[0],(1-.75*sin(pi*log(15)/(2*log(3)))**2)/4)
                    check(prob[0]>1/16)
                if alpha==.5 and t==2*half_turn:
                    # No positive-weight emission branch to normalise at a full period.
                    close(p,0)
                    close(prob[0],1)
                    close(sum(prob[1:]),0)
    print('Theorem 6.5 · four settings including zero emission, two idle rules, eight contacts')


def carriers():
    """Enumerate the two eight-cell menus of Theorem 7.1 without using the loads for edges."""
    from collections import Counter
    cells="abcnBCxy"
    rules=[("a","bcn"),("bc","xy"),("x","y")]
    rules += [(u.upper(),u+g) for u in "bc" for g in "xy"]
    def label(word):
        a,b,c,n,B,C,x,y=[int(i in word) for i in cells]
        return (b-c+B-C,a+n,2*a+b+c+2*B+2*C+x+y)

    words={frozenset(i for i,v in zip(cells,row) if v)
           for row in product((0,1),repeat=len(cells))}
    check(len(words)==256)
    labels={label(w) for w in words}
    check(len(labels)==97)
    # The vacuum is excluded before testing decompositions into two loads.
    nonzero=labels-{(0,0,0)}
    sums={tuple(a+b for a,b in zip(v,w)) for v,w in product(nonzero,repeat=2)}
    check(nonzero-sums=={label(i) for i in 'bcnx'})
    check(label('x')==label('y'))
    # Independent coefficient enumeration of the additive inventory.
    coeff=Counter({(0,0,0):1})
    for i in cells:
        nxt=coeff.copy()
        for a,m in coeff.items():
            nxt[tuple(v+w for v,w in zip(a,label(i)))]+=m
        coeff=nxt
    check(coeff==Counter(map(label,words)))
    for direct in (False,True):
        edges=defaultdict(set)
        for left,right in rules+([("a","nxy")] if direct else []):
            for p in words:
                if p.issuperset(left) and p.isdisjoint(right):
                    q=(p-set(left))|set(right)
                    edges[p].add(q)
                    edges[q].add(p)
        counts=Counter()
        comps=[]
        unseen=words.copy()
        while unseen:
            w=unseen.pop()
            component={w}
            todo=[w]
            while todo:
                v=todo.pop()
                for u in edges[v]:
                    if u in unseen:
                        component.add(u)
                        unseen.remove(u)
                        todo.append(u)
            check({label(u) for u in component}=={label(w)})
            counts[label(w)]+=1
            comps.append(component)
        separated={(-1,1,3),(1,1,3),(0,1,5),(-2,1,5),(2,1,5),(-1,1,7),(1,1,7)}
        check(counts==Counter(labels)+(Counter() if direct else Counter(separated)))
        check(len(comps)==(97 if direct else 104))
        # The same component of a has different one-step destinations.
        check(any(set(map(frozenset,["a","bcn","nxy"]))==c for c in comps))
        check((frozenset("nxy") in edges[frozenset("a")])==direct)
        check((frozenset("bnxy") in edges[frozenset("ab")])==direct)
        # A diagonal reading commutes with an edge iff its two values agree.
        # The projector onto ab loses this property despite fixed loads.
        ab = frozenset("ab")
        check(label(ab) == label("bnxy") == (1, 1, 3))
        conserved = all((w == ab) == (v == ab) for w in words for v in edges[w])
        check(conserved == (not direct))
        if not direct:
            check(not edges[frozenset("ab")])
    print('Theorem 7.1 · 256 words, 97 distinct load records, 104 and 97 stable sectors')


def core_record():
    # A vacancy plus the four coordinates of a binary core. The second
    # factor is the signed cell. The same two projections test every input.
    fold = mul([0, 0, 1, -1, 0], 1/sqrt(2))
    vacant = basis(5, 0)

    def readings(slot):
        v = [x*b for x in slot for b in (0, 1)]
        occupied = sum(abs(x)**2 for x in v[1::2])
        present = sum(abs(inner(fold, v[b::2]))**2 for b in (0, 1))
        return occupied, present

    for slot, answer in ((fold, 1), (vacant, 0)):
        occupation, presence = readings(slot)
        close(occupation, 1)
        close(presence, answer)
    print("Section 7.2 · equal signed occupation with a folded or vacant core slot")


def doublets():
    # Columns of the two intertwiners on each input basis vector.
    def tensor(a,b):
        return [x*y for x in a for y in b]
    e=mul([0,1,-1,0],1/sqrt(2))
    trials=((1,0),(0,1),(1,-1),(1,1j),(1,-1j),(.7+.2j,-.35j))
    for c,d in trials:
        N=abs(c)**2+abs(d)**2-(c.conjugate()*d).real
        f=[1-abs(c)**2/N,(c.conjugate()*d).real/N,1-abs(d)**2/N]
        close(sum(f),1)
        def T(v):
            return mul(add(mul(tensor(e,v),c),mul(tensor(v,e),d)),1/sqrt(N))
        a,b=T([1,0]),T([0,1])
        close(inner(a,b),0)
        for angle in (0,.1,.89,1.24,pi/2):
            x=[cos(angle),exp(.71j)*sin(angle)]
            y=T(x)
            close(inner(y,y),1)
            for j,mask in enumerate((4,2,1)):
                for v,w in product((0,1),repeat=2):
                    rho=sum(y[i+v*mask]*y[i+w*mask].conjugate()
                            for i in range(8) if i&mask==0)
                    close(rho,f[j]*x[v]*x[w].conjugate()+(1-f[j])*(v==w)/2)
        if d in (1j,-1j):
            close((a[1]*a[4].conjugate()).imag,-d.imag/4)
    print('Proposition 5.5 · all one-site entries at six channel settings, including a reversed reading')


def run():
    selection_and_register()
    graphs()
    binding()
    fresh()
    carriers()
    core_record()
    doublets()


if __name__ == "__main__":
    run()
