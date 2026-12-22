"""Exact classification of primitive dual pairs. Python 3.10+, standard library only."""
import argparse
import csv
from fractions import Fraction
from functools import cache
from math import gcd, lcm
from pathlib import Path

@cache
def divisors(n):
    return tuple(d for d in range(1,n+1) if n%d == 0)

@cache
def phi(n):
    return sum(gcd(j,n)==1 for j in range(1,n+1))

@cache
def mult(n):
    return tuple(phi(gcd(c,n//c)) for c in divisors(n))

@cache
def index(n):
    return sum(m*(n//gcd(c*c,n)) for m,c in zip(mult(n),divisors(n)))

def entry(n,c,t):
    return (n//gcd(n,c*c))*gcd(c,t)**2//t

@cache
def matrix(n):
    return tuple(tuple(entry(n,c,t) for t in divisors(n)) for c in divisors(n))

@cache
def odd_supports(m,k):
    """Increasing subsets of the odd divisors, with the projected upper bound."""
    ds=divisors(m)
    cols=tuple(zip(*matrix(m)))
    def visit(start,chosen,bound):
        if chosen and gcd(*chosen)==1 and lcm(*chosen)==m:
            yield chosen
        for j in range(start,len(ds)):
            b=tuple(map(min,bound,cols[j]))
            if 6*sum(a*x for a,x in zip(mult(m),b))>k*index(m):
                yield from visit(j+1,chosen+(ds[j],),b)
    return tuple(visit(0,(),(m,)*len(ds)))

@cache
def patterns(e):
    """A binary interval, with the three cases at distance two separated."""
    out=[]
    for a in range(e+1):
        for b in range(a,e+1):
            for mode in range(3 if b-a==2 else 1):
                cost=[1<<(max(i,e-i)-max(abs(i-a),abs(i-b))) for i in range(e+1)]
                if mode:
                    cost[a+1] *= 2**mode
                out.append((a,b,mode,tuple(cost)))
    return out

@cache
def blocks(n,u):
    m=n//(n&-n)
    e=(n//m).bit_length()-1
    choices=[]
    for a,b,mode,local in patterns(e):
        weight=tuple(h*entry(m,c//(c&-c),u)*local[(c&-c).bit_length()-1]
                     for c,h in zip(divisors(n),mult(n)))
        choices.append((a,b,mode,weight))
    return choices

def shapes(n,k,odd):
    e=(n&-n).bit_length()-1
    def visit(j,shape,bound,lo,hi):
        if j==len(odd):
            if lo==0 and hi==e:
                yield shape,bound
            return
        u=odd[j]
        for a,b,mode,weight in blocks(n,u):
            if j+1==len(odd) and (min(lo,a)!=0 or max(hi,b)!=e):
                continue
            w=tuple(map(min,bound,weight)) if bound else weight
            if 6*sum(w)>k*index(n):
                yield from visit(j+1,shape+((u,a,b,mode),),w,min(lo,a),max(hi,b))
    yield from visit(0,(),None,e,0)

def levels():
    for n in divisors(25200):
        m=n//(n&-n)
        powers=[gcd(n,x) for x in (16,9,25,7)]
        for k in range(1,6):
            if k*index(n)%6:
                continue
            if all(6*sum(mult(x))>k*index(x) for x in powers if x not in (1,4)):
                yield n,k,m


def primitive(v):
    d=gcd(*v)
    if not d:
        return v
    if next(x for x in v if x)<0:
        d=-d
    return tuple(x//d for x in v)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def restrict(basis,row):
    """Intersect the column span with the kernel of a linear form over Q."""
    values=[dot(col,row) for col in basis]
    if not any(values):
        return basis
    j=next(i for i,x in enumerate(values) if x)
    v=basis[j]
    a=values[j]
    return [col if not b else primitive(tuple(a*x-b*y for x,y in zip(col,v)))
            for i,(b,col) in enumerate(zip(values,basis)) if i!=j]

def space(n,k,shape):
    active=[]
    for u,a,b,mode in shape:
        active.extend(u<<j for j in range(a,b+1))
    d=len(active)
    unit=[tuple(int(i==j) for j in range(d)) for i in range(d)]
    basis=unit[:]
    guards=[]
    for u,a,b,mode in shape:
        left=unit[active.index(u<<a)]
        right=unit[active.index(u<<b)]
        guards.append(left)
        if a!=b:
            guards.append(right)
        if b-a==2:
            diff=tuple(x-y for x,y in zip(left,right))
            mid=unit[active.index(u<<(a+1))]
            center=tuple(3*x+y for x,y in zip(left,mid))
            if mode==0:
                guards.append(diff)
            else:
                basis=restrict(basis,diff)
                if mode==1:
                    guards.append(center)
                else:
                    basis=restrict(basis,center)
    if k==1:
        basis=restrict(basis,(1,)*d)
    else:
        guards.append((1,)*d)
    cols=[divisors(n).index(x) for x in active]
    rows=[tuple(row[i] for i in cols) for row in matrix(n)]
    return basis,guards,rows,cols

def lines(n,k,shape,weights):
    """Branch on zero vs nonzero orders, in decreasing order of contribution."""
    basis,guards,rows,cols=space(n,k,shape)
    target=k*index(n)//6
    cases=sorted(zip(weights,rows),key=lambda t:-t[0])
    def visit(basis,j,budget,forbidden):
        if not basis or budget<0:
            return
        if len(basis)==1:
            x=basis[0]
            if all(dot(x,r) for r in forbidden) and sum(
                    w for w,row in cases[j:] if dot(x,row))==budget:
                full=[0]*len(rows)
                for c,v in zip(cols,x):
                    full[c]=v
                yield primitive(tuple(full))
            return
        if j==len(cases):
            if budget==0 and all(any(dot(v,r) for v in basis) for r in forbidden):
                raise ArithmeticError("Unexpected positive-dimensional family")
            return
        w,row=cases[j]
        smaller=restrict(basis,row)
        if smaller is basis:
            yield from visit(basis,j+1,budget,forbidden)
            return
        if all(any(dot(v,r) for v in smaller) for r in forbidden):
            yield from visit(smaller,j+1,budget,forbidden)
        if w<=budget:
            yield from visit(basis,j+1,budget-w,forbidden+[row])
    yield from visit(basis,0,sum(weights)-target,guards)

def solve(mat,rhs):
    """Gauss-Jordan elimination over the rationals."""
    a=[list(map(Fraction,row)) + [Fraction(x)] for row,x in zip(mat,rhs)]
    for i in range(len(a)):
        j=next(j for j in range(i,len(a)) if a[j][i])
        a[i],a[j]=a[j],a[i]
        a[i]=[x/a[i][i] for x in a[i]]
        for j in range(len(a)):
            if i!=j and a[j][i]:
                a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [row[-1] for row in a]

def identity(n,k,line,weights):
    if k==1:
        r=line
    else:
        if (2-2*k)%sum(line):
            raise ArithmeticError(f"Nonintegral normalization for N={n}, k={k}, line={line}")
        r=tuple(x*((2-2*k)//sum(line)) for x in line)
    jumps=[0 if dot(row,r) else w//h
           for w,h,row in zip(weights,mult(n),matrix(n))]
    if 6*dot(jumps,mult(n))!=k*index(n):
        raise ArithmeticError("Incorrect budget")
    v=solve(matrix(n),[24*x for x in jumps])
    if any(x.denominator!=1 for x in v):
        raise ArithmeticError(f"Nonintegral candidate b for N={n}, k={k}, line={line}")
    s=tuple(x+int(y) for x,y in zip(r,v))
    rho=Fraction(dot(divisors(n),r),24)
    d,x=next((d,x) for d,x in zip(divisors(n),r) if x)
    C=rho**k if rho else -x*d**k
    return r,s,C

def run(n,k,m):
    supports=odd_supports(m,k)
    count=hits=largest=0
    answers=[]
    for odd in supports:
        for shape,w in shapes(n,k,odd):
            count+=1
            largest=max(largest,sum(b-a+1-mode for _,a,b,mode in shape))
            for line in lines(n,k,shape,w):
                hits+=1
                answers.append(identity(n,k,line,w))
    if len(set(answers))!=len(answers):
        raise ArithmeticError("Duplicate solution")
    return [n,k,len(supports),count,largest,hits,len(answers)],sorted(answers)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path("results"))
    parser.add_argument("--min-level",type=int,default=1)
    parser.add_argument("--max-level",type=int,default=25200)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    with (args.out/"counts.csv").open("w",newline="",encoding="utf-8") as a, \
         (args.out/"solutions.csv").open("w",newline="",encoding="utf-8") as b:
        stats=csv.writer(a)
        sol=csv.writer(b)
        stats.writerow(["N","k","odd_supports","patterns","max_dimension","lines","solutions"])
        sol.writerow(["N","k","r","s","C"])
        for n,k,m in levels():
            if args.min_level<=n<=args.max_level:
                row,answers=run(n,k,m)
                stats.writerow(row)
                print(*row,flush=True)
                for r,s,C in answers:
                    sol.writerow([n,k," ".join(map(str,r))," ".join(map(str,s)),str(C)])
                a.flush()
                b.flush()

if __name__=="__main__":
    main()
