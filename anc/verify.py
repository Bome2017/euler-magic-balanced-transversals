#!/usr/bin/env python3
"""Exact certificate for rational near-flat full-partition Euler transforms.
Python 3.10+ and SymPy. No network or paid API. Default orders 16,64,256.
Unbounded-order claims use the accompanying written proof.
"""
from fractions import Fraction as F
from itertools import product
from math import lcm
import argparse
import json
import sympy as s

MAPS={2:[6,11,5,15],3:[37,58,27,6,38,10]}
ZERO={(2,2),(3,3)}

def left(a):
 a,b,c,d=a
 return [[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]]

def right(a):
 a,b,c,d=a
 return [[a,-b,-c,-d],[b,a,d,-c],[c,-d,a,b],[d,c,-b,a]]

def mul(A,B):
 return [[sum(A[i][z]*B[z][j] for z in range(4)) for j in range(4)] for i in range(4)]

def seed(t):
 def c(z,sign):return (1+sign*2*z-z*z)/(2*(1+z*z))
 a=[c(t/2,1),c(t/2,-1),c(3*t/2,1),c(3*t/2,-1)]
 b=[c(7*t/4,1),c(9*t/4,1),c(9*t/4,-1),c(7*t/4,-1)]
 return mul(left(a),right(b))

def polynomials(x):
 den=lambda m:16+m*m*x*x
 num=lambda m,sign:16+sign*8*m*x-m*m*x*x
 a=[num(2,1)*den(6),num(2,-1)*den(6),num(6,1)*den(2),num(6,-1)*den(2)]
 b=[num(7,1)*den(9),num(9,1)*den(7),num(9,-1)*den(7),num(7,-1)*den(9)]
 M=mul(left(a),right(b));h=4*den(2)*den(6)*den(7)*den(9)
 return M,h

def certify_seed():
 x=s.symbols('x');X=s.Poly(x,x,domain=s.QQ);M,h=polynomials(X);one=s.Poly(1,x,domain=s.QQ);zero=s.Poly(0,x,domain=s.QQ)
 for i,j in product(range(4),repeat=2):
  assert sum(M[i][z]*M[j][z] for z in range(4))==(h*h if i==j else zero)
 W=[[(-1)**((i&j).bit_count()) for j in range(4)]for i in range(4)]
 zeros=[]
 for a,b in product(range(1,4),repeat=2):
  f=sum(W[a][i]*M[i][j]**2*W[j][b] for i,j in product(range(4),repeat=2))
  if f.is_zero:zeros.append((a,b))
 assert set(zeros)==ZERO
 assert all(abs(p.nth(0)/h.nth(0))==s.Rational(1,2)for row in M for p in row)
 H=h.mul_ground(1/h.nth(0));f=sorted([p.mul_ground(1/p.nth(0))for row in M for p in row],key=lambda p:p.nth(1))
 assert [2*p.nth(1)for p in f]==list(range(-15,16,2))
 delta=s.Rational(1,1000)
 def tail(p,j):return sum(abs(p.nth(i))*delta**(i-j)for i in range(j,p.degree()+1))
 def lower2(p):
  assert p.nth(0)==p.nth(1)==0
  return p.nth(2)-delta*tail(p,3)
 assert max(tail(p,1)for p in f)<8
 L=2*X-33*X**2;S=30*X+3*X**2
 gapmargin=min(lower2(4*(g-f0)-L*(g+f0))for f0,g in zip(f,f[1:]))
 spanmargin=lower2(S*f[0]*f[-1]-(f[-1]**2-f[0]**2))
 assert gapmargin>1 and spanmargin>1
 err=[]
 for p in [f[0],f[-1]]:
  E=p*p-H*H-2*p.nth(1)*X*H*H
  assert E.nth(0)==E.nth(1)==0
  err.append(tail(E,2))
 assert max(err)<21
 D=s.Rational(272,15);b=s.Rational(12,5);c=s.Rational(7,5)
 assert 34/(1+17*delta)>33
 assert D>s.Rational(33,2)*(1+D*delta)
 assert b==c+1
 assert (D+b)/s.Rational(255,16)<s.Rational(13,10)
 assert s.Rational(3,200)/(s.Rational(255,16)+b*s.Rational(3,200))<delta
 print('Seed polynomial Gram, two Walsh zeros, flat point, all odd slopes -15..15: PASS')
 print('Interval 0<x<=1/1000; exact coefficient margins (rounded): gap %.9f, span %.9f; energy remainder %.9f'%(gapmargin,spanmargin,max(err)))
 print('Uniform constants, recurrence17, calibrated tolerance<=0.015: PASS')


def mv(cols,v):
 r=0
 for i,c in enumerate(cols):
  if v>>i&1:r^=c
 return r

def transpose(cols):
 n=len(cols)
 return [sum(((cols[j]>>i)&1)<<j for j in range(n))for i in range(n)]

def macro_sizes(k):
 assert k>=2
 return ([3] if k%2 else [])+[2]*((k-3)//2 if k%2 else k//2)

def frequency_map(k):
 out=[];shift=0
 for size in macro_sizes(k):
  out.extend(c<<shift for c in MAPS[size]);shift+=2*size
 return out

def row_permutation(k):
 R=transpose(frequency_map(k))
 return [mv(R,i)for i in range(4**k)]

def certify_maps():
 for k,L in MAPS.items():
  N=4**k
  assert len({mv(L,i)for i in range(N)})==N
  for v in range(1,N):
   w=mv(L,v)
   assert any(((v>>(2*j)&3)==0)!=((w>>(2*j)&3)==0) or (v>>(2*j)&3,w>>(2*j)&3)in ZERO for j in range(k))
  R=transpose(L)
  allowed=[(0,0)]+[(a,b)for a,b in product(range(1,4),repeat=2)if(a,b)not in ZERO]
  for pairs in product(allowed,repeat=k):
   a=sum(p[0]<<(2*j)for j,p in enumerate(pairs));b=sum(p[1]<<(2*j)for j,p in enumerate(pairs))
   total=sum((-1)**(((a&mv(R,i)).bit_count()+(b&i).bit_count())%2)for i in range(N))
   assert total==(N if a==b==0 else 0)
  print('Binary map k=%d: rank %d, all %d nonzero characters killed; all %d tensor character basis tests: PASS'%(k,2*k,N-1,8**k))


def integer_seed(t):
 Q=seed(t);d=lcm(*(v.denominator for row in Q for v in row));M=[[int(d*v)for v in row]for row in Q]
 for i,j in product(range(4),repeat=2):assert sum(M[i][z]*M[j][z]for z in range(4))==(d*d if i==j else 0)
 return M,d

def factors(k,eps):
 N=4**k;t=eps/(16*(1-F(1,N*N))+F(12,5)*eps);out=[]
 for _ in range(k):
  out.append(integer_seed(t));t=t/(16*(1+17*t))
 return out

def apply_tensor(fs,vector,transposed=False):
 out=list(vector);N=len(out)
 for j,(M,_) in enumerate(fs):
  stride=4**j
  for base in range(0,N,4*stride):
   for off in range(stride):
    inds=[base+off+i*stride for i in range(4)];v=[out[i]for i in inds]
    y=[sum(M[z][i]*v[z] if transposed else M[i][z]*v[z]for z in range(4))for i in range(4)]
    for i,a in zip(inds,y):out[i]=a
 return out

def check_numeric(k,eps):
 N=4**k;fs=factors(k,eps);nums=[1];scale=1
 for M,d in fs:
  nums=[z*a*a for z in nums for row in M for a in row];scale*=d
 nums.sort();gap=min(b-a for a,b in zip(nums,nums[1:]));den=scale*scale
 assert gap>0 and len(nums)==N*N
 dev=max(1-F(N*nums[0],den),F(N*nums[-1],den)-1)
 ratio=F(gap*N*(N*N-1),den)/(2*eps)
 assert dev<eps and ratio>(1-eps)/(1+F(13,10)*eps)
 perm=row_permutation(k);assert sorted(perm)==list(range(N))
 def entry(i,j):
  i=perm[i];v=1
  for M,_ in fs:
   v*=M[i%4][j%4];i//=4;j//=4
  return v
 for c in range(N):assert sum(entry(i,i^c)**2 for i in range(N))==den
 v=[i%7-3 for i in range(N)]
 a=apply_tensor(fs,v);y=[a[i]for i in perm]
 assert sum(x*x for x in y)==den*sum(x*x for x in v)
 back=[0]*N
 for i,z in enumerate(perm):back[z]=y[i]
 assert apply_tensor(fs,back,True)==[den*x for x in v]
 if k==2:
  assert y==[sum(entry(i,j)*v[j]for j in range(N))for i in range(N)]
  assert all(sum(entry(i,z)*entry(j,z)for z in range(N))==(den if i==j else 0)for i in range(N)for j in range(N))
 # One prefix-dependent macro shift permutation as an explicit nonconstant example.
 sizes=macro_sizes(k);dims=[4**j for j in sizes]
 columns=[]
 for i in range(N):
  rem=i;prefix=0;stride=1;col=0
  for d in dims:
   digit=rem%d;rem//=d;shift=(prefix*7+3)%d
   col+=(digit^shift)*stride;prefix+=digit*stride;stride*=d
  columns.append(col)
 assert sorted(columns)==list(range(N)) and sum(entry(i,j)**2 for i,j in enumerate(columns))==den
 print('N=%4d: %8d distinct squares; all %4d balanced disjoint transversals; max deviation=%.9f; gap/packing=%.9f; fast norm+inverse PASS'%(N,N*N,N,dev,ratio))
 return dict(order=N,distinct_squares=N*N,balanced_disjoint=N,epsilon=str(eps),max_deviation=str(dev),gap_over_packing=str(ratio))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--max-k',type=int,default=4,choices=range(2,6));ap.add_argument('--json',default=None);args=ap.parse_args()
 certify_seed();certify_maps()
 results=[check_numeric(k,F(3,500))for k in range(2,args.max_k+1)]
 if args.json:
  with open(args.json,'w')as f:json.dump(results,f,indent=2)
 print('All exact checks passed. Infinite-order assertions follow from the written seed, Fourier and telescoping arguments.')
