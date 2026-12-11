#!/usr/bin/env python3
"""Standalone exact order-16 witness for the main theorem at eps=3/500.
Uses only Python's standard library and shares no code with verify.py.
Run python3 witness_N16.py to rebuild and verify the matrix and write N16_exact_witness.json.
"""
from fractions import Fraction as F
from math import lcm
from itertools import product
import json
from pathlib import Path

def hamilton(a,b):
    w,x,y,z=a; p,q,r,s=b
    return (w*p-x*q-y*r-z*s,w*q+x*p+y*s-z*r,
            w*r-x*s+y*p+z*q,w*s+x*r-y*q+z*p)

def seed(t):
    def c(z,s): return (1+s*2*z-z*z)/(2*(1+z*z))
    a=(c(t/2,1),c(t/2,-1),c(3*t/2,1),c(3*t/2,-1))
    b=(c(7*t/4,1),c(9*t/4,1),c(9*t/4,-1),c(7*t/4,-1))
    assert sum(x*x for x in a)==sum(x*x for x in b)==1
    cols=[hamilton(hamilton(a,tuple(F(i==j) for i in range(4))),b) for j in range(4)]
    A=list(map(list,zip(*cols)))
    assert all(sum(A[i][h]*A[j][h] for h in range(4))==int(i==j) for i,j in product(range(4),repeat=2))
    for s,u in ((2,2),(3,3)):
        assert sum(A[i][j]**2*(-1)**((s&i).bit_count()+(u&j).bit_count()) for i,j in product(range(4),repeat=2))==0
    return A

def xor_map(columns,i):
    y=0
    for h,c in enumerate(columns):
        if (i>>h)&1: y^=c
    return y

N=16; eps=F(3,500)
t=eps/(16*(1-F(1,N*N))+F(12,5)*eps)
u=t/(16*(1+17*t))
A=seed(t); B=seed(u)
P=[14,11,13,10]; perm=[xor_map(P,i) for i in range(N)]
assert sorted(perm)==list(range(N))
# First factor indexes the least-significant base-4 digit, as in the new proof.
Q=[[A[p%4][j%4]*B[p//4][j//4] for j in range(N)] for p in perm]
D=lcm(*(a.denominator for row in Q for a in row))
M=[[int(a*D) for a in row] for row in Q]
assert all(sum(M[i][h]*M[j][h] for h in range(N))==D*D*int(i==j) for i,j in product(range(N),repeat=2))
sums=[sum(M[i][i^c]**2 for i in range(N)) for c in range(N)]
assert all(s==D*D for s in sums)
energies=sorted((F(M[i][j]**2,D*D),i,j) for i,j in product(range(N),repeat=2))
assert len(set(v for v,i,j in energies))==N*N
assert all((1-eps)/N < v < (1+eps)/N for v,i,j in energies)
gap,lo,hi=min((b[0]-a[0],a,b) for a,b in zip(energies,energies[1:]))
packing=2*eps/(N*(N*N-1)); target=(1-eps)/(1+F(13,10)*eps)
ratio=gap/packing
assert ratio>target
maxdev=max(abs(N*v-1) for v,i,j in energies)
actual_span_ratio=gap*(N*N-1)/(energies[-1][0]-energies[0][0])
record=dict(version='order-16 witness; x_(j+1)=x_j/(16(1+17x_j)); eps=3/500',N=N,epsilon=str(eps),x1=str(t),x2=str(u),indexing='zero-based, least-significant base-4 digit first',frequency_map_columns=[6,11,5,15],row_map_columns=P,row_permutation=perm,denominator=str(D),integer_matrix=[[str(x) for x in row] for row in M],gram_scalar=str(D*D),xor_sums=[str(s) for s in sums],distinct_squares=N*N,minimum_gap=str(gap),minimizing_cells=[dict(row=i,column=j,Q_squared=str(v)) for v,i,j in (lo,hi)],packing_upper_bound=str(packing),ratio=str(ratio),target=str(target),ratio_minus_target=str(ratio-target),actual_span_ratio=str(actual_span_ratio),max_relative_energy_deviation=str(maxdev))
Path(__file__).with_name('N16_exact_witness.json').write_text(json.dumps(record,indent=2)+'\n')
print('x1 =',t,'x2 =',u)
print('Row permutation:',perm)
print('Exact Gram identity, 256 distinct squares, all 16 XOR sums, prescribed window: PASS')
print('Minimizing cells:',lo[1:],hi[1:])
print('Prescribed-window ratio: %.12f'%ratio)
print('Required ratio: %.12f'%target)
print('Actual-span ratio: %.12f'%actual_span_ratio)
print('Maximum relative energy deviation: %.12f'%maxdev)
print('Strict rational comparison: PASS')
