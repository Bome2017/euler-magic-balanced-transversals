"""Independent exact check of the binary reindexing construction.
Python 3.9+, standard library only. Least-significant bit first.
"""
from itertools import product
from fractions import Fraction as F
from math import lcm

MAPS={2:[6,11,5,15],3:[37,58,27,6,38,10]}
ZEROS={(2,2),(3,3)}

def mv(cols,v):
 out=0
 for i,c in enumerate(cols):
  if v>>i&1:out^=c
 return out

def transpose(cols):
 n=len(cols)
 return [sum(((cols[j]>>i)&1)<<j for j in range(n)) for i in range(n)]

def rank(cols):
 piv={}
 for c in cols:
  while c:
   i=c.bit_length()-1
   if i in piv:c^=piv[i]
   else:piv[i]=c;break
 return len(piv)

def failures(cols,zeros=ZEROS):
 k=len(cols)//2
 bad=[]
 for v in range(1,1<<(2*k)):
  w=mv(cols,v)
  if all(((v>>(2*j)&3)!=0)==((w>>(2*j)&3)!=0) and (v>>(2*j)&3,w>>(2*j)&3)not in zeros for j in range(k)):
   bad.append(v)
 return bad

def dot(a,b):return (a&b).bit_count()%2

def character_basis_check(cols):
 """Evaluate every tensor character basis on every translation transversal."""
 k=len(cols)//2;N=4**k;R=transpose(cols)
 allowed=[(0,0)]+[(s,t)for s in range(1,4)for t in range(1,4)if(s,t)not in ZEROS]
 assert len(allowed)==8
 for pairs in product(allowed,repeat=k):
  values=[sum(dot(pairs[j][0],mv(R,v)>>(2*j)&3)+dot(pairs[j][1],v>>(2*j)&3)for j in range(k))%2 for v in range(N)]
  base=sum((-1)**p for p in values)
  target=N if all(p==(0,0)for p in pairs)else 0
  for shift in range(N):
   sign=(-1)**sum(dot(pairs[j][1],shift>>(2*j)&3)for j in range(k))
   assert sign*base==target
 print(f'k={k}: all {8**k} tensor Fourier basis elements, all {N} translations: PASS')

def left(a):
 a,b,c,d=a
 return [[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]]

def right(b):
 e,f,g,h=b
 return [[e,-f,-g,-h],[f,e,h,-g],[g,-h,e,f],[h,g,-f,e]]

def seed(t):
 def cp(z,sign):return (1+sign*2*z-z*z)/(2*(1+z*z))
 a=[cp(t/2,1),cp(t/2,-1),cp(3*t/2,1),cp(3*t/2,-1)]
 b=[cp(7*t/4,1),cp(9*t/4,1),cp(9*t/4,-1),cp(7*t/4,-1)]
 assert sum(x*x for x in a)==sum(x*x for x in b)==1
 L,R=left(a),right(b)
 M=[[sum(L[i][z]*R[z][j]for z in range(4))for j in range(4)]for i in range(4)]
 d=lcm(*(x.denominator for row in M for x in row));M=[[int(d*x)for x in row]for row in M]
 for i,j in product(range(4),repeat=2):assert sum(M[i][z]*M[j][z]for z in range(4))==(d*d if i==j else 0)
 for p,q in ZEROS:assert sum(M[i][j]**2*(-1)**(dot(p,i)+dot(q,j))for i,j in product(range(4),repeat=2))==0
 return M,d

def actual_seed_check(cols):
 k=len(cols)//2;N=4**k;R=transpose(cols);t=F(1,10000);factors=[];scale=1;products=[1]
 for _ in range(k):
  m,d=seed(t);factors.append(m);scale*=d
  products=[z*x*x for z in products for row in m for x in row]
  t=t/(16*(1+500*t))
 assert len(set(products))==N*N
 def entry(i,j):
  v=mv(R,i);out=1
  for z in range(k):out*=factors[z][v>>(2*z)&3][j>>(2*z)&3]
  return out
 assert all(sum(entry(i,i^c)**2 for i in range(N))==scale*scale for c in range(N))
 assert len({mv(R,i)for i in range(N)})==N
 print(f'k={k}: rational unit seeds, {N*N} distinct products, all {N} exact balanced transversals: PASS')
 print('L frequency columns =',cols,'R row columns =',R)

if __name__=='__main__':
 for k,cols in MAPS.items():
  assert rank(cols)==2*k and not failures(cols)
  character_basis_check(cols);actual_seed_check(cols)
 print('Direct sums of these two maps certify every exponent k >= 2 by the written block argument.')
