"""Mixed precision Newton refinement of a few real generalized eigenpairs.

All residuals, vector updates and final norms use 50-digit Decimal arithmetic
on the exact binary64 entries of the original sparse matrices. Binary64 sparse
LU is only a correction preconditioner. No entries are symmetrized or changed.
Final high precision vectors must be retained; their binary64 copies can lose
the achieved residual for very ill-conditioned plate stiffness operators.
"""
from decimal import Decimal, localcontext
import numpy as np
from scipy.sparse import bmat, csc_matrix
from scipy.sparse.linalg import splu

D=Decimal.from_float

class DecimalMatrix:
    def __init__(self,A):
        A=A.tocsr()
        self.n=A.shape[0]
        self.rows=[[(int(j),D(float(x))) for j,x in zip(A.indices[A.indptr[i]:A.indptr[i+1]],A.data[A.indptr[i]:A.indptr[i+1]])] for i in range(self.n)]
    def dot(self,x): return [sum((a*x[j] for j,a in row),Decimal(0)) for row in self.rows]

def dot(x,y): return sum((a*b for a,b in zip(x,y)),Decimal(0))
def norm(x): return dot(x,x).sqrt()

def refine(A,B,values,vectors,normalizer,iterations=6):
    with localcontext() as ctx:
        ctx.prec=50
        da,db,dn=DecimalMatrix(A),DecimalMatrix(B),DecimalMatrix(normalizer)
        finals, dvectors, audits=[],[],[]
        for value,vector in zip(values,vectors.T):
            lam=D(float(value));v=[D(float(x)) for x in vector]
            history=[]
            for step in range(iterations+1):
                av,bv=da.dot(v),db.dot(v)
                lv=[lam*x for x in bv]
                residual=[a-b for a,b in zip(av,lv)]
                residual_norm=norm(residual)/(norm(av)+norm(lv))
                history.append(float(residual_norm))
                if residual_norm<Decimal('1e-24') or step==iterations: break
                vf=np.array([float(x) for x in v]);bf=np.array([float(x) for x in bv])
                # Border removes the nearly singular eigenvector direction.
                row=bf/np.linalg.norm(bf)
                border=bmat([[A-float(lam)*B,csc_matrix(-bf[:,None])],
                             [csc_matrix(row[None,:]),csc_matrix((1,1))]],format='csc')
                lu=splu(border)
                correction=lu.solve(np.r_[-np.array([float(x) for x in residual]),0.])
                v=[x+D(float(dx)) for x,dx in zip(v,correction[:-1])]
                lam+=D(float(correction[-1]))
            scale=dot(v,dn.dot(v)).sqrt()
            v=[x/scale for x in v]
            av,bv=da.dot(v),db.dot(v)
            rr=norm([a-lam*b for a,b in zip(av,bv)])/(norm(av)+abs(lam)*norm(bv))
            finals.append(lam);dvectors.append(v)
            audits.append({'residual_history':history,'final_relative_residual':float(rr),'iterations':len(history)-1})
        gram=[[dot(x,dn.dot(y)) for y in dvectors] for x in dvectors]
        orth=max(abs(v-(1 if i==j else 0)) for i,row in enumerate(gram) for j,v in enumerate(row))
        return np.array([float(x) for x in finals]),np.array([[float(x) for x in v] for v in dvectors]).T,{
            'arithmetic':'Python Decimal50; exact binary64 exported entries; binary64 sparse LU correction preconditioner',
            'eigenvalues_decimal':[str(x) for x in finals],
            'eigenvectors_decimal_columns':[[str(x) for x in v] for v in dvectors],
            'eigenpair_audits':audits,'normalizer_orthogonality_max_error':float(orth)}
