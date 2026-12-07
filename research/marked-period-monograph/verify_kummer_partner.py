#!/usr/bin/env python3
"""Exact wedge, subgroup, polarization, and automorphism computations for the Kummer partner."""
import itertools
import json

from sympy import Matrix, Rational, Symbol, diag, eye, factor, kronecker_product
from sympy import symbols, zeros
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    pairs = list(itertools.combinations(range(4),2))
    def wedge(left,right):
        return Matrix([left[i]*right[j]-left[j]*right[i] for i,j in pairs])
    gram = zeros(6)
    for index,first in enumerate(pairs):
        for other,second in enumerate(pairs):
            p=first+second
            if len(set(p))==4:
                inversions=sum(p[i]>p[j] for i,j in itertools.combinations(range(4),2))
                gram[index,other]=(-1)**inversions
    T = Matrix([[1,0,0],[0,1,0],[0,0,1],[0,0,-2],[0,-2,0],[1,0,0]])
    N = Matrix([[1,0,0],[0,1,0],[0,0,1],[0,0,2],[0,2,0],[-1,0,0]])
    assert T.T*gram*T == diag(2,4,-4)
    assert N.T*gram*N == diag(-2,-4,4)
    assert N.T*gram*T == zeros(3)
    tau = Symbol("tau",nonzero=True)
    tp = -2/tau
    omega=wedge(Matrix([1,2,tau,tau]),Matrix([1,-2,-tp,tp]))
    coefficients=T.gauss_jordan_solve(omega)[0]
    x,y,z=coefficients
    assert x==-4 and (2*(y+z)/x-tau).simplify()==0 and (2*(y-z)/x-tp).simplify()==0

    # Columns of the marked homology lattice after scaling the second coordinate
    # by tau, in the order (constant1, tau1, constant2, tau2).
    L=Matrix([[1,2,0,0],[0,0,1,1],[0,0,2,-2],[1,-2,0,0]])
    assert abs(L.det())==16 # target is the square; target E x E' has index eight
    mixed_product=Matrix([[1,2,0,0],[0,0,1,1],[1,-2,0,0],[0,0,-1,1]])
    mixed_smith=smith_normal_form(mixed_product,domain=ZZ)
    assert [abs(mixed_smith[i,i]) for i in range(4)]==[1,1,2,4]
    endomorphisms=0
    for a,b,c,d in itertools.product(range(4),repeat=4):
        check=L.inv()*kronecker_product(Matrix([[a,b],[c,d]]),eye(2))*L
        preserves=all(entry.is_Integer for entry in check)
        assert preserves==((a-d)%4==0 and (c-2*b)%4==0)
        endomorphisms+=preserves
    assert endomorphisms==16

    M=Matrix([[1,1],[2,1]])
    action=L.inv()*kronecker_product(M,eye(2))*L
    assert all(entry.is_Integer for entry in action)
    fixed_points=sum(all(entry%2==0 for entry in (action-eye(4))*Matrix(point))
                     for point in itertools.product(range(2),repeat=4))
    assert fixed_points==4 and all(entry%2==0 for entry in action**2-eye(4))
    wedge_action=Matrix.hstack(*(wedge(action[:,i],action[:,j]) for i,j in pairs))
    v=Symbol("v")
    assert factor(wedge_action.charpoly(v).as_expr())==(v+1)**4*(v*v-6*v+1)

    Q=N.T*gram*N
    polarization=Matrix([1,0,1])
    assert (polarization.T*Q*polarization)[0]==2
    def product(first,second):
        return (first.T*Q*second)[0]
    elliptics=[]
    # Degree four and isotropy give the positive definite equation (c-2)^2+b^2=2.
    for b in (-1,1):
        for c in (1,3):
            E=Matrix([2*c-2,b,c])
            assert product(E,E)==0 and product(E,polarization)==4
            elliptics.append(E)
    assert all(4*polarization-E in elliptics for E in elliptics)
    assert min(product(E,F) for E,F in itertools.combinations(elliptics,2))==8
    print(json.dumps({"abelian_transcendental":[2,4,-4],"abelian_NS":[-2,-4,4],
        "product_isogeny_Smith":[1,1,2,4],"endomorphism_order_index":16,
        "principal_polarization":[1,0,1],"elliptic_degree_four_kernels":[list(map(int,E)) for E in elliptics],
        "surface_automorphism_on_abelian_H1":action.tolist().__str__(),"fixed_nodes":fixed_points,
        "Kummer_H2_characteristic":"(v^2-6*v+1)*(v-1)^10*(v+1)^10"},indent=2))


if __name__=="__main__":
    main()
