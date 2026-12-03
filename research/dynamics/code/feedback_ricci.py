"""Derive the scalar curvature of the spacetime metric from the connection."""
import json
from pathlib import Path

import sympy as sp

coordinates = sp.symbols("t x y", real=True)
t, x, y = coordinates
c = sp.Function("C", positive=True)(*coordinates)
g = sp.diag(-c**2, c, c)
inverse = g.inv()
dimension = len(coordinates)


def d(expr, i):
    return sp.diff(expr, coordinates[i])


gamma = [[[sum(inverse[a,k]*(d(g[k,j],i)+d(g[k,i],j)-d(g[i,j],k))/2
                for k in range(dimension)) for j in range(dimension)] for i in range(dimension)]
         for a in range(dimension)]


def ricci(i,j):
    result=0
    for k in range(dimension):
        result+=d(gamma[k][i][j],k)-d(gamma[k][i][k],j)
        for l in range(dimension):
            result+=gamma[k][i][j]*gamma[l][k][l]-gamma[l][i][k]*gamma[k][j][l]
    return sp.simplify(result)


scalar=sp.simplify(sum(inverse[i,j]*ricci(i,j) for i in range(dimension)
                       for j in range(dimension) if inverse[i,j] != 0))
target=(2*sp.diff(c,t,t)/c**3 - 5*sp.diff(c,t)**2/(2*c**4)
        - 3*(sp.diff(c,x,x)+sp.diff(c,y,y))/c**2
        + (sp.diff(c,x)**2+sp.diff(c,y)**2)/c**3)
residual=sp.simplify(scalar-target)
assert residual==0
output=Path(__file__).resolve().parents[1]/"data"/"feedback_ricci.json"
output.parent.mkdir(parents=True,exist_ok=True)
output.write_text(json.dumps(dict(coordinates=["t","x","y"],metric=["-C^2","C","C"],
                                  Ricci_scalar=str(scalar),residual=str(residual)),indent=2)+"\n")
print("General curvature residual:",residual)
