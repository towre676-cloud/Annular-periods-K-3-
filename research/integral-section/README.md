# No equivariant section over a nonzero commutative ring

For the nine marked integral meridians on eleven coordinates, the rank-two quotient splits as a map of free modules. A single meridian obstructs every equivariant section over any nonzero commutative base ring with identity. This gives an elementary certificate in the original coordinates for the primitive obstruction in the integral extension calculation.

The attached meridians.json lists the column actions Mₛ = ρₛᵀ. The verifier checks the intertwining equations on all nine generators. Use the projection convention in which π has rows

    u = (0,1,0,0,0,0,1,2,0,0,0)
    v = (−91,0,−42,−102,−6,−120,−5,156,−36,−48,−144).

This projection has a section of the underlying free modules, with columns e₂ and e₇−e₂−e₅ in one-based indexing. Equivariance would require Mₛ S = S Rₛ as well as π S = I₂, where π Mₛ = Rₛ π. Only the meridian s=0 is needed. Put N=M₀−I₁₁. The rows

    a = (1,1,1,1,−1,2,1,1,1,1,1)
    b = (−76,−103,−35,−85,−6,−100,−107,−76,−30,−40,−120)

satisfy the two integer identities aN + 3b = u and bN = 0. The quotient matrix R₀ has rows (373,−3), (46128,−371). It fixes z=(1,124)ᵀ and sends e₂ to e₂−3z.

If such an S existed, write x=Sz, y=Se₂. Then Nx=0, Ny=−3x and ux=1. Consequently

    1 = ux = aNx + 3bx = −bNy = 0.

No division was used. The identity survives arbitrary base change to a nonzero commutative ring with identity, including characteristics two and three. Thus the fixed sequence is nonsplit equivariantly already at one meridian. This calculation neither identifies the geometric integral lattice nor computes the entire extension group.

**Second check.** In the row-major entries of S the nine intertwining equations and the section equation form a 202-by-22 system. Its coefficient and augmented ranks are 19/20 modulo 2, 21/22 modulo 3, and 22/23 modulo 5. Run python annular.py in the folder containing meridians.json. The script verifies the projection, quotient matrices, direct obstruction, integral right inverse and three independent rank jumps using the Python standard library.
