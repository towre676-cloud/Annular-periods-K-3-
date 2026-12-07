# Rank-three parabolic obstruction (recovered Section 77, November 4, 2026)

> **7 December 2026.** The four-period comparison posed below has been proved for the restored connection. [Read the exact mixed-meridian theorem](rank-three-elliptic-character/PHYSICAL_MIXED_MERIDIAN_THEOREM.md).

The recovered focused handoff states that the exact eleven-state marked connection contains a rank-four elliptic–Kummer subsystem and a proper invariant rank-three submodule M3, an extension of the quadratic character chi5 by the elliptic rank-two module E.

Theorem 77.1 (as stated in the manuscript): the extension is nonsplit over C(s) and every finite algebraic base change, but locally analytically split at all six punctures.

## Exact rational splitting obstruction

A splitting vector v must satisfy v'=(A_E-b5 I)v+(B,D)^T, where

```
b5=(2-s)/(s*(s+4))
B=-4*(2*s^2+15*s+16)/(s^2*(s+12)*(s+16))
D=(7*s^3+54*s^2-24*s+64)/(8*s^2*(s+4)*(s+12))
```

The residue eigenvalues at 0,4,-4,-12,-16 are respectively -3/2,0,3/2,0,0, each repeated. The source has a double pole only at zero. The leading Laurent comparison excludes other poles and the eigenvalues -1,1 at infinity bound polynomial growth by degree one. Thus v=A1*s+A0+(-2/3,1/3)^T/s. The simple-pole conditions demand v2(-4)=-3/8, v2(4)=0, v2(-16)=-9/8. The first two force v2=5*s/192-3/16+1/(3*s), which at -16 gives -5/8 rather than -9/8: discrepancy exactly 1/2. Normalized field trace descends a hypothetical splitting on a finite algebraic cover. Local analytic splitting uses the preceding four-state calculation.

The manuscript computes parabolic dimension four from local invariant dimensions 1,0,0,1,1,1 and absence of global horizontal maps. Four physical comparison values b,c,e,g admit complete-elliptic-integral forcing without a Kummer logarithm; their physical evaluations remain open. The integral candidate is twice a primitive locally split class; identification with the physical Betti lattice is not proved. Recorded sample p-curvatures at 5,7,11,13,17 are diagnostics, not an all-primes theorem. The full rank-four physical lattice, rank-eleven Betti lattice, signed relative-chain coefficient, c*, and twisted-regulator physical monodromy remain open.

## Archive provenance

- `ANNULAR_K3PI_RANK3_EXACT_THEOREM_2026-11-04.zip`, 183577426 bytes, 1919 members, SHA256 `44ded945a87ce84b805037d301e2a157da4027e139431ceebc0d2704568f7002`.
- `K3PI_RANK3_FOCUSED_HANDOFF.zip`, 4921956 bytes, 17 members, SHA256 `ad8b226e886605a4f1be97b3f182240c9afe4338b8c7467287701e08e3f70cf9`.

Both original ZIPs were recovered and passed archive CRC checks on 2026-12-07. This note summarizes the actual recovered Section 77 and README-LATEST.md. It is not a new independent replay; the original full source, connection and verifier still need to be imported.
