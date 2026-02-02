def koide_Q(s):
    return (2*s + 1)/(6*s)

Q = koide_Q(0.5)

print("STEP 3 — Koide invariant")
print(f"Q(s=1/2) = {Q:.6f}")
print("STATUS   = invariant derived, spectrum open")
