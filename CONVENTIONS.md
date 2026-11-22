# Conventions (read this before changing signs)

**Axes** (boat and earth-aligned): x forward, y starboard, z DOWN. Deck is z = 0, things above the deck have negative z.

| Quantity | Positive means | Note |
|---|---|---|
| heave (state 2) | main foil deeper below the free surface (down) | |
| H_hull = mv_span - heave | hull bottom ABOVE the water (up) | negative = hull immersed. The only z-up quantity |
| heel | starboard down | Mx > 0 heels to starboard |
| pitch | bow up | My > 0 raises the bow |
| leeway | heading rotated to starboard of the track = drift to PORT | wind from port: leeward drift = NEGATIVE leeway, TWA_eff = TWA - leeway |
| s | 0..1 hiking (crew y), 1..2 depowering (sail angle) | |

Force/moment sign tests: `test_leeway_signs.m`, `test_rudder_wet.m`.
Moments are taken about the boat-only CG (`moth.r_cg`); the sailor is a weight force at (x_crew, y_crew).
Rudder: `z_wl` is the waterline in the hull frame (z down) and equals the hull clearance; a point is wet when Z > z_wl.
