# Hyperbolic Geometry Explorer — Project Context

## Goals and requirements

Build an interactive, self-contained **hyperbolic geometry explorer** as a static webpage
(HTML + CSS + vanilla JavaScript only, **no backend, no build step**), hosted on
**GitHub Pages**. Required features, in order:

1. ✅ Poincaré disk model: place two interior points, draw the geodesic through them.
2. ✅ Verify that points on a diameter are joined by a straight segment, and that all
   other geodesics meet the boundary circle orthogonally.
3. ✅ Triangles with angle measurements.
4. ⬜ Other models of hyperbolic space with a model switcher. **User decision: implement ALL
   of them** — Beltrami–Klein disk, Poincaré upper half-plane, hyperboloid (Minkowski)
   model, hemisphere model, band model, Gans model.
5. ⬜ User also decided: **split files** (`index.html` + `style.css` + `app.js`).

Working style agreed with the user: minimal working increments that can be tested and
extended together.

## Mathematical definitions, algorithms, assumptions, references

All geometry is done in math coordinates (x right, y up) inside the unit disk; the single
conversion pair `toPx`/`toMath` flips the y axis for the canvas.

**Poincaré disk model.** Points `z=(x,y)`, `|z|<1`. Geodesics are diameters (lines through
the origin) or circular arcs orthogonal to the boundary `|z|=1`, i.e. circles with center
`c`, radius `r` satisfying `|c|² = r² + 1`.

- **Geodesic through p, q** (`geodesicThrough`): from `|p−c|² = |c|²−1` get the linear
  system `p·c = (|p|²+1)/2`, `q·c = (|q|²+1)/2`; solved by Cramer's rule with
  `det = cross(p,q)`. If `|det| < 1e-12` the points are on a diameter → straight segment
  (special case, includes any geodesic through the origin). Radius `r = √(|c|²−1)`.
- **Boundary intersections** of the geodesic circle: foot at `c/|c|²`, half-chord
  `h = √(1−1/|c|²)` along the unit perpendicular to `c`.
- **Orthogonality check** (`boundaryAngle`): acute angle between the two circles'
  tangent vectors at an intersection = `acos(|dot of radius directions|)`; 90° iff
  orthogonal. This is the numerically robust check (see limitations).
- **Hyperbolic distance**: `d(p,q) = arcosh(1 + 2|p−q|²/((1−|p|²)(1−|q|²)))`. Sanity value:
  `d(0, t) = 2·artanh(t)`.
- **Angles**: the disk model is conformal, so the hyperbolic angle at a vertex equals the
  Euclidean angle between the geodesics' tangent vectors there. `tangentToward(g,p,q)`
  orients the tangent using the sub-arc midpoint `arcMidpoint` (robust even when the chord
  p−q is antipodal). `angleAt(p,q,r) = atan2(|cross(t1,t2)|, dot(t1,t2))` ∈ (0, π).
- **Triangles** (`triangleData`): sides `a=d(B,C), b=d(C,A), c=d(A,B)`; angles
  α,β,γ; sum Σ; **defect δ = π − Σ = area** (Gauss–Bonnet, curvature K = −1).
- **Independent angle check** (`locAngle`): hyperbolic law of cosines
  `cos α = (cosh b·cosh c − cosh a)/(sinh b·sinh c)`.
- Canvas arc sweep is chosen by testing whether the arc midpoint lies inside the unit disk
  (`normAng` helper); works because the circle is orthogonal to the boundary.

**Planned model transforms** (same abstract hyperbolic plane, one registry entry per model):
Klein `w = 2z/(1+|z|²)`; half-plane via Cayley transform; hyperboloid
`x²+y²−z²=−1, z>0` with `z_disk = (x+iy)/(1+z)`; hemisphere (gnomonic); band strip
`0<y<π`, metric `ds²=(dx²+dy²)/sin²y`; Gans (orthographic projection of hyperboloid).
**Non-conformal models (Klein, Gans, band) need per-model angle computation from the
metric — do NOT reuse Euclidean tangent angles there.** Verify each model against the
hyperboloid model (distances via Minkowski inner product `arcosh(−⟨u,v⟩_M)`).

**References** (looked up during research): Wikipedia — Poincaré disk model, Beltrami–Klein
model, Hyperboloid model, Hyperbolic geometry (models section: disk, half-plane, Klein,
hyperboloid, hemisphere, band, Gans); malinc.se "Non-Euclidean Geometry: GeoGebra
constructions in the Poincaré Disc".

## Architectural and implementation decisions

- **Static, three files** in project root: `index.html` (markup + panel), `style.css`
  (dark theme), `app.js` (all logic). GitHub Pages serves as-is; opening `index.html`
  locally also works. User explicitly chose the split over a single file.
- **Canvas 720×720 logical px**, center (360,360), `SCALE = 330` px/unit, DPR-aware
  (`canvas.width = SIZE*DPR`, `ctx.setTransform`). All drawing in logical px.
- **State**: module-level `A, B, C` (math coords). Points clamped to `|z| ≤ 0.995` so the
  distance formula never divides by zero. Coincident points → "geodesic not unique".
- **Interaction**: pointer events. Click places A, then B, then C; further clicks move the
  nearest vertex; drag (within 18 px) moves a vertex. `contextmenu` suppressed.
- **URL hash** (`#A=x,y;B=x,y;C=x,y`) syncs state via `history.replaceState` and is parsed
  on load → shareable views. Deliberately cheap, works on static hosting.
- **Self-tests run automatically on load** and via the "Run self-tests" button; output in
  the panel `<pre id="testOut">`. Deterministic RNG `mulberry32(20240613)` so test
  output is reproducible.
- **Buttons**: Run self-tests, Random pair (A,B only), Random triangle (A,B,C), Clear.
- Right-angle markers and the dashed extension circle are drawn only for the AB geodesic
  (the "Checks" panel refers to AB).

## Code organization

`app.js` sections, top to bottom: constants/view setup → coordinate helpers → core math
(`geodesicThrough`, `boundaryAngle`, `hypDistance`, `arcMidpoint`, `tangentToward`,
`angleAt`, `triangleData`, `locAngle`) → state + hash → drawing (`draw`,
`drawOneGeodesic`, `drawRightAngleMark`, `drawAngleArc`, point/label helpers) → panel
(`updatePanel`) → self-tests (`runSelfTests`) → pointer interaction + buttons → init.
Panel element IDs: `ptA/ptB/ptC`, `gType/gCenter/gRadius/gOrtho/gAngle/gDist`,
`chkDiameter/chkOrtho`, `triSides/triAngles/triSum/triDefect/triArea/triLOC`,
`btnTests/btnRandom/btnTri/btnClear`, `testOut`, canvas `#view`.

## Development plan

**Completed and tested** (see "Correctness criteria" for how):
- Poincaré disk: place/drag up to 3 points; geodesic through A,B (diameter vs arc);
  live Checks panel (diameter ⇒ straight segment; arc ⇒ 90° tangent angle at both
  boundary points); dashed full circle + center `c` + right-angle markers for AB;
  hyperbolic distance readout; URL hash round-trip; 17 self-tests.
- Triangle mode: 3 geodesics, highlighted edges, angle arcs + labels α,β,γ, side
  lengths, angle sum, defect = area, live law-of-cosines cross-check.

**Outstanding**:
1. Model switcher (dropdown) + per-model rendering and self-tests for: Klein disk,
   Poincaré half-plane, hyperboloid, hemisphere, band, Gans. User chose ALL.
2. Per-model angle computation for non-conformal models; cross-verify every model's
   distances/angles against the hyperboloid model.
3. Optional ideas floated to user (not yet approved/implemented): isometries as Möbius
   transformations with a slider, hyperbolic grid overlays ({7,3} tiling, horocycles),
   side-by-side dual-model view, reflect-across-geodesic button.

## Known bugs, limitations, unresolved questions

- **Catastrophic cancellation for near-diameter pairs**: when `|cross(p,q)|` is tiny but
  above the 1e-12 threshold, `r` can be ~1e9+ and `|c|²−r²` loses the "−1" in float64
  (measured error = 1 at r≈1e9). Drawing and the tangent-angle check stay accurate; only
  the `|c|²−r²` readout degrades, so its tolerance is scaled by `|c|²`
  (`1e-12·max(1, d2)` in `updatePanel`). At r ≳ 1e15 the arc itself may render poorly —
  untested visually.
- **Verification so far is headless only**: the page was executed in a JS sandbox with a
  stubbed DOM (see Testing), not in a real browser; a visual check in a browser is still
  recommended. (Starting a localhost server was blocked by sandbox policy.)
- Coincident vertices make the triangle degenerate — panel shows "degenerate"; the AB
  geodesic shows "points coincide".
- Angle-arc labels use a fixed 26 px radius; very small angles may overlap labels.
- Unresolved: UI for the model switcher (single dropdown vs. tabs with side-by-side
  models); whether to add the optional features above.

## Mathematical correctness criteria and testing procedures

Criteria (all currently enforced by `runSelfTests`, 17 assertions, all passing):
1. Diameter pairs (`|cross|<1e-12`, incl. a point at the origin) classify as
   `type:'diameter'`.
2. For 50 random non-diameter pairs: `|c|²−r²−1| < 1e-9`; both points lie on the circle
   (`| |p−c|−r | < 1e-9`); boundary intersections satisfy `|z|=1` to 1e-12; tangent angle at
   both boundary intersections = 90° within 1e-9 rad.
3. Distance: `d(0,(0.5,0)) = 2·artanh(0.5)` to 1e-12; symmetric; `d(p,p)=0`.
4. For 30 random triangles: measured angles match the hyperbolic law of cosines
   (< 1e-9 rad); angle sum < π; defect > 0.
5. Euclidean limit: a triangle of size 1e-3 near the origin has angle sum within 1e-5 of π.

**How to test**: open `index.html` in a browser → self-tests auto-run and print into the
panel (expect `17 passed, 0 failed`); or click "Run self-tests". Headless procedure used
during development: load `app.js` source, wrap with
`new Function('document','window','location','history', src + ';return {runSelfTests, ...}')`
with stubbed DOM (canvas 2D context as a no-op Proxy, element stubs recording listeners
and textContent/innerHTML), call `runSelfTests()`, and dispatch synthetic
`pointerdown/pointerup` events to simulate clicks/drags. Run with the `run_typescript`
sandbox tool or `node` with a small harness.

## Running, testing, deploying

- **Run locally**: open `index.html` in any browser (double-click / `file://` works —
  no server needed). Or serve statically if desired (e.g. `python3 -m http.server`).
- **Test**: in-page self-tests (above); optionally the headless harness described above.
- **Deploy**: the folder is a git repo on branch `main` with remote
  `origin = https://github.com/msmathcomp/HyperbolicViewer.git` (local commit rebased on top
  of the repo's initial README commit). Push with `git push -u origin main` (needs a PAT /
  `gh auth login` / SSH key — password auth is disabled), then enable Pages via repo
  Settings → Pages → "Deploy from a branch" → `main`, folder `/ (root)`. Site URL:
  `https://msmathcomp.github.io/HyperbolicViewer/`. Later changes: edit, commit, push —
  Pages redeploys automatically. No build step; `index.html` is the entry point.
- **Editing**: keep this file current after significant tasks — record what is implemented
  and tested vs. planned, and keep the self-test count in sync with `runSelfTests`.
