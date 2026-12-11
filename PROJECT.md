# Hyperbolic Geometry Explorer — Project Context

## Goals and requirements

Build an interactive, self-contained **hyperbolic geometry explorer** as a static webpage
(HTML + CSS + vanilla JavaScript only, **no backend, no build step**), hosted on
**GitHub Pages** at `https://github.com/msmathcomp/HyperbolicViewer`
(live URL `https://msmathcomp.github.io/HyperbolicViewer/`).

Required features:
1. ✅ Poincaré disk model: place interior points, draw the geodesic through them.
2. ✅ Verify points on a diameter are joined by a straight segment; other geodesics meet
   the boundary orthogonally.
3. ✅ Triangles with angle measurements.
4. ✅ Model switcher with **all** models (user decision): Poincaré disk, Beltrami–Klein disk,
   Poincaré upper half-plane, hyperboloid (Minkowski, 3D), hemisphere (3D), band (strip),
   Gans. All implemented and tested.

File layout (user decision): `index.html` + `style.css` + `app.js` in the repo root.

## Mathematical definitions, algorithms, assumptions, references

**Canonical model: hyperboloid (Minkowski).** All points A, B, C are stored canonically as
`h = (x,y,z)` on the upper sheet `x²+y²−z² = −1, z > 0`, with Minkowski form
`B(u,v) = ux·vx + uy·vy − uz·vz`.

- Distance: `d(u,v) = arcosh(−B(u,v))`, snapped to 0 when `−B ≤ 1 + 1e-12·max(1,|u|²,|v|²)`
  (arcosh near 1 amplifies float64 noise: `arcosh(1+ε) ≈ √(2ε)`).
- Geodesic from u toward v, parametrized by hyperbolic arc length t:
  `x(t) = cosh(t)·u + sinh(t)·e2`, with `c = −B(u,v)`, `e2 = (v − c·u)/√(c²−1)`
  (unit spacelike, `B(e2,u)=0`); `x(0)=u`, `x(arcosh c)=v`. All model views draw geodesics
  by sampling this curve and projecting — one code path for every model.
- Angle at u between geodesics to v, w: `acos(B(e2_uv, e2_uw))` (clamped to [−1,1]).
- Triangles: sides `a=d(B,C)` etc.; angles α,β,γ; sum Σ; **defect δ = π − Σ = area**
  (Gauss–Bonnet, K = −1). Independent check: hyperbolic law of cosines
  `cos α = (cosh b·cosh c − cosh a)/(sinh b·sinh c)`.

**Model projections** (each model = pure map to/from H; all round-trip to < 1e-15):

| model id | projection of h | notes |
|---|---|---|
| `poincare` | `d = (x+iy)/(1+z)` | stereographic; conformal; geodesics = diameters or arcs ⊥ boundary |
| `klein` | `k = (x+iy)/z` | gnomonic; geodesics = straight chords; NOT conformal; `d = arcosh((1−p·q)/√((1−|p|²)(1−|q|²)))` |
| `halfplane` | `ζ = i(1+d)/(1−d)` (Cayley of disk) | geodesics = vertical rays or semicircles centered on the real axis |
| `band` | `(Re ζ, 2·arctan(Im ζ))` | strip `0<y<π`, metric `ds²=(dx²+dy²)/sin²y`; geodesics satisfy `(x−u₀)²+tan²(y/2)=R²` |
| `gans` | `(x, y)` | orthographic onto xy-plane (whole plane, no finite boundary); geodesics = hyperbola branches `(nₓx+n_y y)² = n_z²(1+x²+y²)` |
| `hyperboloid` | identity, drawn in rotatable 3D orthographic view | geodesics = plane sections through origin; clicks ray-cast onto the sheet |
| `hemi` | `s = (2u,2v,1−|d|²)/(1+|d|²)` | inverse stereographic of disk onto upper unit hemisphere; geodesics = semicircles in vertical planes (⊥ equator) |

Disk-specific analytic helpers (used by the disk "Checks"): geodesic circle through two
disk points solves `p·c = (|p|²+1)/2`, `q·c = (|q|²+1)/2` (Cramer; `|det|<1e-12` ⇒ diameter),
`r = √(|c|²−1)`, orthogonality invariant `|c|² = r² + 1`, boundary tangent angle = 90°.

**References**: Wikipedia — Hyperbolic geometry (models section), Poincaré disk model,
Beltrami–Klein model, Hyperboloid model; Math.SE "hemisphere model of hyperbolic space";
malinc.se Poincaré-disc constructions; bulatov.org conformal models (band model).

## Architectural and implementation decisions

- **Canonical hyperboloid state + projection registry** (`MODELS` in `app.js`): distances,
  angles, triangles are computed once, canonically, and are identical in every model —
  cross-checked in self-tests (disk-Euclidean angle = Klein-lift angle = canonical angle).
  This is why non-conformal models (Klein, Gans) still show correct angles.
- Three files only (user decision). `app.js` sections: vector helpers → canonical
  hyperboloid math → projections → disk analytic helpers → model registry (2D via
  `def2D`, 3D via `def3D` with camera) → state/hash → drawing → panel → self-tests →
  interaction → init.
- Canvas 720×720 logical px, DPR-aware. 2D models fit a `view` rectangle with uniform
  scale; y-up math coords, y flipped at draw time. 3D models share a rotatable camera
  (`cam.rx/ry`, orthographic, drag background to rotate; click ray-casts onto the surface).
- State: `A, B, C` canonical hyperboloid points; `curModel` id. URL hash
  `#m=<model>;A=x,y;B=x,y;C=x,y` stores **disk coordinates** (model-independent), parsed on
  load — shareable links that restore model + points.
- Interaction: click places A, B, C in order, then moves the nearest vertex; drag moves a
  vertex (2D: unproject click; 3D: ray-cast). 2D models clamp clicks into the domain
  (`clampM`: disk/Klein |z|≤0.995, half-plane v≥1e-4, band 0<y<π, Gans ±2.9).
- Geodesics drawn by sampling `x(t)`, t∈[−6, d+6], clipped to the model domain; triangle
  edges are the t∈[0,d] sub-samples (highlighted). Angle arcs drawn from projected tangent
  directions `projectPx(h + 0.05·e2) − projectPx(h)`.
- Self-tests auto-run on load and via button; deterministic RNG `mulberry32(20240613)`.
- Hemisphere model choice: inverse-stereographic image of the disk (Wikipedia's hemisphere
  model, geodesics ⊥ equator) — NOT the radial hyperboloid projection; both appear in the
  literature, this one keeps "boundary = equator".

## Code organization

- `index.html`: header with `<select id="modelSel">` (7 models), canvas `#view`, aside
  panel. Panel ids: `ptA/ptB/ptC`, `gType`, `gDist`, `modelChecks`, `triSides/triAngles/
  triSum/triDefect/triArea/triLOC/triX`, `btnTests/btnRandom/btnTri/btnClear`, `testOut`.
- `style.css`: dark theme, select styling.
- `app.js`: everything else (see section map above).

## Development plan

**Completed and tested** (33/33 self-tests pass, headless):
- Poincaré disk: geodesics, diameter/orthogonality checks (dashed full circle, center `c`,
  right-angle markers at boundary), triangle with angles/defect/area.
- All 7 models with switcher; per-model "Model checks" rows in the panel; cross-model
  angle agreement (triX row).
- 3D rotatable views for hyperboloid and hemisphere with ray-cast point placement.

**Outstanding / optional**:
- Isometries as Möbius/Lorentz transformations with a slider; hyperbolic grid overlays
  ({7,3} tiling, horocycles); side-by-side dual-model view; reflect-across-geodesic button.
  (Floated to user, not yet requested.)

## Known bugs, limitations, unresolved questions

- **Catastrophic cancellation for near-diameter disk pairs**: `|c|²−r²` loses the "−1" when
  r ≳ 1e9 (measured error = 1); the disk panel scales the tolerance by `|c|²` and the
  robust check is the 90° tangent angle. At r ≳ 1e15 the arc itself may render poorly
  (untested visually).
- **Hyperboloid ray-cast**: pixels whose ray misses the sheet (e.g. near screen center with
  the default camera, inside the asymptotic cone) place nothing — geometrically correct.
  The saddle shape can give two hits along a ray; the nearest (visible) one is used.
- **Verification is headless only**: the page was executed in a JS sandbox with a stubbed
  DOM (all 33 self-tests + simulated clicks/drags/model switches), not a real browser.
  A visual pass in a real browser is still recommended. (Starting a localhost server was
  blocked by sandbox policy.)
- `distH` snaps distances below ~1e-7·scale to 0 (float64 resolution limit of arcosh near 1).
- Angle-arc labels use a fixed 26 px radius; tiny angles may overlap labels.

## Mathematical correctness criteria and testing procedures

`runSelfTests()` in `app.js` — currently **33 assertions, all passing**. Groups:
canonical shell/distance/angle consistency (vs disk and Klein formulas); projection
round-trips for all 2D models + hemisphere; disk diameter classification, orthogonality
invariant, incidence, boundary points on |z|=1, 90° tangent angles, `d(O,(0.5,0)) =
2·artanh(0.5)`; Klein chord straightness + boundary ends; half-plane vertical/semicircle
fit (center on real axis); band containment + map-back circle; Gans hyperbola conic;
hyperboloid shell (relative error) + plane-through-origin; hemisphere unit sphere +
vertical plane; triangles vs law of cosines, sum < π, defect > 0, Euclidean limit.

**How to test**: open `index.html` in a browser → self-tests auto-run into the panel
(expect `33 passed, 0 failed`), or click "Run self-tests". Headless procedure: load
`app.js`, wrap with
`new Function('document','window','location','history', src + ';return {runSelfTests, ...}')`
with a stubbed DOM (canvas 2D context as no-op Proxy, element stubs recording listeners and
textContent/innerHTML, `getElementById` returning stubs), call `runSelfTests()`, and
dispatch synthetic pointer events to simulate clicks/drags. Run via the `run_typescript`
sandbox tool.

## Running, testing, deploying

- **Run locally**: open `index.html` in any browser (`file://` works, no server needed).
- **Test**: in-page self-tests (above) or the headless harness.
- **Deploy**: repo `https://github.com/msmathcomp/HyperbolicViewer`, branch `main`, remote
  `origin`. Workflow: edit → `git add -A && git commit && git push`. Pages is enabled via
  repo Settings → Pages → "Deploy from a branch" → `main`, folder `/ (root)`; site at
  `https://msmathcomp.github.io/HyperbolicViewer/` (index.html at root, no build step).
- **Editing**: keep this file current after significant tasks — record implemented+tested
  vs. planned, and keep the self-test count (currently 33) in sync with `runSelfTests`.
