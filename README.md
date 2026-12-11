# HyperbolicViewer

An interactive **hyperbolic geometry explorer** that runs entirely in the browser —
static HTML/CSS/vanilla JavaScript, no backend, no build step.

**Live demo:** https://msmathcomp.github.io/HyperbolicViewer/

## What you can do

- **Seven models of the hyperbolic plane**, switchable from a dropdown, all driven by one
  canonical hyperboloid (Minkowski) model so distances and angles agree across models:
  - Poincaré disk (geodesics are diameters or circular arcs orthogonal to the boundary)
  - Beltrami–Klein disk (geodesics are straight chords; angles are *not* Euclidean here)
  - Poincaré upper half-plane (vertical rays and semicircles on the real axis)
  - Hyperboloid / Minkowski model (rotatable 3D view; geodesics are plane sections)
  - Hemisphere model (rotatable 3D; geodesics are semicircles orthogonal to the equator)
  - Band (strip) model, `0 < y < π`
  - Gans model (orthographic projection; geodesics are hyperbola branches)
- **Place points and draw geodesics**: click to place A, B, C; drag to move; the geodesic
  through any two points is drawn (sampled from the canonical hyperboloid geodesic).
- **Verification readouts**: in the disk model, points on a diameter are joined by a
  straight segment and every other geodesic meets the boundary at exactly 90° (shown with
  the full orthogonal circle, its center, and right-angle markers). Each model has its own
  "model checks" panel (e.g. Klein chords are straight, half-plane semicircles are centered
  on the real axis, hyperboloid geodesics lie in planes through the origin).
- **Triangles with angle measurements**: side lengths (hyperbolic), interior angles
  α, β, γ, angle sum, and the angle defect `δ = π − (α+β+γ)`, which equals the triangle's
  area (Gauss–Bonnet, curvature K = −1). Angles are cross-checked against the hyperbolic
  law of cosines and across models.
- **Built-in self-tests**: 33 mathematical assertions run automatically on load (and via
  the "Run self-tests" button), covering geodesic shapes, orthogonality invariants,
  projection round-trips, distances, angles, and triangles.
- **Shareable URLs**: the current model and points are encoded in the URL hash.

## Run locally

No server or build needed — just open `index.html` in any browser:

```bash
git clone git@github.com:msmathcomp/HyperbolicViewer.git
cd HyperbolicViewer
# open index.html in a browser, or serve statically:
python3 -m http.server   # then visit http://localhost:8000
```

## Files

| file | purpose |
|---|---|
| `index.html` | page skeleton, model dropdown, side panel |
| `style.css` | dark theme |
| `app.js` | all logic: canonical hyperboloid math, model projections, rendering, interaction, self-tests |
| `PROJECT.md` | living project context for contributors: math, architecture, decisions, test procedures, known limitations |

## Deployment

GitHub Pages serves this repository directly from `main` at the root
(Settings → Pages → "Deploy from a branch" → `main` / `/`). Every push to `main`
redeploys the site automatically. There is no build step; `index.html` is the entry point.

## Testing

Self-tests run in the page on load (see the panel; currently `33 passed, 0 failed`).
For headless testing, `app.js` can be executed with a stubbed DOM — see `PROJECT.md` for
the exact procedure.
