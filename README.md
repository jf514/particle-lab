# particle-lab

Particle solver experiments. C++ solver compiled to WebAssembly and run on the CPU in the browser.

## Experiment 1: PBD vs XPBD, particles in a box

Equal-radius, unit-mass discs in a 2×2 m box. Two worlds run side by side from identical
initial conditions, with the same substepping, contact list and Gauss-Seidel order. The only
difference is the constraint update:

- **PBD**: `Δλ = −k·C / Σw|∇C|²`, applied only when `C < 0`. Effective stiffness depends on k,
  the iteration count I and the substep count S. There is an optional Müller k′ correction.
- **XPBD**: `Δλ = (−C − α̃λ) / (Σw|∇C|² + α̃)`, `α̃ = α/h²`, accumulated λ clamped ≥ 0.
  At convergence the overlap under load f is `α·f`.

Diagnostics: kinetic energy, max/mean overlap, and floor force / total weight
(`Σλ_floor / h²`). Particles are shaded by their incident contact force.

### Headless sweep (`make test`)

600 particles start at rest on the floor and settle for 6 s at 60 Hz. Mean overlap is in units of r:

| S × I    | PBD k=0.2 | PBD k=0.2 + k′ | XPBD α=1e-5 |
|----------|-----------|----------------|-------------|
| 1 × 16   | 0.233     | 0.556          | 0.050       |
| 4 × 4    | 0.072     | 0.240          | 0.021       |
| 4 × 16   | 0.019     | 0.242          | 0.019       |
| 16 × 1   | 0.019     | 0.019          | 0.022       |
| 16 × 16  | 0.0008    | 0.019          | 0.020       |

Readings from this table:

- PBD's k sets no particular stiffness: the same k gives overlaps that differ by ~300×.
- The k′ correction makes PBD independent of I, but S still matters.
- XPBD sits at ~0.02 r once it has converged, whatever S and I are.
- At S = 1 with low I, both methods "boil" (KE ~ 10³ J). The residual overlap in a 15-row stack
  is turned into velocity. The DROP scenario at S = 1 also explodes for both methods, because
  impact moves particles ~1.6 r per step.

## Layout

```
src/solver.h, solver.cpp   freestanding C++ (no libc/STL), builds native and wasm32
src/wasm_api.cpp           C ABI, two worlds
tests/headless.cpp         native sweep + checks (CI runs it)
web/                       index.html + app.js, loads solver.wasm
```

## Build

Needs clang and wasm-ld (lld). Emscripten is not needed.

```
make test     # native sweep
make wasm     # web/solver.wasm
make serve    # http://localhost:8000
```

Pushing to `main` runs the sweep, builds the wasm and deploys `web/` to GitHub Pages.
To turn deploys on, set **Settings → Pages → Source: GitHub Actions**.
