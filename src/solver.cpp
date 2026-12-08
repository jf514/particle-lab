#include "solver.h"

namespace ps {
namespace {

inline float sqrtf_(float v) { return __builtin_sqrtf(v); }
inline float maxf(float a, float b) { return a > b ? a : b; }
inline int   clampi(int v, int lo, int hi) { return v < lo ? lo : (v > hi ? hi : v); }

float rand01(unsigned& s) {  // xorshift32
  s ^= s << 13; s ^= s >> 17; s ^= s << 5;
  return float(s >> 8) * (1.0f / 16777216.0f);
}

// Contacts are collected out to this distance (centre to centre) so pairs that
// close during the substep's iterations are already in the list.
constexpr float kReachFactor = 2.5f;  // x radius

void buildContacts(World& w) {
  const float reach = kReachFactor * w.radius;
  float cell = reach;
  if (w.boxW / cell > kMaxGridDim - 1) cell = w.boxW / (kMaxGridDim - 1);
  if (w.boxH / cell > kMaxGridDim - 1) cell = w.boxH / (kMaxGridDim - 1);
  w.cell  = cell;
  w.gridW = clampi(int(w.boxW / cell) + 1, 1, kMaxGridDim);
  w.gridH = clampi(int(w.boxH / cell) + 1, 1, kMaxGridDim);
  const int nCells = w.gridW * w.gridH;
  const float inv = 1.0f / cell;

  for (int c = 0; c <= nCells; ++c) w.cellStart[c] = 0;
  for (int i = 0; i < w.n; ++i) {
    int cx = clampi(int(w.x[i] * inv), 0, w.gridW - 1);
    int cy = clampi(int(w.y[i] * inv), 0, w.gridH - 1);
    int c = cy * w.gridW + cx;
    w.pcell[i] = c;
    w.cellStart[c + 1]++;
  }
  for (int c = 1; c <= nCells; ++c) w.cellStart[c] += w.cellStart[c - 1];
  for (int c = 0; c < nCells; ++c) w.cellFill[c] = w.cellStart[c];
  for (int i = 0; i < w.n; ++i) w.sorted[w.cellFill[w.pcell[i]]++] = i;

  const float reach2 = reach * reach;
  w.nc = 0;
  for (int i = 0; i < w.n; ++i) {
    const int c  = w.pcell[i];
    const int cx = c % w.gridW, cy = c / w.gridW;
    for (int oy = -1; oy <= 1; ++oy) {
      const int ny = cy + oy;
      if (ny < 0 || ny >= w.gridH) continue;
      for (int ox = -1; ox <= 1; ++ox) {
        const int nx = cx + ox;
        if (nx < 0 || nx >= w.gridW) continue;
        const int nc = ny * w.gridW + nx;
        for (int k = w.cellStart[nc]; k < w.cellStart[nc + 1]; ++k) {
          const int j = w.sorted[k];
          if (j <= i) continue;
          const float dx = w.x[i] - w.x[j], dy = w.y[i] - w.y[j];
          if (dx * dx + dy * dy < reach2 && w.nc < kMaxContacts) {
            w.ca[w.nc] = i; w.cb[w.nc] = j; w.nc++;
          }
        }
      }
    }
  }
}

// Wall constraint for particle i: C = s * (coord - plane) >= 0, gradient s along axis.
// Unit mass, so w = 1 and |grad C|^2 = 1.
inline void solveWallRow(float& coord, float plane, float s, float& lam,
                         bool xpbd, float kEff, float alphaT) {
  const float C = s * (coord - plane);
  float dl;
  if (xpbd) {
    dl = (-C - alphaT * lam) / (1.0f + alphaT);
    const float ln = maxf(0.0f, lam + dl);
    dl = ln - lam;
    lam = ln;
  } else {
    if (C >= 0.0f) return;
    dl = kEff * (-C);
    lam += dl;
  }
  coord += s * dl;
}

void solveWalls(World& w, bool xpbd, float kEff, float alphaT) {
  const float r = w.radius;
  for (int i = 0; i < w.n; ++i) {
    float* lam = &w.lamWall[4 * i];
    solveWallRow(w.y[i], r,          +1.0f, lam[kFloor], xpbd, kEff, alphaT);
    solveWallRow(w.y[i], w.boxH - r, -1.0f, lam[kCeil],  xpbd, kEff, alphaT);
    solveWallRow(w.x[i], r,          +1.0f, lam[kLeft],  xpbd, kEff, alphaT);
    solveWallRow(w.x[i], w.boxW - r, -1.0f, lam[kRight], xpbd, kEff, alphaT);
  }
}

// Pair constraint: C = |xi - xj| - 2r >= 0. Unit masses: sum w|grad C|^2 = 2.
void solveContacts(World& w, bool xpbd, float kEff, float alphaT) {
  const float d0 = 2.0f * w.radius;
  for (int c = 0; c < w.nc; ++c) {
    const int i = w.ca[c], j = w.cb[c];
    const float dx = w.x[i] - w.x[j], dy = w.y[i] - w.y[j];
    const float d2 = dx * dx + dy * dy;
    if (d2 < 1e-18f) continue;
    const float d = sqrtf_(d2);
    const float C = d - d0;
    float dl;
    if (xpbd) {
      dl = (-C - alphaT * w.clam[c]) / (2.0f + alphaT);
      const float ln = maxf(0.0f, w.clam[c] + dl);
      dl = ln - w.clam[c];
      w.clam[c] = ln;
    } else {
      if (C >= 0.0f) continue;
      dl = kEff * (-C) * 0.5f;
      w.clam[c] += dl;
    }
    const float nx = dx / d * dl, ny = dy / d * dl;
    w.x[i] += nx; w.y[i] += ny;
    w.x[j] -= nx; w.y[j] -= ny;
  }
}

void computeMetrics(World& w, float floorForce) {
  const float g = w.p.gravity;
  float ke = 0.0f, pe = 0.0f;
  for (int i = 0; i < w.n; ++i) {
    ke += 0.5f * (w.vx[i] * w.vx[i] + w.vy[i] * w.vy[i]);
    pe += g * w.y[i];
  }

  float maxPen = 0.0f, sumPen = 0.0f;
  int count = 0;
  const float d0 = 2.0f * w.radius;
  for (int c = 0; c < w.nc; ++c) {
    const int i = w.ca[c], j = w.cb[c];
    const float dx = w.x[i] - w.x[j], dy = w.y[i] - w.y[j];
    const float pen = d0 - sqrtf_(dx * dx + dy * dy);
    if (pen > 0.0f) { maxPen = maxf(maxPen, pen); sumPen += pen; count++; }
  }
  const float r = w.radius;
  for (int i = 0; i < w.n; ++i) {
    const float pens[4] = { r - w.y[i], w.y[i] - (w.boxH - r), r - w.x[i], w.x[i] - (w.boxW - r) };
    for (int k = 0; k < 4; ++k)
      if (pens[k] > 0.0f) { maxPen = maxf(maxPen, pens[k]); sumPen += pens[k]; count++; }
  }

  w.m.kinetic    = ke;
  w.m.potential  = pe;
  w.m.maxPen     = maxPen;
  w.m.meanPen    = count ? sumPen / float(count) : 0.0f;
  w.m.floorRatio = (g > 0.0f && w.n > 0) ? floorForce / (float(w.n) * g) : 0.0f;
  w.m.contacts   = float(count);
}

}  // namespace

Params defaultParams() {
  Params p;
  p.method      = kPBD;
  p.substeps    = 1;
  p.iterations  = 10;
  p.dt          = 1.0f / 60.0f;
  p.gravity     = 9.81f;
  p.stiffness   = 1.0f;
  p.kCorrection = 0;
  p.compliance  = 0.0f;
  return p;
}

float pbdCorrectedStiffness(float k, int iterations) {
  if (k >= 1.0f) return 1.0f;
  if (k <= 0.0f) return 0.0f;
  if (iterations <= 1) return k;
  // Solve y^I = 1 - k for y in (0,1) by bisection (no libm here).
  const float a = 1.0f - k;
  float lo = 0.0f, hi = 1.0f;
  for (int it = 0; it < 40; ++it) {
    const float mid = 0.5f * (lo + hi);
    float pw = 1.0f;
    for (int j = 0; j < iterations; ++j) pw *= mid;
    if (pw < a) lo = mid; else hi = mid;
  }
  return 1.0f - 0.5f * (lo + hi);
}

void init(World& w, int n, float radius, float boxW, float boxH, unsigned seed,
          float vspread, float lift) {
  w.p      = defaultParams();
  w.radius = radius;
  w.boxW   = boxW;
  w.boxH   = boxH;
  w.nc     = 0;

  unsigned s = seed ? seed : 0x9e3779b9u;
  const float spacing = 2.1f * radius;
  const int perRow = maxf(1.0f, float(int((boxW - 2.0f * radius) / spacing)));
  const int maxRows = int((boxH - 2.0f * radius) / spacing);
  int cap = perRow * (maxRows > 0 ? maxRows : 1);
  if (cap > kMaxParticles) cap = kMaxParticles;
  if (n > cap) n = cap;
  if (n < 0) n = 0;
  w.n = n;

  const int rows = (n + perRow - 1) / perRow;
  float y0 = radius + (lift > 0.0f ? lift : 0.0f) * boxH;
  if (y0 + rows * spacing > boxH - radius) y0 = radius;
  const float x0 = radius + 0.5f * (boxW - 2.0f * radius - (perRow - 1) * spacing);

  for (int i = 0; i < n; ++i) {
    const int row = i / perRow, col = i % perRow;
    w.x[i]  = x0 + col * spacing + (rand01(s) - 0.5f) * 0.1f * radius;
    w.y[i]  = y0 + row * spacing + (rand01(s) - 0.5f) * 0.1f * radius;
    w.vx[i] = (rand01(s) - 0.5f) * 2.0f * vspread;
    w.vy[i] = (rand01(s) - 0.5f) * 2.0f * vspread;
    w.px[i] = w.x[i];
    w.py[i] = w.y[i];
    w.press[i] = 0.0f;
    for (int k = 0; k < 4; ++k) w.lamWall[4 * i + k] = 0.0f;
  }
  w.m = Metrics{0, 0, 0, 0, 0, 0};
}

void step(World& w) {
  const Params& p = w.p;
  const int   S = p.substeps   < 1 ? 1 : p.substeps;
  const int   I = p.iterations < 1 ? 1 : p.iterations;
  const float h = p.dt / float(S);
  const float invH2 = 1.0f / (h * h);
  const bool  xpbd = p.method == kXPBD;
  const float alphaT = p.compliance * invH2;
  const float kEff = p.kCorrection ? pbdCorrectedStiffness(p.stiffness, I) : p.stiffness;

  float floorForce = 0.0f;
  for (int s = 0; s < S; ++s) {
    for (int i = 0; i < w.n; ++i) {
      w.px[i] = w.x[i];
      w.py[i] = w.y[i];
      w.vy[i] -= p.gravity * h;
      w.x[i]  += w.vx[i] * h;
      w.y[i]  += w.vy[i] * h;
    }

    buildContacts(w);
    for (int c = 0; c < w.nc; ++c) w.clam[c] = 0.0f;
    for (int k = 0; k < 4 * w.n; ++k) w.lamWall[k] = 0.0f;

    for (int it = 0; it < I; ++it) {
      solveWalls(w, xpbd, kEff, alphaT);
      solveContacts(w, xpbd, kEff, alphaT);
    }

    const float invH = 1.0f / h;
    for (int i = 0; i < w.n; ++i) {
      w.vx[i] = (w.x[i] - w.px[i]) * invH;
      w.vy[i] = (w.y[i] - w.py[i]) * invH;
    }

    // Lambda has units of mass*length; force = lambda / h^2.
    // For PBD the same quantity is the accumulated correction, so both report comparably.
    float f = 0.0f;
    for (int i = 0; i < w.n; ++i) f += w.lamWall[4 * i + kFloor];
    floorForce += f * invH2;
  }
  floorForce /= float(S);

  for (int i = 0; i < w.n; ++i) {
    const float* l = &w.lamWall[4 * i];
    w.press[i] = (l[0] + l[1] + l[2] + l[3]) * invH2;
  }
  for (int c = 0; c < w.nc; ++c) {
    const float f = w.clam[c] * invH2;
    w.press[w.ca[c]] += f;
    w.press[w.cb[c]] += f;
  }

  computeMetrics(w, floorForce);
}

}  // namespace ps
