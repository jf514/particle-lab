// Particle solver experiments: PBD vs XPBD, equal-radius unit-mass discs in a 2D box.
//
// Freestanding C++ (no libc / STL) so the same file builds natively for tests
// and as a bare wasm32 module for the browser.
#pragma once

namespace ps {

constexpr int kMaxParticles = 4096;
constexpr int kMaxContacts  = 6 * kMaxParticles;
constexpr int kMaxGridDim   = 128;
constexpr int kMaxCells     = kMaxGridDim * kMaxGridDim;

enum Method : int { kPBD = 0, kXPBD = 1 };
enum Wall   : int { kFloor = 0, kCeil = 1, kLeft = 2, kRight = 3 };

struct Params {
  int   method;       // kPBD or kXPBD
  int   substeps;     // S: frame dt split into S substeps (contacts rebuilt each substep)
  int   iterations;   // I: Gauss-Seidel sweeps per substep
  float dt;           // frame dt [s]
  float gravity;      // [m/s^2], acts in -y
  float stiffness;    // PBD k in [0,1]
  int   kCorrection;  // PBD: use k' = 1 - (1-k)^(1/I)
  float compliance;   // XPBD alpha [m/N] (unit mass)
};

Params defaultParams();

// Written once per frame.
struct Metrics {
  float kinetic;      // sum 1/2 v^2
  float potential;    // sum g y
  float maxPen;       // max overlap over pairs + walls [m]
  float meanPen;      // mean overlap over penetrating pairs + walls [m]
  float floorRatio;   // floor normal force (substep-averaged) / total weight
  float contacts;     // number of penetrating pairs + wall contacts
};

// Trivially constructible on purpose: lives in .bss in the wasm build, no ctors to run.
struct World {
  Params  p;
  Metrics m;
  int   n;
  float radius, boxW, boxH;

  float x[kMaxParticles], y[kMaxParticles];
  float px[kMaxParticles], py[kMaxParticles];   // positions at substep start
  float vx[kMaxParticles], vy[kMaxParticles];
  float press[kMaxParticles];                   // incident constraint force [N], last substep
  float lamWall[4 * kMaxParticles];             // accumulated lambda per particle per wall

  int   nc;                                     // pair contacts (candidate list)
  int   ca[kMaxContacts], cb[kMaxContacts];
  float clam[kMaxContacts];                     // accumulated lambda per pair

  int   gridW, gridH;
  float cell;
  int   cellStart[kMaxCells + 1];
  int   cellFill[kMaxCells];
  int   sorted[kMaxParticles];
  int   pcell[kMaxParticles];
};

// Places n particles as a jittered lattice block, its bottom row `lift` (fraction of
// boxH) above the floor. Same seed -> identical initial state across worlds.
void init(World& w, int n, float radius, float boxW, float boxH, unsigned seed,
          float vspread, float lift);

// Advance one frame (p.dt) with p.substeps substeps.
void step(World& w);

// k' = 1 - (1-k)^(1/iterations): Mueller et al. 2007 iteration-count correction.
float pbdCorrectedStiffness(float k, int iterations);

}  // namespace ps
