// Native headless sweep: settle a pile under gravity and compare PBD vs XPBD across
// iteration / substep counts. Prints a table and checks a few invariants.
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include "../src/solver.h"

static ps::World g_world;

struct Config {
  const char* label;
  int method;
  float k;
  int kCorr;
  float alpha;
};

struct Result {
  float maxPenR, meanPenR, floorRatio, ke;
  bool finite, inBox;
};

static Result run(const Config& c, int substeps, int iterations, int n, float seconds, float lift) {
  ps::World& w = g_world;
  ps::init(w, n, 0.025f, 2.0f, 2.0f, 1234u, 0.0f, lift);
  w.p.method      = c.method;
  w.p.substeps    = substeps;
  w.p.iterations  = iterations;
  w.p.stiffness   = c.k;
  w.p.kCorrection = c.kCorr;
  w.p.compliance  = c.alpha;

  const int frames = int(seconds / w.p.dt);
  float ratioAvg = 0.0f;
  const int avgFrames = 60;  // average the floor force over the last second
  for (int f = 0; f < frames; ++f) {
    ps::step(w);
    if (f >= frames - avgFrames) ratioAvg += w.m.floorRatio / avgFrames;
  }

  Result r{};
  r.maxPenR    = w.m.maxPen / w.radius;
  r.meanPenR   = w.m.meanPen / w.radius;
  r.floorRatio = ratioAvg;
  r.ke         = w.m.kinetic;
  r.finite = true;
  r.inBox  = true;
  for (int i = 0; i < w.n; ++i) {
    if (!std::isfinite(w.x[i]) || !std::isfinite(w.y[i])) r.finite = false;
    const float slack = 2.0f * w.radius;
    if (w.x[i] < -slack || w.x[i] > w.boxW + slack || w.y[i] < -slack || w.y[i] > w.boxH + slack)
      r.inBox = false;
  }
  return r;
}

int main() {
  const Config configs[] = {
    { "PBD   k=1",          ps::kPBD,  1.0f, 0, 0.0f  },
    { "PBD   k=0.2",        ps::kPBD,  0.2f, 0, 0.0f  },
    { "PBD   k=0.2 corr",   ps::kPBD,  0.2f, 1, 0.0f  },
    { "XPBD  a=0",          ps::kXPBD, 1.0f, 0, 0.0f  },
    { "XPBD  a=1e-5",       ps::kXPBD, 1.0f, 0, 1e-5f },
  };
  const int subs[]  = { 1, 4, 16 };
  const int iters[] = { 1, 4, 16 };
  const int n = 600;
  const float seconds = 6.0f;

  int failures = 0;
  struct Scenario { const char* name; float lift; bool check; };
  const Scenario scenarios[] = {
    { "REST: lattice starts on the floor", 0.0f,  true  },
    { "DROP: lattice starts 0.3m up (large-step impact)", 0.15f, false },
  };
  for (const Scenario& sc : scenarios) {
    std::printf("== %s ==\n%d particles, r=0.025, 2x2 box, %.0fs @60Hz. pen in units of r.\n", sc.name, n, seconds);
    std::printf("%-18s %4s %4s  %9s %9s %10s %10s\n", "config", "S", "I", "maxPen/r", "meanPen/r", "floor/wt", "KE");
    for (const Config& c : configs) {
      for (int S : subs) {
        for (int I : iters) {
          Result r = run(c, S, I, n, seconds, sc.lift);
          std::printf("%-18s %4d %4d  %9.4f %9.4f %10.4f %10.5f%s\n",
                      c.label, S, I, r.maxPenR, r.meanPenR, r.floorRatio, r.ke,
                      (r.finite && r.inBox) ? "" : "  <-- BAD");
          if (!r.finite || !r.inBox) failures++;
          // XPBD's lambda is a real force estimate: at rest the floor should carry the weight.
          if (sc.check && c.method == ps::kXPBD && S * I >= 16 && std::fabs(r.floorRatio - 1.0f) > 0.1f) {
            std::printf("    FAIL: XPBD floor force/weight = %.3f, expected ~1\n", r.floorRatio);
            failures++;
          }
          if (sc.check && S * I >= 16 && r.ke > 1.0f) {
            std::printf("    FAIL: pile did not settle (KE %.3f)\n", r.ke);
            failures++;
          }
        }
      }
      std::printf("\n");
    }
  }

  // Corrected-stiffness sanity: k'=1-(1-k)^(1/I)  =>  (1-k')^I == 1-k
  for (int I : { 1, 3, 10, 50 }) {
    const float kp = ps::pbdCorrectedStiffness(0.3f, I);
    const float back = 1.0f - std::pow(1.0f - kp, float(I));
    if (std::fabs(back - 0.3f) > 1e-4f) { std::printf("FAIL: k' correction I=%d\n", I); failures++; }
  }

  std::printf(failures ? "%d FAILURES\n" : "all checks passed\n", failures);
  return failures ? 1 : 0;
}
