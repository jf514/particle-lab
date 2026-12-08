// C ABI for the browser. Two independent worlds so PBD and XPBD can run side by side
// from identical initial conditions.
#include "solver.h"

#define EXPORT(name) extern "C" __attribute__((export_name(#name)))

static ps::World g_worlds[2];
static ps::World& W(int i) { return g_worlds[i & 1]; }

EXPORT(ps_init) void ps_init(int w, int n, float radius, float boxW, float boxH,
                             unsigned seed, float vspread, float lift) {
  ps::init(W(w), n, radius, boxW, boxH, seed, vspread, lift);
}

EXPORT(ps_set_params) void ps_set_params(int w, int method, int substeps, int iterations,
                                         float dt, float gravity, float stiffness,
                                         int kCorrection, float compliance) {
  ps::Params& p = W(w).p;
  p.method      = method;
  p.substeps    = substeps;
  p.iterations  = iterations;
  p.dt          = dt;
  p.gravity     = gravity;
  p.stiffness   = stiffness;
  p.kCorrection = kCorrection;
  p.compliance  = compliance;
}

EXPORT(ps_step)    void   ps_step(int w)    { ps::step(W(w)); }
EXPORT(ps_count)   int    ps_count(int w)   { return W(w).n; }
EXPORT(ps_x)       float* ps_x(int w)       { return W(w).x; }
EXPORT(ps_y)       float* ps_y(int w)       { return W(w).y; }
EXPORT(ps_press)   float* ps_press(int w)   { return W(w).press; }
EXPORT(ps_metrics) float* ps_metrics(int w) { return &W(w).m.kinetic; }
EXPORT(ps_k_eff)   float  ps_k_eff(float k, int iterations) {
  return ps::pbdCorrectedStiffness(k, iterations);
}

// No libc in the wasm build; the compiler may still emit calls to these.
extern "C" void* memset(void* dst, int c, unsigned long n) {
  unsigned char* d = (unsigned char*)dst;
  while (n--) *d++ = (unsigned char)c;
  return dst;
}
extern "C" void* memcpy(void* dst, const void* src, unsigned long n) {
  unsigned char* d = (unsigned char*)dst;
  const unsigned char* s = (const unsigned char*)src;
  while (n--) *d++ = *s++;
  return dst;
}
