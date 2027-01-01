/**
 * Periodic orthorhombic Si3N4 bar cell (4.6 x 4.6 x 6.9 A, SYMMETRY 8,
 * Strasbourg BLYP 70 Ry, Si LMAX=D LOC=D KB, N LMAX=P LOC=P KB) parity
 * between the cpmdc embed C ABI and standalone OpenCPMD cpmd.x.
 *
 * Verifies both cpmdc_calculate_result (Cap'n Proto PotentialResult) and
 * cpmdc_session_calculate_forces against standalone cpmd.x golden energy
 * (within 1e-6 Hartree, the water parity tolerance) and every one of the
 * 21 nuclear force components (within 1e-5 Hartree/Bohr), and explicitly
 * rejects all-zero forces.
 */
#define _POSIX_C_SOURCE 200809L
#include "cpmdc.h"
#include "cpmdc_params.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NAT 7
#define NCOMP (3 * NAT)

static const double ENERGY_TOL_HA = 1.0e-6;
static const double FORCE_TOL_HA_BOHR = 1.0e-5;
static const double MIN_MAX_FORCE_HA_BOHR = 1.0e-3;
static const double MAX_NET_FORCE_HA_BOHR = 1.0e-3;

static unsigned char *slurp(const char *path, size_t *n) {
  FILE *f = fopen(path, "rb");
  if (!f)
    return NULL;
  if (fseek(f, 0, SEEK_END) != 0) {
    fclose(f);
    return NULL;
  }
  long len = ftell(f);
  if (len <= 0) {
    fclose(f);
    return NULL;
  }
  rewind(f);
  unsigned char *b = (unsigned char *)malloc((size_t)len);
  if (!b) {
    fclose(f);
    return NULL;
  }
  *n = fread(b, 1, (size_t)len, f);
  fclose(f);
  if (*n != (size_t)len) {
    free(b);
    return NULL;
  }
  return b;
}

static int read_golden(const char *path, double *energy_out,
                       double forces_out[NCOMP]) {
  FILE *f = fopen(path, "r");
  if (!f)
    return -1;
  int have_energy = 0;
  int seen[NAT] = {0};
  char line[512];
  while (fgets(line, sizeof line, f)) {
    char *p = line;
    while (*p == ' ' || *p == '\t')
      ++p;
    if (*p == '\0' || *p == '\n' || *p == '#')
      continue;
    double e = 0.0;
    if (sscanf(p, "energy %lf", &e) == 1) {
      *energy_out = e;
      have_energy = 1;
      continue;
    }
    int idx = -1;
    double fx = 0.0, fy = 0.0, fz = 0.0;
    if (sscanf(p, "force %d %lf %lf %lf", &idx, &fx, &fy, &fz) == 4) {
      if (idx < 0 || idx >= NAT || !isfinite(fx) || !isfinite(fy) ||
          !isfinite(fz)) {
        fclose(f);
        return -1;
      }
      forces_out[3 * idx + 0] = fx;
      forces_out[3 * idx + 1] = fy;
      forces_out[3 * idx + 2] = fz;
      seen[idx] = 1;
    }
  }
  fclose(f);
  if (!have_energy || !isfinite(*energy_out))
    return -1;
  for (int i = 0; i < NAT; ++i) {
    if (!seen[i])
      return -1;
  }
  return 0;
}

static int run_once(const unsigned char *p, size_t ps, const unsigned char *fi,
                    size_t fs, double *e_calc_out, double f_calc_out[NCOMP],
                    double *e_sess_out, double f_sess_out[NCOMP]) {
  size_t need = cpmdc_potential_result_size_for_force_input(fi, fs);
  if (need == 0) {
    fprintf(stderr, "potential_result_size returned 0\n");
    return -1;
  }
  unsigned char *out = (unsigned char *)malloc(need);
  if (!out)
    return -1;
  size_t outsz = 0;
  CPMDCResult r = cpmdc_calculate_result(p, ps, fi, fs, out, need, &outsz);
  if (!r.ok || outsz == 0 || outsz > need) {
    fprintf(stderr, "calculate_result failed: %s\n", r.message);
    free(out);
    return -1;
  }
  *e_calc_out = r.energy_h;

  struct capn arena;
  memset(&arena, 0, sizeof(arena));
  if (capn_init_mem(&arena, out, outsz, 0) != 0) {
    fprintf(stderr, "capn_init_mem failed\n");
    free(out);
    return -1;
  }
  PotentialResult_ptr pr;
  pr.p = capn_getp(capn_root(&arena), 0, 1);
  if (pr.p.type != CAPN_STRUCT) {
    fprintf(stderr, "PotentialResult root is not a struct\n");
    cpmdc_params_release(&arena);
    free(out);
    return -1;
  }
  struct PotentialResult view;
  read_PotentialResult(&view, pr);
  capn_resolve(&view.forces.p);
  if (!isfinite(view.energy) || fabs(view.energy - r.energy_h) > 1.0e-12 ||
      view.forces.p.len != NCOMP) {
    fprintf(stderr, "PotentialResult energy/forces decode mismatch\n");
    cpmdc_params_release(&arena);
    free(out);
    return -1;
  }
  /* ForceInput sets energyUnit="hartree" and lengthUnit="angstrom", so
   * PotentialResult.forces is in Hartree/Angstrom; convert to Hartree/Bohr to
   * compare directly with cpmdc_session_calculate_forces and the golden file.
   */
  for (int i = 0; i < NCOMP; ++i)
    f_calc_out[i] =
        capn_to_f64(capn_get64(view.forces, i)) * CPMDC_BOHR_TO_ANGSTROM;
  cpmdc_params_release(&arena);
  free(out);

  CPMDCSession *s = cpmdc_session_create(p, ps);
  if (!s) {
    fprintf(stderr, "session_create failed: %s\n", cpmdc_last_error());
    return -1;
  }
  r = cpmdc_session_calculate_forces(s, fi, fs, f_sess_out, NCOMP);
  cpmdc_session_destroy(s);
  if (!r.ok) {
    fprintf(stderr, "session_calculate_forces failed: %s\n", r.message);
    return -1;
  }
  *e_sess_out = r.energy_h;
  return 0;
}

static int check_forces(const char *label, const double got[NCOMP],
                        const double ref[NCOMP]) {
  double max_abs = 0.0;
  double max_diff = 0.0;
  double net[3] = {0.0, 0.0, 0.0};
  for (int i = 0; i < NCOMP; ++i) {
    if (!isfinite(got[i])) {
      fprintf(stderr, "%s[%d] is not finite\n", label, i);
      return 0;
    }
    double a = fabs(got[i]);
    if (a > max_abs)
      max_abs = a;
    double d = fabs(got[i] - ref[i]);
    if (d > max_diff)
      max_diff = d;
    net[i % 3] += got[i];
  }
  double max_net = fmax(fabs(net[0]), fmax(fabs(net[1]), fabs(net[2])));
  printf("%s max|F|=%.8e max|dF|=%.3e max|sum F|=%.3e\n", label, max_abs,
         max_diff, max_net);
  if (max_abs < MIN_MAX_FORCE_HA_BOHR) {
    fprintf(stderr, "%s forces collapsed near zero (max|F|=%.3e)\n", label,
            max_abs);
    return 0;
  }
  if (max_diff > FORCE_TOL_HA_BOHR) {
    fprintf(stderr, "%s max|dF|=%.3e exceeds %.1e Ha/Bohr\n", label, max_diff,
            FORCE_TOL_HA_BOHR);
    return 0;
  }
  if (max_net > MAX_NET_FORCE_HA_BOHR) {
    fprintf(stderr, "%s net force %.3e exceeds %.1e Ha/Bohr\n", label, max_net,
            MAX_NET_FORCE_HA_BOHR);
    return 0;
  }
  return 1;
}

int main(int argc, char **argv) {
  if (argc < 4) {
    fprintf(stderr, "usage: %s PARAMS_BIN FORCE_INPUT_BIN GOLDEN_TXT\n",
            argv[0]);
    return 2;
  }
  if (!cpmdc_available()) {
    fprintf(stderr, "SKIP embed not available\n");
    return 77;
  }
  double ref_e = 0.0;
  double ref_f[NCOMP] = {0};
  if (read_golden(argv[3], &ref_e, ref_f) != 0) {
    fprintf(stderr, "failed to read golden file %s\n", argv[3]);
    return 2;
  }
  size_t ps = 0, fs = 0;
  unsigned char *p = slurp(argv[1], &ps);
  unsigned char *fi = slurp(argv[2], &fs);
  if (!p || !fi) {
    fprintf(stderr, "missing bins %s %s\n", argv[1], argv[2]);
    free(p);
    free(fi);
    return 2;
  }

  double e_c1 = 0.0, e_s1 = 0.0, e_c2 = 0.0, e_s2 = 0.0;
  double f_c1[NCOMP] = {0}, f_s1[NCOMP] = {0};
  double f_c2[NCOMP] = {0}, f_s2[NCOMP] = {0};

  if (run_once(p, ps, fi, fs, &e_c1, f_c1, &e_s1, f_s1) != 0) {
    free(p);
    free(fi);
    cpmdc_finalize();
    return 1;
  }
  if (run_once(p, ps, fi, fs, &e_c2, f_c2, &e_s2, f_s2) != 0) {
    free(p);
    free(fi);
    cpmdc_finalize();
    return 1;
  }

  printf("golden energy_h=%.12f\n", ref_e);
  printf("run1 calc=%.12f (d=%.3e) sess=%.12f (d=%.3e)\n", e_c1, e_c1 - ref_e,
         e_s1, e_s1 - ref_e);
  printf("run2 calc=%.12f (d=%.3e) sess=%.12f (d=%.3e)\n", e_c2, e_c2 - ref_e,
         e_s2, e_s2 - ref_e);

  int ok = 1;
  if (fabs(e_c1 - ref_e) > ENERGY_TOL_HA ||
      fabs(e_s1 - ref_e) > ENERGY_TOL_HA ||
      fabs(e_c2 - ref_e) > ENERGY_TOL_HA ||
      fabs(e_s2 - ref_e) > ENERGY_TOL_HA || fabs(e_c1 - e_c2) > ENERGY_TOL_HA)
    ok = 0;

  if (!check_forces("run1_calc", f_c1, ref_f))
    ok = 0;
  if (!check_forces("run1_sess", f_s1, ref_f))
    ok = 0;
  if (!check_forces("run2_calc", f_c2, ref_f))
    ok = 0;
  if (!check_forces("run2_sess", f_s2, ref_f))
    ok = 0;

  for (int i = 0; i < NCOMP; ++i) {
    if (fabs(f_c1[i] - f_s1[i]) > 1.0e-12 ||
        fabs(f_c2[i] - f_s2[i]) > 1.0e-12) {
      fprintf(stderr, "calc/sess force mismatch at component %d\n", i);
      ok = 0;
    }
  }

  printf("PASS=%d\n", ok);
  free(p);
  free(fi);
  cpmdc_finalize();
  return ok ? 0 : 1;
}
