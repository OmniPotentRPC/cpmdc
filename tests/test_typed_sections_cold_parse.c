/* Live OpenCPMD cold-parse verification for typed Cap'n Proto sections.
 *
 * Each scenario runs in an isolated child process with stdout and stderr
 * captured to a temporary log file so every OpenCPMD parser diagnostic is
 * inspected: zero UNKNOWN KEYWORDS, zero ERROR WHILE READING, and zero stopgm
 * aborts. */
#define _DEFAULT_SOURCE
#include "Potentials.capnp.h"
#include "cpmdc.h"
#include "cpmdc_params.h"

#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <setjmp.h>
#include <signal.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cmocka.h>

static const char *g_water_force = NULL;

static capn_text capn_str(const char *s) {
  capn_text t = {s ? (int)strlen(s) : 0, s ? s : "", NULL};
  return t;
}

static unsigned char *read_file(const char *path, size_t *size) {
  FILE *fp = fopen(path, "rb");
  if (!fp)
    return NULL;
  if (fseek(fp, 0, SEEK_END) != 0) {
    fclose(fp);
    return NULL;
  }
  long n = ftell(fp);
  if (n < 0) {
    fclose(fp);
    return NULL;
  }
  rewind(fp);
  unsigned char *buf = (unsigned char *)malloc((size_t)n + 1u);
  if (!buf) {
    fclose(fp);
    return NULL;
  }
  if (n > 0 && fread(buf, 1, (size_t)n, fp) != (size_t)n) {
    free(buf);
    fclose(fp);
    return NULL;
  }
  buf[n] = '\0';
  fclose(fp);
  *size = (size_t)n;
  return buf;
}

static unsigned char *serialize_params(struct capn *arena,
                                       const struct CPMDParams *params,
                                       size_t *size) {
  capn_ptr root = capn_root(arena);
  CPMDParams_ptr ptr = new_CPMDParams(root.seg);
  write_CPMDParams(params, ptr);
  assert_int_equal(capn_setp(root, 0, ptr.p), 0);
  size_t cap = 65536u;
  unsigned char *buf = (unsigned char *)malloc(cap);
  assert_non_null(buf);
  int n = capn_write_mem(arena, buf, cap, 0);
  assert_true(n > 0);
  *size = (size_t)n;
  return buf;
}

struct ChildEvalResult {
  int ok;
  double energy_h;
  char message[512];
};

static char *run_params_in_child(const unsigned char *params_buf,
                                 size_t params_sz,
                                 const unsigned char *force_buf,
                                 size_t force_sz,
                                 struct ChildEvalResult *out) {
  char log_tmpl[] = "cpmdc-typed-parse-XXXXXX";
  int log_fd = mkstemp(log_tmpl);
  assert_true(log_fd >= 0);

  int res_fds[2];
  assert_int_equal(pipe(res_fds), 0);
  fflush(NULL);

  pid_t pid = fork();
  assert_true(pid >= 0);
  if (pid == 0) {
    close(res_fds[0]);
    static const int faults[] = {SIGSEGV, SIGBUS, SIGILL, SIGFPE, SIGABRT};
    for (size_t i = 0; i < sizeof(faults) / sizeof(faults[0]); ++i)
      signal(faults[i], SIG_DFL);
    dup2(log_fd, STDOUT_FILENO);
    dup2(log_fd, STDERR_FILENO);
    close(log_fd);

    struct ChildEvalResult res;
    memset(&res, 0, sizeof(res));
    size_t need =
        cpmdc_potential_result_size_for_force_input(force_buf, force_sz);
    unsigned char *pr = (unsigned char *)malloc(need > 0 ? need : 1u);
    size_t wrote = 0;
    CPMDCResult r = cpmdc_calculate_result(params_buf, params_sz, force_buf,
                                           force_sz, pr, need, &wrote);
    res.ok = r.ok;
    res.energy_h = r.energy_h;
    snprintf(res.message, sizeof(res.message), "%s", r.message);
    free(pr);
    cpmdc_finalize();
    fflush(NULL);

    const unsigned char *p = (const unsigned char *)&res;
    size_t left = sizeof(res);
    int rc = 0;
    while (left > 0) {
      ssize_t w = write(res_fds[1], p, left);
      if (w < 0) {
        if (errno == EINTR)
          continue;
        rc = 1;
        break;
      }
      p += w;
      left -= (size_t)w;
    }
    close(res_fds[1]);
    _exit(rc);
  }

  close(log_fd);
  close(res_fds[1]);
  memset(out, 0, sizeof(*out));
  unsigned char *q = (unsigned char *)out;
  size_t got = 0;
  while (got < sizeof(*out)) {
    ssize_t n = read(res_fds[0], q + got, sizeof(*out) - got);
    if (n < 0) {
      if (errno == EINTR)
        continue;
      break;
    }
    if (n == 0)
      break;
    got += (size_t)n;
  }
  close(res_fds[0]);

  int status = 0;
  while (waitpid(pid, &status, 0) < 0) {
    if (errno != EINTR)
      fail_msg("waitpid failed: %s", strerror(errno));
  }

  size_t log_sz = 0;
  unsigned char *log_bytes = read_file(log_tmpl, &log_sz);
  unlink(log_tmpl);
  assert_non_null(log_bytes);

  if (WIFSIGNALED(status) || !WIFEXITED(status) || WEXITSTATUS(status) != 0 ||
      got != sizeof(*out)) {
    fprintf(stderr, "child failed (status=%d got=%zu/%zu). log:\n%s\n", status,
            got, sizeof(*out), (const char *)log_bytes);
    free(log_bytes);
    fail_msg("%s", "OpenCPMD child aborted during cold parse");
  }
  return (char *)log_bytes;
}

static void assert_clean_parse_log(const char *label, const char *log,
                                   const struct ChildEvalResult *res) {
  if (!res->ok || !isfinite(res->energy_h)) {
    fprintf(stderr, "%s failed: ok=%d e=%.12f msg=%s\n--- log ---\n%s\n", label,
            res->ok, res->energy_h, res->message, log);
    fail_msg("%s evaluation failed: %s", label, res->message);
  }
  const char *bad[] = {
      "UNKNOWN KEYWORDS",
      "ERROR WHILE READING",
      "PROGRAM STOPS IN SUBROUTINE",
      "ONE MUST PROVIDE A FUNCTIONAL",
  };
  for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); ++i) {
    if (strstr(log, bad[i]) != NULL) {
      fprintf(stderr, "%s matched forbidden diagnostic '%s'\n--- log ---\n%s\n",
              label, bad[i], log);
      fail_msg("%s emitted OpenCPMD parser error: %s", label, bad[i]);
    }
  }
}

/* Populate base 4-section BLYP water (30 Ry, Hockney isolated box). */
static void fill_water_base_sections(struct capn_segment *seg,
                                     CPMDInputSection_list secs,
                                     struct CPMDCpmdSection *cpmd_opt,
                                     struct CPMDDftSection *dft_opt,
                                     struct CPMDAtomsSection *atoms_opt) {
  struct CPMDCpmdSection cpmd;
  if (cpmd_opt) {
    cpmd = *cpmd_opt;
  } else {
    memset(&cpmd, 0, sizeof(cpmd));
    cpmd.optimizeWavefunction = 1;
    cpmd.convergenceOrbitals = 1.0e-4;
    cpmd.maxStep = 40;
  }
  {
    CPMDDirective_list dirs = new_CPMDDirective_list(seg, 1);
    struct CPMDDirective d;
    memset(&d, 0, sizeof(d));
    d.keyword = capn_str("CENTER MOLECULE OFF");
    set_CPMDDirective(&d, dirs, 0);
    cpmd.directives = dirs;
  }
  CPMDCpmdSection_ptr cpmd_ptr = new_CPMDCpmdSection(seg);
  write_CPMDCpmdSection(&cpmd, cpmd_ptr);
  struct CPMDInputSection s0;
  memset(&s0, 0, sizeof(s0));
  s0.which = CPMDInputSection_cpmd;
  s0.cpmd = cpmd_ptr;
  set_CPMDInputSection(&s0, secs, 0);

  struct CPMDDftSection dft;
  if (dft_opt) {
    dft = *dft_opt;
  } else {
    memset(&dft, 0, sizeof(dft));
    dft.functional = capn_str("BLYP");
  }
  {
    CPMDDirective_list dirs = new_CPMDDirective_list(seg, 1);
    struct CPMDDirective d;
    memset(&d, 0, sizeof(d));
    d.keyword = capn_str("OLDCODE");
    set_CPMDDirective(&d, dirs, 0);
    dft.directives = dirs;
  }
  CPMDDftSection_ptr dft_ptr = new_CPMDDftSection(seg);
  write_CPMDDftSection(&dft, dft_ptr);
  struct CPMDInputSection s1;
  memset(&s1, 0, sizeof(s1));
  s1.which = CPMDInputSection_dft;
  s1.dft = dft_ptr;
  set_CPMDInputSection(&s1, secs, 1);

  struct CPMDSystemSection sys;
  memset(&sys, 0, sizeof(sys));
  sys.symmetry = 0;
  sys.angstrom = 1;
  sys.cutOffRy = 30.0;
  capn_list64 cell = capn_new_list64(seg, 6);
  const double cvals[6] = {10.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  for (int i = 0; i < 6; ++i) {
    uint64_t bits = 0;
    memcpy(&bits, &cvals[i], sizeof(bits));
    capn_set64(cell, i, bits);
  }
  sys.cell = cell;
  {
    CPMDDirective_list dirs = new_CPMDDirective_list(seg, 1);
    struct CPMDDirective d;
    memset(&d, 0, sizeof(d));
    d.keyword = capn_str("POISSON SOLVER HOCKNEY");
    set_CPMDDirective(&d, dirs, 0);
    sys.directives = dirs;
  }
  CPMDSystemSection_ptr sys_ptr = new_CPMDSystemSection(seg);
  write_CPMDSystemSection(&sys, sys_ptr);
  struct CPMDInputSection s2;
  memset(&s2, 0, sizeof(s2));
  s2.which = CPMDInputSection_system;
  s2.system = sys_ptr;
  set_CPMDInputSection(&s2, secs, 2);

  struct CPMDAtomsSection atoms;
  if (atoms_opt) {
    atoms = *atoms_opt;
  } else {
    memset(&atoms, 0, sizeof(atoms));
  }
  CPMDAtomsPseudopotential_list psps = new_CPMDAtomsPseudopotential_list(seg, 2);
  struct CPMDAtomsPseudopotential p0, p1;
  memset(&p0, 0, sizeof(p0));
  p0.element = capn_str("O");
  p0.path = capn_str("O_MT_BLYP.psp");
  p0.lmax = 1;
  p0.loc = -1;
  p0.skip = -1;
  set_CPMDAtomsPseudopotential(&p0, psps, 0);
  memset(&p1, 0, sizeof(p1));
  p1.element = capn_str("H");
  p1.path = capn_str("H_CVB_BLYP.psp");
  p1.lmax = 0;
  p1.loc = -1;
  p1.skip = -1;
  set_CPMDAtomsPseudopotential(&p1, psps, 1);
  atoms.pseudopotentials = psps;

  CPMDAtomsSection_ptr atoms_ptr = new_CPMDAtomsSection(seg);
  write_CPMDAtomsSection(&atoms, atoms_ptr);
  struct CPMDInputSection s3;
  memset(&s3, 0, sizeof(s3));
  s3.which = CPMDInputSection_atoms;
  s3.atoms = atoms_ptr;
  set_CPMDInputSection(&s3, secs, 3);
}

static void init_water_params(struct CPMDParams *p,
                              CPMDInputSection_list secs) {
  memset(p, 0, sizeof(*p));
  p->functional = capn_str("BLYP");
  p->cutOffRy = 30.0;
  p->charge = 0;
  p->multiplicity = 1;
  p->task = capn_str("gradient");
  p->inputSections = secs;
}

static unsigned char *build_vdw_params(const char *grimme, double s6,
                                       size_t *out_sz) {
  struct capn arena;
  capn_init_malloc(&arena);
  struct capn_segment *seg = capn_root(&arena).seg;
  int nsec = grimme ? 5 : 4;
  CPMDInputSection_list secs = new_CPMDInputSection_list(seg, nsec);
  fill_water_base_sections(seg, secs, NULL, NULL, NULL);
  if (grimme) {
    struct CPMDVdwSection vdw;
    memset(&vdw, 0, sizeof(vdw));
    vdw.empiricalCorrection = 1;
    vdw.grimme = capn_str(grimme);
    vdw.s6 = s6;
    vdw.radius = 1.1; /* wire-compat only; must not be written */
    CPMDVdwSection_ptr vdw_ptr = new_CPMDVdwSection(seg);
    write_CPMDVdwSection(&vdw, vdw_ptr);
    struct CPMDInputSection s4;
    memset(&s4, 0, sizeof(s4));
    s4.which = CPMDInputSection_vdwParams;
    s4.vdwParams = vdw_ptr;
    set_CPMDInputSection(&s4, secs, 4);
  }
  struct CPMDParams params;
  init_water_params(&params, secs);
  unsigned char *buf = serialize_params(&arena, &params, out_sz);
  capn_free(&arena);
  return buf;
}

static int parse_vdw_energy(const char *log, double *out_evdw) {
  const char *p = strstr(log, "VDW ENERGY =");
  if (!p)
    return -1;
  p += strlen("VDW ENERGY =");
  char *end = NULL;
  double val = strtod(p, &end);
  if (end == p || !isfinite(val))
    return -1;
  *out_evdw = val;
  return 0;
}

static void test_vdw_empirical_dispersion_cold_parse(void **state) {
  (void)state;
  size_t force_sz = 0;
  unsigned char *force_buf = read_file(g_water_force, &force_sz);
  assert_non_null(force_buf);

  size_t p_plain_sz = 0, p_d2_sz = 0, p_d3_sz = 0, p_d3bj_sz = 0;
  unsigned char *p_plain = build_vdw_params(NULL, 0.0, &p_plain_sz);
  unsigned char *p_d2 = build_vdw_params("D2", 1.20, &p_d2_sz);
  unsigned char *p_d3 = build_vdw_params("D3", 0.0, &p_d3_sz);
  unsigned char *p_d3bj = build_vdw_params("D3BJ", 0.0, &p_d3bj_sz);

  struct ChildEvalResult r_plain, r_d2, r_d3, r_d3bj;
  double evdw_plain = 0.0, evdw_d2 = 0.0, evdw_d3 = 0.0, evdw_d3bj = 0.0;

  char *log_plain =
      run_params_in_child(p_plain, p_plain_sz, force_buf, force_sz, &r_plain);
  assert_clean_parse_log("plain BLYP", log_plain, &r_plain);
  assert_int_not_equal(parse_vdw_energy(log_plain, &evdw_plain), 0);

  char *log_d2 =
      run_params_in_child(p_d2, p_d2_sz, force_buf, force_sz, &r_d2);
  assert_clean_parse_log("VDW DFT-D2", log_d2, &r_d2);
  assert_non_null(strstr(log_d2, "EMPIRICAL VAN DER WAALS CORRECTION"));
  assert_non_null(strstr(log_d2, "GLOBAL SCALING FACTOR S6 = 1.20"));
  assert_int_equal(parse_vdw_energy(log_d2, &evdw_d2), 0);
  assert_true(evdw_d2 < -1.0e-5);
  assert_true(fabs((r_d2.energy_h - r_plain.energy_h) - evdw_d2) < 1.0e-6);

  char *log_d3 =
      run_params_in_child(p_d3, p_d3_sz, force_buf, force_sz, &r_d3);
  assert_clean_parse_log("VDW DFT-D3", log_d3, &r_d3);
  assert_non_null(strstr(log_d3, "EMPIRICAL VAN DER WAALS CORRECTION"));
  assert_non_null(strstr(log_d3, "FUNCTIONAL= b-lyp"));
  assert_non_null(strstr(log_d3, "VERSION=  3"));
  assert_non_null(strstr(log_d3, "s18=  1.6820"));
  assert_int_equal(parse_vdw_energy(log_d3, &evdw_d3), 0);
  /* Zero-damped BLYP-D3 on an isolated H2O monomer is -9.30e-6 Ha. */
  assert_true(evdw_d3 < -5.0e-6);
  assert_true(fabs((r_d3.energy_h - r_plain.energy_h) - evdw_d3) < 1.0e-6);

  char *log_d3bj =
      run_params_in_child(p_d3bj, p_d3bj_sz, force_buf, force_sz, &r_d3bj);
  assert_clean_parse_log("VDW DFT-D3BJ", log_d3bj, &r_d3bj);
  assert_non_null(strstr(log_d3bj, "EMPIRICAL VAN DER WAALS CORRECTION"));
  assert_non_null(strstr(log_d3bj, "FUNCTIONAL= b-lyp"));
  assert_non_null(strstr(log_d3bj, "VERSION=  4"));
  assert_non_null(strstr(log_d3bj, "s18=  2.6996"));
  assert_int_equal(parse_vdw_energy(log_d3bj, &evdw_d3bj), 0);
  assert_true(evdw_d3bj < -1.0e-4);
  assert_true(fabs((r_d3bj.energy_h - r_plain.energy_h) - evdw_d3bj) < 1.0e-6);
  assert_true(evdw_d3bj < evdw_d3 - 1.0e-4);

  free(log_plain);
  free(log_d2);
  free(log_d3);
  free(log_d3bj);
  free(p_plain);
  free(p_d2);
  free(p_d3);
  free(p_d3bj);
  free(force_buf);
}

static void test_atoms_extras_rattle_and_velocities_cold_parse(void **state) {
  (void)state;
  size_t force_sz = 0;
  unsigned char *force_buf = read_file(g_water_force, &force_sz);
  assert_non_null(force_buf);

  /* Case A: typed CONSTRAINTS (FIX ATOM + FIX STRUCTURE DIST), ISOTOPE,
   * DUMMY ATOMS (TYPE4), CHANGE BONDS, RATTLE (default payload), SHAKE (omitted). */
  {
    struct capn arena;
    capn_init_malloc(&arena);
    struct capn_segment *seg = capn_root(&arena).seg;
    CPMDInputSection_list secs = new_CPMDInputSection_list(seg, 4);

    struct CPMDCpmdSection cpmd;
    memset(&cpmd, 0, sizeof(cpmd));
    cpmd.optimizeWavefunction = 1;
    cpmd.convergenceOrbitals = 1.0e-4;
    cpmd.maxStep = 40;
    cpmd.rattle = 1;
    cpmd.shake = 1; /* wire-compat only; must not be written */

    struct CPMDAtomsSection atoms;
    memset(&atoms, 0, sizeof(atoms));
    CPMDAtomConstraint_list cons = new_CPMDAtomConstraint_list(seg, 2);
    struct CPMDAtomConstraint c0;
    memset(&c0, 0, sizeof(c0));
    c0.kind = capn_str("FIX ATOM");
    capn_list32 a0 = capn_new_list32(seg, 1);
    capn_set32(a0, 0, 1);
    c0.atoms = a0;
    set_CPMDAtomConstraint(&c0, cons, 0);

    struct CPMDAtomConstraint c1;
    memset(&c1, 0, sizeof(c1));
    c1.kind = capn_str("DIST");
    capn_list32 a1 = capn_new_list32(seg, 2);
    capn_set32(a1, 0, 1);
    capn_set32(a1, 1, 2);
    c1.atoms = a1;
    c1.target = 1.81;
    set_CPMDAtomConstraint(&c1, cons, 1);
    atoms.constraints = cons;

    CPMDIsotope_list isos = new_CPMDIsotope_list(seg, 2);
    struct CPMDIsotope iso0, iso1;
    memset(&iso0, 0, sizeof(iso0));
    iso0.element = capn_str("O");
    iso0.mass = 18.0;
    set_CPMDIsotope(&iso0, isos, 0);
    memset(&iso1, 0, sizeof(iso1));
    iso1.element = capn_str("H");
    iso1.mass = 2.0;
    set_CPMDIsotope(&iso1, isos, 1);
    atoms.isotopes = isos;

    CPMDDummyAtom_list dums = new_CPMDDummyAtom_list(seg, 1);
    struct CPMDDummyAtom d0;
    memset(&d0, 0, sizeof(d0));
    d0.type = 4;
    capn_list32 da = capn_new_list32(seg, 2);
    capn_set32(da, 0, 2);
    capn_set32(da, 1, 3);
    d0.atoms = da;
    capn_list64 dw = capn_new_list64(seg, 2);
    double wval = 0.5;
    uint64_t wbits = 0;
    memcpy(&wbits, &wval, sizeof(wbits));
    capn_set64(dw, 0, wbits);
    capn_set64(dw, 1, wbits);
    d0.weights = dw;
    set_CPMDDummyAtom(&d0, dums, 0);
    atoms.dummyAtoms = dums;

    capn_ptr bonds = capn_new_ptr_list(seg, 1);
    capn_set_text(bonds, 0, capn_str("1 2 +1"));
    atoms.changeBonds = bonds;

    fill_water_base_sections(seg, secs, &cpmd, NULL, &atoms);
    struct CPMDParams params;
    init_water_params(&params, secs);
    size_t p_sz = 0;
    unsigned char *p_buf = serialize_params(&arena, &params, &p_sz);
    capn_free(&arena);

    struct ChildEvalResult res;
    char *log = run_params_in_child(p_buf, p_sz, force_buf, force_sz, &res);
    assert_clean_parse_log("ATOMS extras + RATTLE", log, &res);
    free(log);
    free(p_buf);
  }

  /* Case B: rendered deck carrying real coordinates + typed VELOCITIES block
   * parsed directly by OpenCPMD velocitinp. */
  {
    struct capn arena;
    capn_init_malloc(&arena);
    struct capn_segment *seg = capn_root(&arena).seg;
    CPMDInputSection_list secs = new_CPMDInputSection_list(seg, 4);

    struct CPMDAtomsSection atoms;
    memset(&atoms, 0, sizeof(atoms));
    CPMDAtomVelocity_list vels = new_CPMDAtomVelocity_list(seg, 1);
    struct CPMDAtomVelocity v0;
    memset(&v0, 0, sizeof(v0));
    v0.atom = 1;
    capn_list64 vv = capn_new_list64(seg, 3);
    for (int i = 0; i < 3; ++i)
      capn_set64(vv, i, 0);
    v0.velocity = vv;
    set_CPMDAtomVelocity(&v0, vels, 0);
    atoms.velocities = vels;

    fill_water_base_sections(seg, secs, NULL, NULL, &atoms);
    struct CPMDParams params;
    init_water_params(&params, secs);
    size_t p_sz = 0;
    unsigned char *p_buf = serialize_params(&arena, &params, &p_sz);
    capn_free(&arena);

    struct capn parse_arena;
    CPMDParams_ptr root;
    assert_int_equal(cpmdc_params_root(p_buf, p_sz, &parse_arena, &root), 0);
    const double pos[9] = {0.0, 0.0,    0.1173, 0.0, 0.7572,
                           -0.4692, 0.0, -0.7572, -0.4692};
    const int z[3] = {8, 1, 1};
    const double box[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
    char rendered[CPMDC_BLOCKS];
    assert_int_equal(cpmdc_params_render_deck_with_geometry(
                         root, 3, pos, z, box, 1, rendered, sizeof(rendered)),
                     0);
    cpmdc_params_release(&parse_arena);
    free(p_buf);

    assert_non_null(strstr(rendered, " VELOCITIES\n  1 1\n"));
    assert_non_null(strstr(rendered, " END VELOCITIES\n"));

    struct capn deck_arena;
    capn_init_malloc(&deck_arena);
    struct capn_segment *dseg = capn_root(&deck_arena).seg;
    struct CPMDParams dp;
    memset(&dp, 0, sizeof(dp));
    dp.functional = capn_str("BLYP");
    dp.cutOffRy = 30.0;
    dp.multiplicity = 1;
    capn_ptr blocks = capn_new_ptr_list(dseg, 1);
    capn_set_text(blocks, 0, capn_str(rendered));
    dp.inputBlocks = blocks;
    size_t dp_sz = 0;
    unsigned char *dp_buf = serialize_params(&deck_arena, &dp, &dp_sz);
    capn_free(&deck_arena);

    struct ChildEvalResult res;
    char *log = run_params_in_child(dp_buf, dp_sz, force_buf, force_sz, &res);
    assert_clean_parse_log("ATOMS VELOCITIES", log, &res);
    free(log);
    free(dp_buf);
  }

  free(force_buf);
}

static void test_dft_hfx_and_long_tail_sections_cold_parse(void **state) {
  (void)state;
  size_t force_sz = 0;
  unsigned char *force_buf = read_file(g_water_force, &force_sz);
  assert_non_null(force_buf);

  struct capn arena;
  capn_init_malloc(&arena);
  struct capn_segment *seg = capn_root(&arena).seg;
  CPMDInputSection_list secs = new_CPMDInputSection_list(seg, 12);

  struct CPMDDftSection dft;
  memset(&dft, 0, sizeof(dft));
  dft.functional = capn_str("BLYP");
  dft.hfxScreening = capn_str("0.2");
  dft.hfxWfcCutoff = 80.0;
  dft.hfxBlock = 16;
  dft.hfxDistribution = capn_str("BLOCK-CYCLIC");

  fill_water_base_sections(seg, secs, NULL, &dft, NULL);

  /* &PROP */
  struct CPMDPropSection prop;
  memset(&prop, 0, sizeof(prop));
  prop.dipoleMoment = 1;
  capn_list64 cc = capn_new_list64(seg, 3);
  for (int i = 0; i < 3; ++i)
    capn_set64(cc, i, 0);
  prop.cubecenter = cc;
  CPMDPropSection_ptr prop_ptr = new_CPMDPropSection(seg);
  write_CPMDPropSection(&prop, prop_ptr);
  struct CPMDInputSection s4;
  memset(&s4, 0, sizeof(s4));
  s4.which = CPMDInputSection_propParams;
  s4.propParams = prop_ptr;
  set_CPMDInputSection(&s4, secs, 4);

  /* &LINRES */
  struct CPMDLinresSection linres;
  memset(&linres, 0, sizeof(linres));
  linres.convergence = 1.0e-5;
  linres.maxSteps = 50;
  linres.hthrs = 0.5;
  CPMDLinresSection_ptr linres_ptr = new_CPMDLinresSection(seg);
  write_CPMDLinresSection(&linres, linres_ptr);
  struct CPMDInputSection s5;
  memset(&s5, 0, sizeof(s5));
  s5.which = CPMDInputSection_linresParams;
  s5.linresParams = linres_ptr;
  set_CPMDInputSection(&s5, secs, 5);

  /* &TDDFT (convergence wire-compat only) */
  struct CPMDTddftSection tddft;
  memset(&tddft, 0, sizeof(tddft));
  tddft.states = 2;
  tddft.tammDancoff = 1;
  tddft.diagonalizer = capn_str("DAVIDSON");
  tddft.convergence = 1.0e-5;
  CPMDTddftSection_ptr tddft_ptr = new_CPMDTddftSection(seg);
  write_CPMDTddftSection(&tddft, tddft_ptr);
  struct CPMDInputSection s6;
  memset(&s6, 0, sizeof(s6));
  s6.which = CPMDInputSection_tddftParams;
  s6.tddftParams = tddft_ptr;
  set_CPMDInputSection(&s6, secs, 6);

  /* &PIMD */
  struct CPMDPimdSection pimd;
  memset(&pimd, 0, sizeof(pimd));
  pimd.replicas = 1;
  pimd.facmass = 1.0;
  pimd.normalModes = 1;
  CPMDPimdSection_ptr pimd_ptr = new_CPMDPimdSection(seg);
  write_CPMDPimdSection(&pimd, pimd_ptr);
  struct CPMDInputSection s7;
  memset(&s7, 0, sizeof(s7));
  s7.which = CPMDInputSection_pimdParams;
  s7.pimdParams = pimd_ptr;
  set_CPMDInputSection(&s7, secs, 7);

  /* &PATH (nebSpring wire-compat only) */
  struct CPMDPathSection path;
  memset(&path, 0, sizeof(path));
  path.replicaNumber = 1;
  path.nebSpring = 0.5;
  path.factor = 1.0;
  path.nloop = 5;
  CPMDPathSection_ptr path_ptr = new_CPMDPathSection(seg);
  write_CPMDPathSection(&path, path_ptr);
  struct CPMDInputSection s8;
  memset(&s8, 0, sizeof(s8));
  s8.which = CPMDInputSection_pathParams;
  s8.pathParams = path_ptr;
  set_CPMDInputSection(&s8, secs, 8);

  /* &RESP (wire-compat charge fields omitted) */
  struct CPMDRespSection resp;
  memset(&resp, 0, sizeof(resp));
  resp.restraintStrength = 0.0005;
  resp.hyperbolic = 1;
  resp.tightness = 0.1;
  CPMDRespSection_ptr resp_ptr = new_CPMDRespSection(seg);
  write_CPMDRespSection(&resp, resp_ptr);
  struct CPMDInputSection s9;
  memset(&s9, 0, sizeof(s9));
  s9.which = CPMDInputSection_respParams;
  s9.respParams = resp_ptr;
  set_CPMDInputSection(&s9, secs, 9);

  /* &EXTE (externalField wire-compat only) */
  struct CPMDExteSection exte;
  memset(&exte, 0, sizeof(exte));
  capn_list64 ef = capn_new_list64(seg, 3);
  for (int i = 0; i < 3; ++i)
    capn_set64(ef, i, 0);
  exte.externalField = ef;
  CPMDExteSection_ptr exte_ptr = new_CPMDExteSection(seg);
  write_CPMDExteSection(&exte, exte_ptr);
  struct CPMDInputSection s10;
  memset(&s10, 0, sizeof(s10));
  s10.which = CPMDInputSection_exteParams;
  s10.exteParams = exte_ptr;
  set_CPMDInputSection(&s10, secs, 10);

  /* &VECTORS (newOrtho/overlap wire-compat only) */
  struct CPMDVectorsSection vectors;
  memset(&vectors, 0, sizeof(vectors));
  vectors.newOrtho = 1;
  vectors.overlap = 1;
  CPMDVectorsSection_ptr vec_ptr = new_CPMDVectorsSection(seg);
  write_CPMDVectorsSection(&vectors, vec_ptr);
  struct CPMDInputSection s11;
  memset(&s11, 0, sizeof(s11));
  s11.which = CPMDInputSection_vectorsParams;
  s11.vectorsParams = vec_ptr;
  set_CPMDInputSection(&s11, secs, 11);

  struct CPMDParams params;
  init_water_params(&params, secs);
  size_t p_sz = 0;
  unsigned char *p_buf = serialize_params(&arena, &params, &p_sz);
  capn_free(&arena);

  struct ChildEvalResult res;
  char *log = run_params_in_child(p_buf, p_sz, force_buf, force_sz, &res);
  assert_clean_parse_log("DFT HFX + long-tail typed sections", log, &res);
  free(log);
  free(p_buf);
  free(force_buf);
}

int main(int argc, char **argv) {
  if (!cpmdc_available()) {
    fprintf(stderr, "SKIP embed not available\n");
    return 77;
  }
  g_water_force = argc > 1 ? argv[1] : "force_input_water.bin";
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_vdw_empirical_dispersion_cold_parse),
      cmocka_unit_test(test_atoms_extras_rattle_and_velocities_cold_parse),
      cmocka_unit_test(test_dft_hfx_and_long_tail_sections_cold_parse),
  };
  return cmocka_run_group_tests(tests, NULL, NULL);
}
