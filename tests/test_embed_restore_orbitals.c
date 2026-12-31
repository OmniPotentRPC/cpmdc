/**
 * Live OpenCPMD verification of warm orbital restore and cutoff changes on
 * 1 rank and on 2 ranks:
 *   1. Switching cutoff (40 Ry -> 40 Ry warm -> 50 Ry cold) returns ok=1,
 *      runs a cold SCF at 50 Ry, and leaves no LocalError file.
 *   2. A forced shape mismatch inside embed_restore_orbitals on all ranks
 *      returns ok=0 and surfaces the LocalError procedure and message text,
 *      followed by clean cold recovery.
 *   3. On 2 ranks, a forced shape mismatch on rank 1 alone completes without
 *      deadlocking, returns ok=0 and identical LocalError text on every rank,
 *      and recovers cleanly on the next call.
 */
#define _POSIX_C_SOURCE 200809L

#include "cpmdc.h"

#include <dirent.h>
#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

int cpmdc_embed_last_warm_source(void);

#define NATOMS 3
#define N3 (NATOMS * 3)
#define ENERGY_TOL_HA 1e-8

static int g_rank = 0;
static int g_size = 1;
static int g_fail = 0;

static const double k_pos0[N3] = {
    0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692,
};
static const int k_z[NATOMS] = {8, 1, 1};

static void check(int cond, const char *what) {
  if (cond)
    return;
  fprintf(stderr, "rank %d FAIL: %s\n", g_rank, what);
  g_fail = 1;
}

static unsigned char *read_params(const char *path, size_t *size) {
  FILE *fp = path ? fopen(path, "rb") : NULL;
  long len;
  unsigned char *buf;
  if (!fp)
    return NULL;
  if (fseek(fp, 0, SEEK_END) != 0 || (len = ftell(fp)) <= 0 ||
      fseek(fp, 0, SEEK_SET) != 0) {
    fclose(fp);
    return NULL;
  }
  buf = (unsigned char *)malloc((size_t)len);
  if (!buf || fread(buf, 1, (size_t)len, fp) != (size_t)len) {
    free(buf);
    fclose(fp);
    return NULL;
  }
  fclose(fp);
  *size = (size_t)len;
  return buf;
}

static int count_local_error_files(const char *dir) {
  DIR *dp = opendir(dir);
  struct dirent *ent;
  int count = 0;
  if (!dp)
    return -1;
  while ((ent = readdir(dp)) != NULL) {
    if (strncmp(ent->d_name, "LocalError", 10) == 0)
      count++;
  }
  closedir(dp);
  return count;
}

static void remove_local_error_files(const char *dir) {
  DIR *dp = opendir(dir);
  struct dirent *ent;
  char path[1536];
  if (!dp)
    return;
  while ((ent = readdir(dp)) != NULL) {
    if (strncmp(ent->d_name, "LocalError", 10) == 0) {
      int n = snprintf(path, sizeof(path), "%.1024s/%.256s", dir, ent->d_name);
      if (n > 0 && (size_t)n < sizeof(path))
        (void)unlink(path);
    }
  }
  closedir(dp);
}

static void remove_dir_contents(const char *dir) {
  DIR *dp = opendir(dir);
  struct dirent *ent;
  char path[1536];
  if (!dp)
    return;
  while ((ent = readdir(dp)) != NULL) {
    if (strcmp(ent->d_name, ".") == 0 || strcmp(ent->d_name, "..") == 0)
      continue;
    int n = snprintf(path, sizeof(path), "%.1024s/%.256s", dir, ent->d_name);
    if (n > 0 && (size_t)n < sizeof(path))
      (void)unlink(path);
  }
  closedir(dp);
}

static void verify_mismatch_result(CPMDCResult r, const char *label) {
  int *oks = (int *)calloc((size_t)g_size, sizeof(int));
  char *msgs = (char *)calloc((size_t)g_size, 512u);
  check(r.ok == 0, label);
  check(r.energy_h == 0.0, "mismatch failure clears energy");
  check(strncmp(r.message, "CPMD stopgm during embed SCF", 28) == 0,
        "mismatch message keeps stopgm prefix");
  check(strstr(r.message, "embed_restore_orbitals") != NULL,
        "mismatch message names embed_restore_orbitals");
  check(strstr(r.message,
               "saved orbitals do not match c0; call embed_reset_warm_orbitals") !=
            NULL,
        "mismatch message carries LocalError text");
  check(strcmp(cpmdc_last_error(), r.message) == 0,
        "cpmdc_last_error matches result message");
  if (oks && msgs) {
    MPI_Allgather(&r.ok, 1, MPI_INT, oks, 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Allgather(r.message, 512, MPI_CHAR, msgs, 512, MPI_CHAR,
                  MPI_COMM_WORLD);
    for (int i = 0; i < g_size; ++i) {
      check(oks[i] == 0, "every rank reports ok=0");
      check(strcmp(msgs + (size_t)i * 512u, r.message) == 0,
            "every rank reports identical LocalError text");
    }
  }
  free(oks);
  free(msgs);
}

int main(int argc, char **argv) {
  unsigned char *params40 = NULL;
  unsigned char *params50 = NULL;
  size_t size40 = 0;
  size_t size50 = 0;
  char orig_cwd[1024] = "";
  char tmpdir[1024] = "";
  double pos1[N3];
  double forces[N3];
  double e40 = 0.0;
  CPMDCResult r;
  CPMDCSession *s40 = NULL;
  CPMDCSession *s50 = NULL;
  int any_fail = 0;

  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &g_size);
  if (argc < 3) {
    if (g_rank == 0)
      fprintf(stderr, "usage: %s water_40ry.bin water_50ry.bin\n", argv[0]);
    MPI_Finalize();
    return 2;
  }
  params40 = read_params(argv[1], &size40);
  params50 = read_params(argv[2], &size50);
  if (!params40 || !params50) {
    if (g_rank == 0)
      fprintf(stderr, "cannot read parameter files\n");
    free(params40);
    free(params50);
    MPI_Finalize();
    return 2;
  }
  if (!cpmdc_available()) {
    if (g_rank == 0)
      printf("SKIP: libcpmd embed not linked\n");
    free(params40);
    free(params50);
    MPI_Finalize();
    return 77;
  }
  if (getcwd(orig_cwd, sizeof(orig_cwd)) == NULL) {
    check(0, "getcwd failed");
    goto done;
  }
  if (g_rank == 0) {
    const char *base = getenv("TMPDIR");
    if (!base || !base[0])
      base = "/tmp";
    snprintf(tmpdir, sizeof(tmpdir), "%.960s/cpmdc_restore_XXXXXX", base);
    if (mkdtemp(tmpdir) == NULL)
      tmpdir[0] = '\0';
  }
  MPI_Bcast(tmpdir, (int)sizeof(tmpdir), MPI_CHAR, 0, MPI_COMM_WORLD);
  if (tmpdir[0] == '\0' || chdir(tmpdir) != 0) {
    check(0, "cannot create or enter scratch directory");
    goto done;
  }

  memcpy(pos1, k_pos0, sizeof(pos1));
  pos1[0] += 0.01;

  /* 1. Cutoff change: 40 Ry cold -> 40 Ry warm -> 50 Ry cold, zero LocalError. */
  s40 = cpmdc_session_create(params40, size40);
  check(s40 != NULL, "create 40 Ry session");
  r = cpmdc_session_energy_forces(s40, NATOMS, k_pos0, k_z, forces);
  check(r.ok == 1, "40 Ry cold SCF succeeds");
  check(cpmdc_embed_last_warm_source() == -2, "40 Ry first call is cold");
  e40 = r.energy_h;

  r = cpmdc_session_energy_forces(s40, NATOMS, pos1, k_z, forces);
  check(r.ok == 1, "40 Ry warm SCF succeeds");
  check(cpmdc_embed_last_warm_source() == 0, "40 Ry second call is warm");

  s50 = cpmdc_session_create(params50, size50);
  check(s50 != NULL, "create 50 Ry session");
  r = cpmdc_session_energy_forces(s50, NATOMS, k_pos0, k_z, forces);
  check(r.ok == 1, "50 Ry after 40 Ry succeeds");
  check(cpmdc_embed_last_warm_source() == -2, "50 Ry after 40 Ry is cold");
  check(fabs(r.energy_h - e40) > 1e-4, "50 Ry energy differs from 40 Ry");
  MPI_Barrier(MPI_COMM_WORLD);
  check(count_local_error_files(tmpdir) == 0,
        "cutoff change leaves no LocalError file");
  cpmdc_session_destroy(s50);
  cpmdc_session_destroy(s40);
  s50 = NULL;
  s40 = NULL;

  /* 2. Forced shape mismatch on all ranks. */
  s40 = cpmdc_session_create(params40, size40);
  check(s40 != NULL, "recreate 40 Ry session");
  r = cpmdc_session_energy_forces(s40, NATOMS, k_pos0, k_z, forces);
  check(r.ok == 1, "40 Ry cold before all-rank mismatch succeeds");
  check(fabs(r.energy_h - e40) < ENERGY_TOL_HA,
        "40 Ry energy matches after cutoff teardown");

  check(setenv("CPMDC_TEST_FAULT", "restore-orbital-shape", 1) == 0,
        "set all-rank mismatch fault");
  r = cpmdc_session_energy_forces(s40, NATOMS, pos1, k_z, forces);
  (void)unsetenv("CPMDC_TEST_FAULT");
  verify_mismatch_result(r, "all-rank forced shape mismatch returns ok=0");
  cpmdc_session_destroy(s40);
  s40 = NULL;

  s40 = cpmdc_session_create(params40, size40);
  check(s40 != NULL, "recovery session after all-rank mismatch");
  r = cpmdc_session_energy_forces(s40, NATOMS, k_pos0, k_z, forces);
  check(r.ok == 1, "cold recovery after all-rank mismatch succeeds");
  check(cpmdc_embed_last_warm_source() == -2,
        "recovery after all-rank mismatch runs cold");
  check(fabs(r.energy_h - e40) < ENERGY_TOL_HA,
        "cold recovery energy matches reference");
  cpmdc_session_destroy(s40);
  s40 = NULL;

  /* 3. On 2+ ranks, forced shape mismatch on rank 1 only. */
  if (g_size >= 2) {
    MPI_Barrier(MPI_COMM_WORLD);
    if (g_rank == 0)
      remove_local_error_files(tmpdir);
    MPI_Barrier(MPI_COMM_WORLD);
    check(count_local_error_files(tmpdir) == 0,
          "cleared prior LocalError files before rank-1 mismatch");

    s40 = cpmdc_session_create(params40, size40);
    check(s40 != NULL, "create 40 Ry session for rank-1 mismatch");
    r = cpmdc_session_energy_forces(s40, NATOMS, k_pos0, k_z, forces);
    check(r.ok == 1, "40 Ry warm seed before rank-1 mismatch succeeds");

    check(setenv("CPMDC_TEST_FAULT", "restore-orbital-shape-rank1", 1) == 0,
          "set rank-1 mismatch fault");
    r = cpmdc_session_energy_forces(s40, NATOMS, pos1, k_z, forces);
    (void)unsetenv("CPMDC_TEST_FAULT");
    verify_mismatch_result(r, "rank-1 forced shape mismatch returns ok=0");
    cpmdc_session_destroy(s40);
    s40 = NULL;

    s40 = cpmdc_session_create(params40, size40);
    check(s40 != NULL, "recovery session after rank-1 mismatch");
    r = cpmdc_session_energy_forces(s40, NATOMS, k_pos0, k_z, forces);
    check(r.ok == 1, "cold recovery after rank-1 mismatch succeeds");
    check(cpmdc_embed_last_warm_source() == -2,
          "recovery after rank-1 mismatch runs cold");
    check(fabs(r.energy_h - e40) < ENERGY_TOL_HA,
          "cold recovery after rank-1 mismatch matches reference");
    cpmdc_session_destroy(s40);
    s40 = NULL;
  }

done:
  if (s50)
    cpmdc_session_destroy(s50);
  if (s40)
    cpmdc_session_destroy(s40);
  cpmdc_finalize();
  if (orig_cwd[0])
    (void)chdir(orig_cwd);
  MPI_Barrier(MPI_COMM_WORLD);
  if (g_rank == 0 && tmpdir[0]) {
    remove_dir_contents(tmpdir);
    (void)rmdir(tmpdir);
  }
  free(params40);
  free(params50);
  MPI_Allreduce(&g_fail, &any_fail, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (g_rank == 0)
    printf("%s embed restore orbitals (%d rank%s)\n", any_fail ? "FAIL" : "ok",
           g_size, g_size == 1 ? "" : "s");
  MPI_Finalize();
  return any_fail ? 1 : 0;
}
