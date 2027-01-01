/* Negative-fixture runner for Meson should_fail tests.
 * Exits 0 when a message is accepted and 1 when cpmdc rejects it cleanly. */
#include "cpmdc.h"
#include "cpmdc_atoms_extras.h"
#include "cpmdc_params.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned char *read_fixture(const char *path, size_t *size) {
  FILE *fp = fopen(path, "rb");
  if (!fp) {
    fprintf(stderr, "cannot open fixture: %s\n", path);
    return NULL;
  }
  if (fseek(fp, 0, SEEK_END) != 0) {
    fclose(fp);
    return NULL;
  }
  long n = ftell(fp);
  if (n <= 0 || n > (16 << 20)) {
    fclose(fp);
    return NULL;
  }
  rewind(fp);
  unsigned char *buf = (unsigned char *)malloc((size_t)n);
  if (!buf) {
    fclose(fp);
    return NULL;
  }
  if (fread(buf, 1, (size_t)n, fp) != (size_t)n) {
    free(buf);
    fclose(fp);
    return NULL;
  }
  fclose(fp);
  *size = (size_t)n;
  return buf;
}

static int run_params_mode(const unsigned char *buf, size_t sz) {
  struct capn arena;
  CPMDParams_ptr root;
  if (cpmdc_params_root(buf, sz, &arena, &root) != 0) {
    fprintf(stderr, "params decode rejected: %s\n",
            cpmdc_params_render_reason());
    return 1;
  }
  char deck[CPMDC_BLOCKS];
  int rc = cpmdc_params_render_input_deck(root, deck, sizeof(deck));
  cpmdc_params_release(&arena);
  if (rc != 0) {
    fprintf(stderr, "params render rejected: %s\n",
            cpmdc_params_render_reason());
    return 1;
  }
  return 0;
}

static int run_atoms_extras_mode(const unsigned char *buf, size_t sz) {
  struct capn arena;
  CPMDParams_ptr root;
  if (cpmdc_params_root(buf, sz, &arena, &root) != 0) {
    fprintf(stderr, "params decode rejected: %s\n",
            cpmdc_params_render_reason());
    return 1;
  }
  char deck[CPMDC_BLOCKS];
  int rc = cpmdc_params_render_input_deck(root, deck, sizeof(deck));
  cpmdc_params_release(&arena);
  if (rc != 0) {
    fprintf(stderr, "params render rejected: %s\n",
            cpmdc_params_render_reason());
    return 1;
  }
  const int z_water[3] = {8, 1, 1};
  char out[CPMDC_BLOCKS];
  char err[256];
  int out_len = 0;
  err[0] = '\0';
  if (cpmdc_atoms_extras_keep(deck, (int)strlen(deck), z_water, 3, out,
                              (int)sizeof(out), &out_len, err,
                              (int)sizeof(err)) != 0) {
    fprintf(stderr, "atoms extras rejected: %s\n", err);
    return 1;
  }
  return 0;
}

static int run_config_mode(const unsigned char *buf, size_t sz) {
  CPMDCSession *session = cpmdc_session_create_from_config(buf, sz);
  if (!session) {
    fprintf(stderr, "config rejected: %s\n", cpmdc_last_error());
    return 1;
  }
  cpmdc_session_destroy(session);
  return 0;
}

int main(int argc, char **argv) {
  if (argc != 3) {
    fprintf(stderr, "usage: %s <--params|--atoms-extras|--config> FILE\n",
            argv[0]);
    return 2;
  }
  size_t sz = 0;
  unsigned char *buf = read_fixture(argv[2], &sz);
  if (!buf) {
    return 2;
  }
  int rc = 2;
  if (strcmp(argv[1], "--params") == 0) {
    rc = run_params_mode(buf, sz);
  } else if (strcmp(argv[1], "--atoms-extras") == 0) {
    rc = run_atoms_extras_mode(buf, sz);
  } else if (strcmp(argv[1], "--config") == 0) {
    rc = run_config_mode(buf, sz);
  } else {
    fprintf(stderr, "unknown mode: %s\n", argv[1]);
  }
  free(buf);
  return rc;
}
