#include "cpmdc_atoms_extras.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

const char *const cpmdc_atoms_dropped_directives[] = {
    "VELOCITIES",
    "METADYNAMICS",
    NULL,
};

enum line_kind {
  LINE_NONE = 0,
  LINE_SECTION_END,
  LINE_END_BLOCK,
  LINE_CONSTRAINTS,
  LINE_ISOTOPE,
  LINE_DUMMY,
  LINE_CHANGE,
  LINE_CONFIN,
  LINE_CHARGES,
  LINE_MOVIE,
  LINE_DROPPED,
  LINE_GENERATE
};

enum block_kind {
  BLOCK_NONE = 0,
  BLOCK_KEEP,
  BLOCK_KEEP_END,
  BLOCK_DROP,
  BLOCK_SKIP
};

struct grow {
  char *data;
  int len;
  int cap;
};

static int set_err(char *err, int err_cap, const char *msg) {
  if (err && err_cap > 0)
    snprintf(err, (size_t)err_cap, "%s", msg ? msg : "");
  return -1;
}

static char fold(char c) {
  if (c >= 'a' && c <= 'z')
    return (char)(c - 32);
  return c;
}

static int ci_contains(const char *s, int n, const char *lit) {
  int m = (int)strlen(lit);
  int i, k;
  if (m <= 0 || m > n)
    return 0;
  for (i = 0; i + m <= n; ++i) {
    for (k = 0; k < m; ++k) {
      if (fold(s[i + k]) != fold(lit[k]))
        break;
    }
    if (k == m)
      return 1;
  }
  return 0;
}

static int starts_ci(const char *s, int n, const char *lit) {
  int m = (int)strlen(lit);
  int i = 0;
  int k;
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  if (n - i < m)
    return 0;
  for (k = 0; k < m; ++k) {
    if (fold(s[i + k]) != fold(lit[k]))
      return 0;
  }
  if (i + m < n && s[i + m] != ' ' && s[i + m] != '\t')
    return 0;
  return 1;
}

static int is_dropped_name(const char *s, int n) {
  int i;
  for (i = 0; cpmdc_atoms_dropped_directives[i] != NULL; ++i) {
    if (ci_contains(s, n, cpmdc_atoms_dropped_directives[i]))
      return 1;
  }
  /* OpenCPMD also accepts the two-word spelling in ratom. */
  if (ci_contains(s, n, "META") && ci_contains(s, n, "DYNAM"))
    return 1;
  return 0;
}

static int is_comment_line(const char *s, int n) {
  int i = 0;
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  return i < n && s[i] == '!';
}

static int classify_line(const char *s, int n) {
  if (is_comment_line(s, n))
    return LINE_NONE;
  if (starts_ci(s, n, "&END"))
    return LINE_SECTION_END;
  if (starts_ci(s, n, "END") &&
      (is_dropped_name(s, n) || ci_contains(s, n, "CONSTRAINT")))
    return LINE_END_BLOCK;
  if (is_dropped_name(s, n))
    return LINE_DROPPED;
  if (ci_contains(s, n, "CONSTRAINT"))
    return LINE_CONSTRAINTS;
  if (ci_contains(s, n, "ISOTOPE"))
    return LINE_ISOTOPE;
  if (ci_contains(s, n, "DUMMY") && ci_contains(s, n, "ATOM"))
    return LINE_DUMMY;
  if (ci_contains(s, n, "CHANGE") && ci_contains(s, n, "BOND"))
    return LINE_CHANGE;
  if (ci_contains(s, n, "CONFIN") && ci_contains(s, n, "POTENT"))
    return LINE_CONFIN;
  if (ci_contains(s, n, "ATOMIC") && ci_contains(s, n, "CHARGE"))
    return LINE_CHARGES;
  if (ci_contains(s, n, "MOVIE") && ci_contains(s, n, "TYPE"))
    return LINE_MOVIE;
  if (ci_contains(s, n, "GENER") && ci_contains(s, n, "COORD"))
    return LINE_GENERATE;
  return LINE_NONE;
}

static int take_line(const char *deck, int end, int pos, int *lb, int *le) {
  int i = pos;
  *lb = pos;
  while (i < end && deck[i] != '\n' && deck[i] != '\r')
    i++;
  *le = i;
  if (i < end && deck[i] == '\r')
    i++;
  if (i < end && deck[i] == '\n')
    i++;
  return i;
}

/* Section words only at the start of a line. A mid-line or comment
 * "&ATOMS" / "&END" must not bound the keeper. */
static int find_section_line(const char *s, int n, int from, const char *lit) {
  int m = (int)strlen(lit);
  int i = from < 0 ? 0 : from;
  if (m <= 0)
    return -1;
  while (i < n) {
    int lb = 0;
    int le = 0;
    int next = take_line(s, n, i, &lb, &le);
    int col;
    int k;
    if (next <= i)
      break;
    col = lb;
    while (col < le && (s[col] == ' ' || s[col] == '\t'))
      col++;
    if (le - col >= m) {
      for (k = 0; k < m; ++k) {
        if (fold(s[col + k]) != fold(lit[k]))
          break;
      }
      if (k == m && (col + m >= le || s[col + m] == ' ' || s[col + m] == '\t'))
        return col;
    }
    i = next;
  }
  return -1;
}

static int grow_add(struct grow *g, const char *s, int n) {
  int need;
  int cap;
  char *p;
  if (n < 0)
    return -1;
  if (n == 0)
    return 0;
  if (g->len > INT_MAX - n - 1)
    return -1;
  need = g->len + n + 1;
  if (need > g->cap) {
    cap = g->cap > 0 ? g->cap : 64;
    while (cap < need) {
      if (cap > INT_MAX / 2)
        return -1;
      cap *= 2;
    }
    p = (char *)realloc(g->data, (size_t)cap);
    if (!p)
      return -1;
    g->data = p;
    g->cap = cap;
  }
  memcpy(g->data + g->len, s, (size_t)n);
  g->len += n;
  g->data[g->len] = '\0';
  return 0;
}

static int all_digits(const char *s, int n) {
  int i;
  if (n < 1)
    return 0;
  for (i = 0; i < n; ++i) {
    if (s[i] < '0' || s[i] > '9')
      return 0;
  }
  return 1;
}

static int parse_u32(const char *s, int n, int *value) {
  int i;
  int v = 0;
  if (!all_digits(s, n) || n > 9)
    return 0;
  for (i = 0; i < n; ++i)
    v = v * 10 + (s[i] - '0');
  *value = v;
  return 1;
}

static int lone_integer_line(const char *s, int n) {
  int i = 0;
  int start;
  int tokens = 0;
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  if (i >= n)
    return 0;
  start = i;
  while (i < n && s[i] != ' ' && s[i] != '\t')
    i++;
  if (!all_digits(s + start, i - start))
    return 0;
  tokens = 1;
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  if (i < n)
    tokens = 2;
  return tokens == 1;
}

/* Same numeric-token rule as deck_has_real_atoms: three or more numeric
 * tokens, and a '*' or '=' line is never a coordinate line. */
static int is_coord_line(const char *s, int n) {
  int i;
  int ntok = 0;
  if (ci_contains(s, n, "*") || ci_contains(s, n, "="))
    return 0;
  i = 0;
  while (i < n) {
    int digit = 0;
    int ok = 1;
    int j;
    if (s[i] == ' ' || s[i] == '\t' || s[i] == ',') {
      i++;
      continue;
    }
    j = i;
    while (j < n && s[j] != ' ' && s[j] != '\t' && s[j] != ',') {
      if (s[j] >= '0' && s[j] <= '9')
        digit = 1;
      else if (!(s[j] == '.' || s[j] == '+' || s[j] == '-' || s[j] == 'e' ||
                 s[j] == 'E' || s[j] == 'd' || s[j] == 'D'))
        ok = 0;
      j++;
    }
    if (ok && digit)
      ntok++;
    i = j;
  }
  return ntok >= 3;
}

static int line_empty(const char *s, int n) {
  int i;
  for (i = 0; i < n; ++i) {
    if (s[i] != ' ' && s[i] != '\t' && s[i] != '\r')
      return 0;
  }
  return 1;
}

static int starts_star(const char *s, int n) {
  int i = 0;
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  return i < n && s[i] == '*';
}

static int emit_raw(struct grow *g, const char *s, int n) {
  if (grow_add(g, s, n) != 0)
    return -1;
  return grow_add(g, "\n", 1);
}

static int emit_remapped(struct grow *g, const char *s, int n, const int *map,
                         int n_atoms, const char *directive, char *err,
                         int err_cap) {
  int i = 0;
  while (i < n) {
    int start;
    int value;
    int neu;
    char num[16];
    int m;
    if (s[i] == ' ' || s[i] == '\t') {
      if (grow_add(g, s + i, 1) != 0)
        return -1;
      i++;
      continue;
    }
    start = i;
    while (i < n && s[i] != ' ' && s[i] != '\t')
      i++;
    if (all_digits(s + start, i - start) &&
        parse_u32(s + start, i - start, &value)) {
      if (value >= 1 && value <= n_atoms) {
        neu = map[value - 1];
        if (neu < 1) {
          char msg[128];
          snprintf(msg, sizeof(msg),
                   "%s atom index is outside the rebuilt order", directive);
          return set_err(err, err_cap, msg);
        }
        m = snprintf(num, sizeof(num), "%d", neu);
        if (m < 0 || grow_add(g, num, m) != 0)
          return set_err(err, err_cap, "out of memory");
        continue;
      }
        if (value == 0) {
        if (grow_add(g, s + start, i - start) != 0)
          return set_err(err, err_cap, "out of memory");
        continue;
      }
      {
        char msg[128];
        snprintf(msg, sizeof(msg),
                 "%s atom index is outside the rebuilt order", directive);
        return set_err(err, err_cap, msg);
      }
    }
    if (grow_add(g, s + start, i - start) != 0)
      return set_err(err, err_cap, "out of memory");
  }
  if (grow_add(g, "\n", 1) != 0)
    return set_err(err, err_cap, "out of memory");
  return 0;
}

static int build_old_to_new(const int *z, int n_atoms, int *map, char *err,
                            int err_cap) {
  unsigned char seen[121];
  int next = 1;
  int i, j, zz;
  memset(seen, 0, sizeof(seen));
  for (i = 0; i < n_atoms; ++i)
    map[i] = 0;
  for (i = 0; i < n_atoms; ++i) {
    zz = z[i];
    if (zz < 1 || zz > 120)
      return set_err(err, err_cap, "atomic number is outside 1..120");
    if (seen[zz])
      continue;
    seen[zz] = 1;
    for (j = 0; j < n_atoms; ++j) {
      if (z[j] != zz)
        continue;
      map[j] = next++;
    }
  }
  if (next != n_atoms + 1)
    return set_err(err, err_cap, "atomic numbers do not cover the step");
  return 0;
}

static int line_has_digit(const char *s, int n) {
  int i;
  for (i = 0; i < n; ++i) {
    if (s[i] >= '0' && s[i] <= '9')
      return 1;
  }
  return 0;
}

/* The lone integer after a directive is a count. Later lone integers are
 * atom indices. Comments and blank lines do not change that state. */
static int emit_indexed(struct grow *g, const char *s, int n, const int *map,
                        int n_atoms, const char *directive,
                        int *next_lone_is_count, char *err, int err_cap) {
  if (is_comment_line(s, n) || line_empty(s, n))
    return emit_raw(g, s, n) == 0 ? 0 : set_err(err, err_cap, "out of memory");
  if (lone_integer_line(s, n) && *next_lone_is_count) {
    *next_lone_is_count = 0;
    return emit_raw(g, s, n) == 0 ? 0 : set_err(err, err_cap, "out of memory");
  }
  if (emit_remapped(g, s, n, map, n_atoms, directive, err, err_cap) != 0)
    return -1;
  *next_lone_is_count = !line_has_digit(s, n);
  return 0;
}

static int keep_block(struct grow *g, const char *deck, int from, int end,
                      const int *map, int n_atoms, char *err, int err_cap) {
  int pos = from;
  int block = BLOCK_NONE;
  int remap = 0;
  int next_lone_is_count = 0;
  int skip_left = 0;
  int expect_count = 0;
  const char *name = "";
  while (pos < end) {
    int lb = 0;
    int le = 0;
    int next;
    int kind;
    const char *line;
    int n;
    int consumed;
    next = take_line(deck, end, pos, &lb, &le);
    if (next <= pos)
      break;
    line = deck + lb;
    n = le - lb;
    for (;;) {
      kind = classify_line(line, n);
      consumed = 1;
      if (kind == LINE_SECTION_END) {
        pos = end;
        break;
      }
      if (skip_left > 0 && block == BLOCK_NONE) {
        if (kind != LINE_NONE || starts_star(line, n)) {
          skip_left = 0;
          consumed = 0;
          break;
        }
        skip_left--;
        break;
      }
      if (block == BLOCK_DROP || block == BLOCK_SKIP) {
        if (block == BLOCK_DROP && kind == LINE_END_BLOCK &&
            is_dropped_name(line, n)) {
          block = BLOCK_NONE;
          break;
        }
        if (kind != LINE_NONE) {
          block = BLOCK_NONE;
          consumed = 0;
        }
        break;
      }
      if (block == BLOCK_KEEP_END) {
        if (kind == LINE_END_BLOCK && ci_contains(line, n, "CONSTRAINT")) {
          if (emit_raw(g, line, n) != 0)
            return set_err(err, err_cap, "out of memory");
          block = BLOCK_NONE;
          break;
        }
        if (remap) {
          if (emit_indexed(g, line, n, map, n_atoms, name, &next_lone_is_count,
                           err, err_cap) != 0)
            return -1;
        } else if (emit_raw(g, line, n) != 0) {
          return set_err(err, err_cap, "out of memory");
        }
        break;
      }
      if (block == BLOCK_KEEP) {
        if (kind != LINE_NONE) {
          block = BLOCK_NONE;
          consumed = 0;
          break;
        }
        if (remap) {
          if (emit_indexed(g, line, n, map, n_atoms, name, &next_lone_is_count,
                           err, err_cap) != 0)
            return -1;
        } else if (emit_raw(g, line, n) != 0) {
          return set_err(err, err_cap, "out of memory");
        }
        break;
      }
      if (kind == LINE_CONSTRAINTS) {
        if (emit_raw(g, line, n) != 0)
          return set_err(err, err_cap, "out of memory");
        block = BLOCK_KEEP_END;
        remap = 1;
        name = "CONSTRAINTS";
        next_lone_is_count = 1;
        expect_count = 0;
        break;
      }
      if (kind == LINE_ISOTOPE || kind == LINE_CONFIN || kind == LINE_CHARGES ||
          kind == LINE_MOVIE) {
        if (emit_raw(g, line, n) != 0)
          return set_err(err, err_cap, "out of memory");
        block = BLOCK_KEEP;
        remap = 0;
        name = kind == LINE_ISOTOPE ? "ISOTOPE"
               : kind == LINE_CONFIN ? "CONFINEMENT POTENTIAL"
               : kind == LINE_CHARGES ? "ATOMIC CHARGES"
                                      : "MOVIE TYPE";
        expect_count = 0;
        break;
      }
      if (kind == LINE_DUMMY || kind == LINE_CHANGE) {
        if (emit_raw(g, line, n) != 0)
          return set_err(err, err_cap, "out of memory");
        block = BLOCK_KEEP;
        remap = 1;
        name = kind == LINE_DUMMY ? "DUMMY ATOMS" : "CHANGE BONDS";
        next_lone_is_count = 1;
        expect_count = 0;
        break;
      }
      if (kind == LINE_DROPPED) {
        block = BLOCK_DROP;
        expect_count = 0;
        break;
      }
      if (kind == LINE_GENERATE) {
        block = BLOCK_SKIP;
        expect_count = 0;
        break;
      }
      if (kind == LINE_END_BLOCK || is_comment_line(line, n) ||
          starts_star(line, n) || line_empty(line, n)) {
        expect_count = 0;
        break;
      }
      if (ci_contains(line, n, "=")) {
        expect_count = 1;
        break;
      }
      if (expect_count && lone_integer_line(line, n)) {
        int count = 0;
        int i = 0;
        int start;
        while (i < n && (line[i] == ' ' || line[i] == '\t'))
          i++;
        start = i;
        while (i < n && line[i] != ' ' && line[i] != '\t')
          i++;
        if (!parse_u32(line + start, i - start, &count) || count < 0)
          count = 0;
        skip_left = count;
        expect_count = 0;
        break;
      }
      if (is_coord_line(line, n) || lone_integer_line(line, n)) {
        expect_count = 0;
        break;
      }
      expect_count = 0;
      break;
    }
    if (consumed)
      pos = next;
  }
  return 0;
}

int cpmdc_atoms_extras_keep(const char *deck, int deck_len, const int *z,
                            int n_atoms, char *out, int out_cap, int *out_len,
                            char *err, int err_cap) {
  struct grow g;
  int *map = NULL;
  int from;
  int rc;
  memset(&g, 0, sizeof(g));
  if (out_len)
    *out_len = 0;
  if (!deck || deck_len < 0 || n_atoms < 0 || !out_len)
    return set_err(err, err_cap, "invalid atoms extras arguments");
  if (n_atoms > 0 && !z)
    return set_err(err, err_cap, "atomic numbers are missing");
  if (n_atoms > 0) {
    map = (int *)calloc((size_t)n_atoms, sizeof(int));
    if (!map)
      return set_err(err, err_cap, "out of memory");
    if (build_old_to_new(z, n_atoms, map, err, err_cap) != 0) {
      free(map);
      return -1;
    }
  }
  from = 0;
  while (from < deck_len) {
    int at = find_section_line(deck, deck_len, from, "&ATOMS");
    int end;
    if (at < 0)
      break;
    end = find_section_line(deck, deck_len, at + 6, "&END");
    if (end < 0)
      break;
    rc = keep_block(&g, deck, at + 6, end, map, n_atoms, err, err_cap);
    if (rc != 0) {
      free(map);
      free(g.data);
      *out_len = 0;
      return -1;
    }
    from = end + 4;
  }
  free(map);
  if (g.len == 0) {
    if (out && out_cap > 0)
      out[0] = '\0';
    *out_len = 0;
    free(g.data);
    if (err && err_cap > 0)
      err[0] = '\0';
    return 0;
  }
  if (!out || out_cap < g.len + 1) {
    *out_len = g.len;
    free(g.data);
    return set_err(err, err_cap, "atoms extras do not fit");
  }
  memcpy(out, g.data, (size_t)g.len);
  out[g.len] = '\0';
  *out_len = g.len;
  free(g.data);
  if (err && err_cap > 0)
    err[0] = '\0';
  return 0;
}

#define HUBBARD_MAXUATM 150

struct hubbard_spec {
  int z;
  int l;
  double u;
};

static int hubbard_element_z(const char *sym, int len) {
  static const char *const symbols[] = {
      "H",  "HE", "LI", "BE", "B",  "C",  "N",  "O",  "F",  "NE",
      "NA", "MG", "AL", "SI", "P",  "S",  "CL", "AR", "K",  "CA",
      "SC", "TI", "V",  "CR", "MN", "FE", "CO", "NI", "CU", "ZN",
      "GA", "GE", "AS", "SE", "BR", "KR", "RB", "SR", "Y",  "ZR",
      "NB", "MO", "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN",
      "SB", "TE", "I",  "XE", "CS", "BA", "LA", "CE", "PR", "ND",
      "PM", "SM", "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB",
      "LU", "HF", "TA", "W",  "RE", "OS", "IR", "PT", "AU", "HG",
      "TL", "PB", "BI", "PO", "AT", "RN", "FR", "RA", "AC", "TH",
      "PA", "U",  "NP", "PU", "AM", "CM", "BK", "CF", "ES", "FM",
      "MD", "NO", "LR", "RF", "DB", "SG", "BH", "HS", "MT", "DS",
      "RG", "CN", "NH", "FL", "MC", "LV", "TS", "OG",
  };
  char norm[3] = {'\0', '\0', '\0'};
  int used = 0;
  int i;
  if (!sym || len <= 0)
    return -1;
  for (i = 0; i < len; ++i) {
    char c = fold(sym[i]);
    if (c < 'A' || c > 'Z' || used >= 2)
      return -1;
    norm[used++] = c;
  }
  if (used == 0)
    return -1;
  for (i = 0; i < (int)(sizeof(symbols) / sizeof(symbols[0])); ++i) {
    if (strcmp(norm, symbols[i]) == 0)
      return i + 1;
  }
  return -1;
}

static int parse_hubbard_marker(const char *s, int n,
                                struct hubbard_spec *spec, char *err,
                                int err_cap) {
  int i = 0;
  int start;
  int zz;
  int lval = 0;
  char ubuf[64];
  int ulen;
  char *endptr = NULL;
  double uval;
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  if (n - i < 16)
    return set_err(err, err_cap, "malformed !HUBBARD_SPECIES marker");
  i += 16; /* strlen("!HUBBARD_SPECIES") */
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  start = i;
  while (i < n && s[i] != ' ' && s[i] != '\t')
    i++;
  zz = hubbard_element_z(s + start, i - start);
  if (zz < 1)
    return set_err(err, err_cap, "HUBBARD species element is not recognized");
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  start = i;
  while (i < n && s[i] != ' ' && s[i] != '\t')
    i++;
  if (!parse_u32(s + start, i - start, &lval) || lval < 0 || lval > 3)
    return set_err(err, err_cap,
                   "HUBBARD angular momentum l must be in 0..3");
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  start = i;
  while (i < n && s[i] != ' ' && s[i] != '\t')
    i++;
  ulen = i - start;
  if (ulen <= 0 || ulen >= (int)sizeof(ubuf))
    return set_err(err, err_cap, "HUBBARD U value is missing or too long");
  memcpy(ubuf, s + start, (size_t)ulen);
  ubuf[ulen] = '\0';
  uval = strtod(ubuf, &endptr);
  if (!endptr || *endptr != '\0' || !isfinite(uval))
    return set_err(err, err_cap, "HUBBARD U value must be finite");
  while (i < n && (s[i] == ' ' || s[i] == '\t'))
    i++;
  if (i < n)
    return set_err(err, err_cap, "unexpected trailing token on HUBBARD marker");
  spec->z = zz;
  spec->l = lval;
  spec->u = uval;
  return 0;
}

static int parse_nuatm_line(const char *s, int n) {
  int i;
  int val = 0;
  for (i = 0; i + 6 <= n; ++i) {
    if (fold(s[i]) == 'N' && fold(s[i + 1]) == 'U' && fold(s[i + 2]) == 'A' &&
        fold(s[i + 3]) == 'T' && fold(s[i + 4]) == 'M' && s[i + 5] == '=') {
      int j = i + 6;
      int start = j;
      while (j < n && s[j] >= '0' && s[j] <= '9')
        j++;
      if (parse_u32(s + start, j - start, &val) && val >= 0)
        return val;
    }
  }
  return 1;
}

static int fourth_token_nl(const char *s, int n) {
  int i = 0;
  int tok = 0;
  while (i < n) {
    int start;
    while (i < n && (s[i] == ' ' || s[i] == '\t'))
      i++;
    if (i >= n)
      break;
    start = i;
    while (i < n && s[i] != ' ' && s[i] != '\t')
      i++;
    tok++;
    if (tok == 4) {
      int nl = 0;
      if (parse_u32(s + start, i - start, &nl) && nl >= 0)
        return nl;
      return 1;
    }
  }
  return 1;
}

static int emit_expanded_hubbard(struct grow *g,
                                 const struct hubbard_spec *specs, int nspec,
                                 const int *ordered_z, int n_atoms, char *err,
                                 int err_cap) {
  int total = 0;
  int a, e;
  char buf[96];
  int m;
  for (a = 0; a < n_atoms; ++a) {
    for (e = 0; e < nspec; ++e) {
      if (ordered_z[a] == specs[e].z)
        total++;
    }
  }
  if (total > HUBBARD_MAXUATM)
    return set_err(err, err_cap,
                   "HUBBARD expansion exceeds OpenCPMD MAXUATM (150)");
  if (total == 0)
    return 0;
  m = snprintf(buf, sizeof(buf), " HUBBARD NUATM=%d\n", total);
  if (m < 0 || grow_add(g, buf, m) != 0)
    return set_err(err, err_cap, "out of memory");
  for (a = 0; a < n_atoms; ++a) {
    for (e = 0; e < nspec; ++e) {
      if (ordered_z[a] != specs[e].z)
        continue;
      m = snprintf(buf, sizeof(buf), "  %d %.6f 0.0 1\n  0 %d\n", a + 1,
                   specs[e].u, specs[e].l);
      if (m < 0 || grow_add(g, buf, m) != 0)
        return set_err(err, err_cap, "out of memory");
    }
  }
  return 0;
}

static int build_ordered_z(const int *z, int n_atoms, int *ordered_z,
                           char *err, int err_cap) {
  unsigned char seen[121];
  int next = 0;
  int i, j, zz;
  memset(seen, 0, sizeof(seen));
  for (i = 0; i < n_atoms; ++i) {
    zz = z[i];
    if (zz < 1 || zz > 120)
      return set_err(err, err_cap, "atomic number is outside 1..120");
    if (seen[zz])
      continue;
    seen[zz] = 1;
    for (j = 0; j < n_atoms; ++j) {
      if (z[j] == zz)
        ordered_z[next++] = zz;
    }
  }
  if (next != n_atoms)
    return set_err(err, err_cap, "atomic numbers do not cover the step");
  return 0;
}

static int dft_has_hubbard_markers(const char *deck, int start, int end) {
  int pos = start;
  while (pos < end) {
    int lb = 0, le = 0;
    int next = take_line(deck, end, pos, &lb, &le);
    if (next <= pos)
      break;
    if (starts_ci(deck + lb, le - lb, "!HUBBARD_SPECIES"))
      return 1;
    pos = next;
  }
  return 0;
}

static int expand_dft_section(struct grow *g, const char *deck, int sec_start,
                              int sec_end, const int *ordered_z, int n_atoms,
                              char *err, int err_cap) {
  struct hubbard_spec *specs = NULL;
  int nspec = 0;
  int scap = 0;
  int pos = sec_start;
  int emitted = 0;

  while (pos < sec_end) {
    int lb = 0, le = 0;
    int next = take_line(deck, sec_end, pos, &lb, &le);
    if (next <= pos)
      break;
    if (starts_ci(deck + lb, le - lb, "!HUBBARD_SPECIES")) {
      struct hubbard_spec sp;
      if (parse_hubbard_marker(deck + lb, le - lb, &sp, err, err_cap) != 0) {
        free(specs);
        return -1;
      }
      if (nspec >= scap) {
        int newcap = scap > 0 ? scap * 2 : 8;
        struct hubbard_spec *p = (struct hubbard_spec *)realloc(
            specs, (size_t)newcap * sizeof(*specs));
        if (!p) {
          free(specs);
          return set_err(err, err_cap, "out of memory");
        }
        specs = p;
        scap = newcap;
      }
      specs[nspec++] = sp;
    }
    pos = next;
  }

  pos = sec_start;
  while (pos < sec_end) {
    int lb = 0, le = 0;
    int next = take_line(deck, sec_end, pos, &lb, &le);
    const char *line;
    int n;
    if (next <= pos)
      break;
    line = deck + lb;
    n = le - lb;
    if (starts_ci(line, n, "!HUBBARD_SPECIES")) {
      pos = next;
      continue;
    }
    if (!emitted && starts_ci(line, n, "HUBBARD")) {
      int nuatm = parse_nuatm_line(line, n);
      int k;
      pos = next;
      for (k = 0; k < nuatm && pos < sec_end; ++k) {
        int alb = 0, ale = 0;
        int anext = take_line(deck, sec_end, pos, &alb, &ale);
        int nl, s;
        if (anext <= pos)
          break;
        nl = fourth_token_nl(deck + alb, ale - alb);
        pos = anext;
        for (s = 0; s < nl && pos < sec_end; ++s) {
          int slb = 0, sle = 0;
          int snext = take_line(deck, sec_end, pos, &slb, &sle);
          if (snext <= pos)
            break;
          pos = snext;
        }
      }
      if (emit_expanded_hubbard(g, specs, nspec, ordered_z, n_atoms, err,
                                err_cap) != 0) {
        free(specs);
        return -1;
      }
      emitted = 1;
      continue;
    }
    if (grow_add(g, deck + pos, next - pos) != 0) {
      free(specs);
      return set_err(err, err_cap, "out of memory");
    }
    pos = next;
  }

  if (!emitted) {
    if (emit_expanded_hubbard(g, specs, nspec, ordered_z, n_atoms, err,
                              err_cap) != 0) {
      free(specs);
      return -1;
    }
  }
  free(specs);
  return 0;
}

int cpmdc_hubbard_expand(const char *deck, int deck_len, const int *z,
                         int n_atoms, char *out, int out_cap, int *out_len,
                         char *err, int err_cap) {
  int from = 0;
  int has_any = 0;
  struct grow g;
  int *ordered_z = NULL;

  if (out_len)
    *out_len = 0;
  if (!deck || deck_len < 0 || n_atoms < 0 || !out_len)
    return set_err(err, err_cap, "invalid hubbard expand arguments");
  if (n_atoms > 0 && !z)
    return set_err(err, err_cap, "atomic numbers are missing");

  while (from < deck_len) {
    int dft = find_section_line(deck, deck_len, from, "&DFT");
    int end;
    if (dft < 0)
      break;
    end = find_section_line(deck, deck_len, dft + 4, "&END");
    if (end < 0)
      end = deck_len;
    if (dft_has_hubbard_markers(deck, dft + 4, end)) {
      has_any = 1;
      break;
    }
    from = end < deck_len ? end + 4 : deck_len;
  }

  if (!has_any) {
    *out_len = deck_len;
    if (!out || out_cap < deck_len + 1)
      return set_err(err, err_cap, "expanded deck does not fit");
    if (deck_len > 0)
      memcpy(out, deck, (size_t)deck_len);
    out[deck_len] = '\0';
    if (err && err_cap > 0)
      err[0] = '\0';
    return 0;
  }

  if (n_atoms > 0) {
    ordered_z = (int *)calloc((size_t)n_atoms, sizeof(int));
    if (!ordered_z)
      return set_err(err, err_cap, "out of memory");
    if (build_ordered_z(z, n_atoms, ordered_z, err, err_cap) != 0) {
      free(ordered_z);
      return -1;
    }
  }

  memset(&g, 0, sizeof(g));
  from = 0;
  while (from < deck_len) {
    int dft = find_section_line(deck, deck_len, from, "&DFT");
    int lb = 0, le = 0, body_start, end;
    if (dft < 0) {
      if (grow_add(&g, deck + from, deck_len - from) != 0) {
        free(ordered_z);
        free(g.data);
        return set_err(err, err_cap, "out of memory");
      }
      break;
    }
    body_start = take_line(deck, deck_len, dft, &lb, &le);
    end = find_section_line(deck, deck_len, body_start, "&END");
    if (end < 0)
      end = deck_len;
    if (grow_add(&g, deck + from, body_start - from) != 0) {
      free(ordered_z);
      free(g.data);
      return set_err(err, err_cap, "out of memory");
    }
    if (dft_has_hubbard_markers(deck, body_start, end)) {
      if (expand_dft_section(&g, deck, body_start, end, ordered_z, n_atoms,
                             err, err_cap) != 0) {
        free(ordered_z);
        free(g.data);
        *out_len = 0;
        return -1;
      }
    } else {
      if (grow_add(&g, deck + body_start, end - body_start) != 0) {
        free(ordered_z);
        free(g.data);
        return set_err(err, err_cap, "out of memory");
      }
    }
    from = end;
  }

  free(ordered_z);
  *out_len = g.len;
  if (!out || out_cap < g.len + 1) {
    free(g.data);
    return set_err(err, err_cap, "expanded deck does not fit");
  }
  if (g.len > 0)
    memcpy(out, g.data, (size_t)g.len);
  out[g.len] = '\0';
  free(g.data);
  if (err && err_cap > 0)
    err[0] = '\0';
  return 0;
}
