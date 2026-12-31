#include "cpmdc_params.h"
#include "cpmdc_cell_rank.h"
#include "cpmdc_embed_image.h"
#include "cpmdc_xlbomd.h"

_Static_assert(offsetof(CPMDCEnergyComponents, eefield) -
                       offsetof(CPMDCEnergyComponents, etot) ==
                   23 * sizeof(double),
               "energy component doubles are contiguous");
_Static_assert(offsetof(CPMDCChargeIntegrals, csumsabs) -
                       offsetof(CPMDCChargeIntegrals, csumg) ==
                   3 * sizeof(double),
               "charge integrals are contiguous");

#include <ctype.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const capn_text empty_text = {0, "", NULL};

static int pointer_list_len(capn_ptr *ptr) {
  capn_resolve(ptr);
  if (ptr->type == CAPN_NULL)
    return 0;
  if (ptr->type != CAPN_PTR_LIST)
    return -1;
  return ptr->len;
}

static int struct_list_len(capn_ptr *ptr) {
  capn_resolve(ptr);
  if (ptr->type == CAPN_NULL)
    return 0;
  if (ptr->type != CAPN_LIST)
    return -1;
  return ptr->len;
}

static int list64_len(capn_list64 *list) {
  capn_resolve(&list->p);
  if (list->p.type == CAPN_NULL)
    return 0;
  if (list->p.type != CAPN_LIST || list->p.len < 0)
    return -1;
  /* c-capnproto writes an empty list as a void list, whatever its type. */
  if (list->p.len == 0)
    return 0;
  if (list->p.datasz != 8)
    return -1;
  return list->p.len;
}

static int list32_len(capn_list32 *list) {
  capn_resolve(&list->p);
  if (list->p.type == CAPN_NULL)
    return 0;
  if (list->p.type != CAPN_LIST || list->p.len < 0)
    return -1;
  /* c-capnproto writes an empty list as a void list, whatever its type. */
  if (list->p.len == 0)
    return 0;
  if (list->p.datasz != 4)
    return -1;
  return list->p.len;
}

static int text_eq_ci(capn_text text, const char *lit) {
  size_t n = strlen(lit);
  if (text.len != (int)n || !text.str)
    return 0;
  for (size_t i = 0; i < n; ++i) {
    char a = (char)tolower((unsigned char)text.str[i]);
    char b = (char)tolower((unsigned char)lit[i]);
    if (a != b)
      return 0;
  }
  return 1;
}

static int text_starts_ci(capn_text text, const char *prefix) {
  size_t n = strlen(prefix);
  if (text.len < (int)n || !text.str)
    return 0;
  for (size_t i = 0; i < n; ++i) {
    char a = (char)tolower((unsigned char)text.str[i]);
    char b = (char)tolower((unsigned char)prefix[i]);
    if (a != b)
      return 0;
  }
  return 1;
}

static int text_has_word_ci(capn_text text, const char *word) {
  size_t n = strlen(word);
  if (!text.str || text.len < (int)n)
    return 0;
  for (int i = 0; i <= text.len - (int)n; ++i) {
    int before = i == 0 || !isalnum((unsigned char)text.str[i - 1]);
    int after = i + (int)n == text.len ||
                !isalnum((unsigned char)text.str[i + (int)n]);
    if (!before || !after)
      continue;
    int match = 1;
    for (size_t j = 0; j < n; ++j) {
      char a = (char)tolower((unsigned char)text.str[i + (int)j]);
      char b = (char)tolower((unsigned char)word[j]);
      if (a != b) {
        match = 0;
        break;
      }
    }
    if (match)
      return 1;
  }
  return 0;
}

/* Set when an append does not fit. Distinct from a rejected deck field. */
static _Thread_local int g_deck_overflow;
static _Thread_local const char *g_render_reason;
static _Thread_local char g_render_reason_text[192];

const char *cpmdc_params_render_reason(void) {
  return g_render_reason ? g_render_reason : "";
}

/* The CONSTANT CUTOFF of CPMDCScalarOverrides, which the generated &SYSTEM
 * section writes once. */
struct ConstantCutoffRequest {
  double cutoff_ry;
  double height_ry;
  double width_ry;
  int emitted;
};

static struct ConstantCutoffRequest
constant_cutoff_request(const CPMDCScalarOverrides *overrides) {
  struct ConstantCutoffRequest cc = {0.0, 0.0, 0.0, 0};
  if (overrides && overrides->constant_cutoff_ry > 0.0) {
    cc.cutoff_ry = overrides->constant_cutoff_ry;
    cc.height_ry = overrides->constant_cutoff_height_ry;
    cc.width_ry = overrides->constant_cutoff_width_ry;
  }
  return cc;
}

static int constant_cutoff_unplaced(const struct ConstantCutoffRequest *cc) {
  if (cc->cutoff_ry <= 0.0 || cc->emitted)
    return 0;
  g_render_reason = "a constant cutoff needs the &SYSTEM section that cpmdc "
                    "renders; this message gives &SYSTEM as raw text";
  return 1;
}

static int append_fmt(char *dst, size_t dst_size, size_t *used, const char *fmt,
                      ...) {
  if (!dst || !used || *used >= dst_size) {
    g_deck_overflow = 1;
    return -1;
  }
  va_list ap;
  va_start(ap, fmt);
  int n = vsnprintf(dst + *used, dst_size - *used, fmt, ap);
  va_end(ap);
  if (n < 0)
    return -1;
  if ((size_t)n >= dst_size - *used) {
    g_deck_overflow = 1;
    return -1;
  }
  *used += (size_t)n;
  return 0;
}

static int append_text(char *dst, size_t dst_size, size_t *used, const char *s) {
  return append_fmt(dst, dst_size, used, "%s", s ? s : "");
}

static int append_capn_text(char *dst, size_t dst_size, size_t *used,
                            capn_text text) {
  if (!text.str || text.len <= 0)
    return 0;
  /* INT30-C: used + len wraps when used is near SIZE_MAX. One byte stays for NUL. */
  if (*used >= dst_size || (size_t)text.len > dst_size - *used - 1) {
    g_deck_overflow = 1;
    return -1;
  }
  memcpy(dst + *used, text.str, (size_t)text.len);
  *used += (size_t)text.len;
  dst[*used] = '\0';
  return 0;
}

static int append_f64_list_line(char *dst, size_t dst_size, size_t *used,
                                capn_list64 *list, int expected_len) {
  int n = list64_len(list);
  if (n < 0)
    return -1;
  if (n != expected_len)
    return n == 0 ? 0 : -1;
  if (append_text(dst, dst_size, used, "  ") != 0)
    return -1;
  for (int i = 0; i < n; ++i) {
    if (append_fmt(dst, dst_size, used, "%s%.10g", i == 0 ? "" : " ",
                   capn_to_f64(capn_get64(*list, i))) != 0)
      return -1;
  }
  return append_text(dst, dst_size, used, "\n");
}

static int append_i32_list_line(char *dst, size_t dst_size, size_t *used,
                                capn_list32 *list, int expected_len) {
  int n = list32_len(list);
  if (n < 0)
    return -1;
  if (n != expected_len)
    return n == 0 ? 0 : -1;
  if (append_text(dst, dst_size, used, "  ") != 0)
    return -1;
  for (int i = 0; i < n; ++i) {
    if (append_fmt(dst, dst_size, used, "%s%d", i == 0 ? "" : " ",
                   (int)(int32_t)capn_get32(*list, i)) != 0)
      return -1;
  }
  return append_text(dst, dst_size, used, "\n");
}

static int append_i32_list_inline(char *dst, size_t dst_size, size_t *used,
                                  capn_list32 *list) {
  int n = list32_len(list);
  if (n < 0)
    return -1;
  for (int i = 0; i < n; ++i) {
    if (append_fmt(dst, dst_size, used, "%s%d", i == 0 ? "" : " ",
                   (int)capn_get32(*list, i)) != 0)
      return -1;
  }
  return 0;
}

static int append_f64_list_inline(char *dst, size_t dst_size, size_t *used,
                                  capn_list64 *list) {
  int n = list64_len(list);
  if (n < 0)
    return -1;
  for (int i = 0; i < n; ++i) {
    if (append_fmt(dst, dst_size, used, "%s%.6f", i == 0 ? "" : " ",
                   capn_to_f64(capn_get64(*list, i))) != 0)
      return -1;
  }
  return 0;
}

static int append_slice(char *dst, size_t dst_size, size_t *used,
                        const char *s, size_t len) {
  if (!s || len == 0)
    return 0;
  /* INT30-C: used + len wraps when used is near SIZE_MAX. One byte stays for NUL. */
  if (*used >= dst_size || len > dst_size - *used - 1)
    return -1;
  memcpy(dst + *used, s, len);
  *used += len;
  dst[*used] = '\0';
  return 0;
}

static int append_directives(char *dst, size_t dst_size, size_t *used,
                             CPMDDirective_list directives) {
  int n = struct_list_len(&directives.p);
  if (n < 0)
    return -1;
  for (int i = 0; i < n; ++i) {
    struct CPMDDirective d;
    get_CPMDDirective(&d, directives, i);
    if (append_text(dst, dst_size, used, " ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, d.keyword) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    int na = pointer_list_len(&d.args);
    if (na < 0)
      return -1;
    for (int j = 0; j < na; ++j) {
      capn_text arg = capn_get_text(d.args, j, empty_text);
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, arg) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  return 0;
}

#define CPMDC_MAX_SET_DIRECTIVES 128

/** Parsed `SECTION.KEYWORD` directive waiting to merge into rendered output. */
struct RenderSetDirective {
  /** Section name slice from the set key. */
  const char *section;
  /** Byte length of `section`. */
  size_t section_len;
  /** Keyword name slice from the set key. */
  const char *keyword;
  /** Byte length of `keyword`. */
  size_t keyword_len;
  /** Optional directive value emitted on the following deck line. */
  capn_text value;
  /** Non-zero once the directive has been emitted. */
  int rendered;
};

/** Bounded collection of parsed set directives. */
struct RenderSetList {
  /** Parsed directives in input order. */
  struct RenderSetDirective items[CPMDC_MAX_SET_DIRECTIVES];
  /** Number of valid entries in `items`. */
  int len;
};

static int ascii_upper(int c) {
  if (c >= 'a' && c <= 'z')
    return c - 'a' + 'A';
  return c;
}

static int section_name_equals(const struct RenderSetDirective *set,
                               const char *name) {
  size_t name_len = strlen(name);
  if (set->section_len != name_len)
    return 0;
  for (size_t i = 0; i < name_len; ++i) {
    if (ascii_upper((unsigned char)set->section[i]) !=
        ascii_upper((unsigned char)name[i]))
      return 0;
  }
  return 1;
}

static int set_sections_equal(const struct RenderSetDirective *a,
                              const struct RenderSetDirective *b) {
  if (a->section_len != b->section_len)
    return 0;
  for (size_t i = 0; i < a->section_len; ++i) {
    if (ascii_upper((unsigned char)a->section[i]) !=
        ascii_upper((unsigned char)b->section[i]))
      return 0;
  }
  return 1;
}

static int slice_starts_ci(const char *text, size_t text_len,
                           const char *prefix) {
  size_t prefix_len = strlen(prefix);
  if (!text || text_len < prefix_len)
    return 0;
  for (size_t i = 0; i < prefix_len; ++i) {
    if (ascii_upper((unsigned char)text[i]) !=
        ascii_upper((unsigned char)prefix[i]))
      return 0;
  }
  return 1;
}

static int init_render_set(struct RenderSetDirective *out,
                           const struct CPMDSetDirective *set) {
  if (!set->key.str || set->key.len <= 2)
    return -1;
  const char *dot = memchr(set->key.str, '.', (size_t)set->key.len);
  if (!dot || dot == set->key.str ||
      dot == set->key.str + (size_t)set->key.len - 1)
    return -1;
  out->section = set->key.str;
  out->section_len = (size_t)(dot - set->key.str);
  out->keyword = dot + 1;
  out->keyword_len = (size_t)set->key.len - out->section_len - 1u;
  out->value = set->value;
  out->rendered = 0;
  return 0;
}

static int collect_set_directives(CPMDInputSection_list sections,
                                  struct RenderSetList *sets) {
  int nsec = struct_list_len(&sections.p);
  if (nsec < 0)
    return -1;
  sets->len = 0;
  for (int i = 0; i < nsec; ++i) {
    struct CPMDInputSection sec;
    get_CPMDInputSection(&sec, sections, i);
    if (sec.which != CPMDInputSection_set)
      continue;
    if (sets->len >= CPMDC_MAX_SET_DIRECTIVES)
      return -1;
    struct CPMDSetDirective body;
    read_CPMDSetDirective(&body, sec.set);
    if (init_render_set(&sets->items[sets->len], &body) != 0)
      return -1;
    ++sets->len;
  }
  return 0;
}

static int set_directives_have_prefix(struct RenderSetList *sets,
                                      const char *section,
                                      const char *prefix) {
  if (!sets)
    return 0;
  for (int i = 0; i < sets->len; ++i) {
    if (sets->items[i].rendered ||
        !section_name_equals(&sets->items[i], section))
      continue;
    if (slice_starts_ci(sets->items[i].keyword, sets->items[i].keyword_len,
                        prefix))
      return 1;
  }
  return 0;
}

static int append_set_payload(char *dst, size_t dst_size, size_t *used,
                              const struct RenderSetDirective *set) {
  if (append_text(dst, dst_size, used, " ") != 0)
    return -1;
  if (append_slice(dst, dst_size, used, set->keyword, set->keyword_len) != 0)
    return -1;
  if (append_text(dst, dst_size, used, "\n") != 0)
    return -1;
  if (set->value.str && set->value.len > 0) {
    if (append_text(dst, dst_size, used, "  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, set->value) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  return 0;
}

static int append_set_directives_for_section(char *dst, size_t dst_size,
                                             size_t *used,
                                             struct RenderSetList *sets,
                                             const char *section) {
  if (!sets)
    return 0;
  for (int i = 0; i < sets->len; ++i) {
    if (sets->items[i].rendered || !section_name_equals(&sets->items[i], section))
      continue;
    if (append_set_payload(dst, dst_size, used, &sets->items[i]) != 0)
      return -1;
    sets->items[i].rendered = 1;
  }
  return 0;
}

static capn_text selected_file_path(const struct CPMDParams *view) {
  if (view->permanentDir.str && view->permanentDir.len > 0)
    return view->permanentDir;
  if (view->scratchDir.str && view->scratchDir.len > 0)
    return view->scratchDir;
  return empty_text;
}

int cpmdc_params_copy_output_dir(const void *params_capnp,
                                 size_t params_capnp_size_bytes, char *dst,
                                 size_t dst_cap) {
  struct capn arena;
  CPMDParams_ptr root;
  struct CPMDParams view;
  capn_text path;
  size_t n;
  if (!dst || dst_cap == 0)
    return -1;
  dst[0] = '\0';
  if (cpmdc_params_root(params_capnp, params_capnp_size_bytes, &arena, &root) !=
      0)
    return -1;
  read_CPMDParams(&view, root);
  path = selected_file_path(&view);
  if (path.str && path.len > 0) {
    n = (size_t)path.len;
    if (n >= dst_cap)
      n = dst_cap - 1;
    memcpy(dst, path.str, n);
    dst[n] = '\0';
  }
  cpmdc_params_release(&arena);
  return 0;
}

int cpmdc_params_wants_polarizability(const void *params_capnp,
                                      size_t params_capnp_size_bytes) {
  struct capn arena;
  CPMDParams_ptr root;
  struct CPMDParams view;
  int wanted = 0;
  if (cpmdc_params_root(params_capnp, params_capnp_size_bytes, &arena, &root) !=
      0)
    return 0;
  read_CPMDParams(&view, root);
  int nsec = struct_list_len(&view.inputSections.p);
  for (int i = 0; i < nsec && !wanted; ++i) {
    struct CPMDInputSection sec;
    get_CPMDInputSection(&sec, view.inputSections, i);
    if (sec.which == CPMDInputSection_propParams) {
      struct CPMDPropSection prop;
      read_CPMDPropSection(&prop, sec.propParams);
      wanted = prop.polarizability != 0;
    }
  }
  cpmdc_params_release(&arena);
  return wanted;
}

static int append_file_path_directive(char *dst, size_t dst_size, size_t *used,
                                      capn_text path) {
  if (!path.str || path.len <= 0)
    return 0;
  if (append_text(dst, dst_size, used, " FILEPATH\n  ") != 0)
    return -1;
  if (append_capn_text(dst, dst_size, used, path) != 0)
    return -1;
  if (path.str[path.len - 1] != '/') {
    if (append_text(dst, dst_size, used, "/") != 0)
      return -1;
  }
  return append_text(dst, dst_size, used, "\n");
}

static int append_text_keyword_arg(char *dst, size_t dst_size, size_t *used,
                                   const char *keyword, capn_text value) {
  if (!value.str || value.len <= 0)
    return 0;
  if (append_text(dst, dst_size, used, " ") != 0)
    return -1;
  if (append_text(dst, dst_size, used, keyword) != 0)
    return -1;
  if (append_text(dst, dst_size, used, " ") != 0)
    return -1;
  if (append_capn_text(dst, dst_size, used, value) != 0)
    return -1;
  return append_text(dst, dst_size, used, "\n");
}

static int render_remaining_set_sections(char *dst, size_t dst_size,
                                         size_t *used,
                                         struct RenderSetList *sets) {
  if (!sets)
    return 0;
  for (int i = 0; i < sets->len; ++i) {
    if (sets->items[i].rendered)
      continue;
    if (append_text(dst, dst_size, used, "&") != 0)
      return -1;
    if (append_slice(dst, dst_size, used, sets->items[i].section,
                     sets->items[i].section_len) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    for (int j = i; j < sets->len; ++j) {
      if (sets->items[j].rendered ||
          !set_sections_equal(&sets->items[i], &sets->items[j]))
        continue;
      if (append_set_payload(dst, dst_size, used, &sets->items[j]) != 0)
        return -1;
      sets->items[j].rendered = 1;
    }
    if (append_text(dst, dst_size, used, "&END\n\n") != 0)
      return -1;
  }
  return 0;
}

static int directives_have_prefix(CPMDDirective_list directives,
                                  const char *prefix) {
  int n = struct_list_len(&directives.p);
  if (n < 0)
    return -1;
  for (int i = 0; i < n; ++i) {
    struct CPMDDirective d;
    get_CPMDDirective(&d, directives, i);
    if (text_starts_ci(d.keyword, prefix))
      return 1;
  }
  return 0;
}

static int append_cpmd_cell(char *dst, size_t dst_size, size_t *used,
                            const double *cell, int ncell, int absolute,
                            int degree, int vectors, int vector_rows) {
  if (ncell != 6 && ncell != 9)
    return 0;
  if (vectors && ncell != 9)
    return -1;
  if (vectors && (absolute || degree))
    return -1;
  if (append_text(dst, dst_size, used, " CELL") != 0)
    return -1;
  if (vectors && append_text(dst, dst_size, used, " VECTORS") != 0)
    return -1;
  if (absolute && append_text(dst, dst_size, used, " ABSOLUTE") != 0)
    return -1;
  if (degree && append_text(dst, dst_size, used, " DEGREE") != 0)
    return -1;
  if (append_text(dst, dst_size, used, "\n ") != 0)
    return -1;
  if (ncell == 6) {
    double a = cell[0];
    double b = cell[1];
    double c = cell[2];
    double ab = cell[3];
    double ac = cell[4];
    double bc = cell[5];
    if (!absolute && !degree &&
        (fabs(ab) > 1.0 || fabs(ac) > 1.0 || fabs(bc) > 1.0)) {
      const double deg = 3.14159265358979323846 / 180.0;
      if (a != 0.0) {
        b /= a;
        c /= a;
      }
      ab = cos(ab * deg);
      ac = cos(ac * deg);
      bc = cos(bc * deg);
    }
    return append_fmt(dst, dst_size, used, " %.17g %.17g %.17g %.17g %.17g %.17g\n",
                      a, b, c, ab, ac, bc);
  }
  /* Typed lists use one record; geometry overrides use three vector rows. */
  if (vectors && vector_rows) {
    for (int row = 0; row < 3; ++row) {
      if (append_fmt(dst, dst_size, used, " %.17g %.17g %.17g\n",
                     cell[3 * row], cell[3 * row + 1], cell[3 * row + 2]) != 0)
        return -1;
    }
    return 0;
  }
  if (!vectors && cell[1] == 0.0 && cell[2] == 0.0 && cell[3] == 0.0 &&
      cell[5] == 0.0 && cell[6] == 0.0 && cell[7] == 0.0 &&
      cell[0] != 0.0) {
    return append_fmt(dst, dst_size, used, " %.17g %.17g %.17g 0 0 0\n",
                      cell[0], cell[4] / cell[0], cell[8] / cell[0]);
  }
  for (int i = 0; i < ncell; ++i) {
    if (append_fmt(dst, dst_size, used, " %.17g", cell[i]) != 0)
      return -1;
  }
  return append_text(dst, dst_size, used, "\n");
}

static int append_kpoints_block_options(char *dst, size_t dst_size,
                                        size_t *used,
                                        struct CPMDSystemSection *sys) {
  int has_block_option = sys->kpointsBlockAll || sys->kpointsBlockCalculated ||
                         sys->kpointsBlockNoSwap;
  if (sys->kpointsBlock < 0)
    return -1;
  if (sys->kpointsBlock == 0 && has_block_option)
    return -1;
  if (sys->kpointsBlockAll && sys->kpointsBlockCalculated)
    return -1;
  if (sys->kpointsBlock > 0 &&
      append_fmt(dst, dst_size, used, " BLOCK=%d", sys->kpointsBlock) != 0)
    return -1;
  if (sys->kpointsBlockAll && append_text(dst, dst_size, used, " ALL") != 0)
    return -1;
  if (sys->kpointsBlockCalculated &&
      append_text(dst, dst_size, used, " CALCULATED") != 0)
    return -1;
  if (sys->kpointsBlockNoSwap &&
      append_text(dst, dst_size, used, " NOSWAP") != 0)
    return -1;
  return 0;
}

static int cell_is_diagonal(const double *c) {
  return c[1] == 0.0 && c[2] == 0.0 && c[3] == 0.0 && c[5] == 0.0 &&
         c[6] == 0.0 && c[7] == 0.0;
}

/* 0 keeps an isolated deck. 1 is cubic, 8 orthorhombic.
   -2 is a tilted cell: CELL VECTORS and no SYMMETRY line.
   The cubic test matches OpenCPMD's 1e-5 check on b/a and c/a. */
static int periodic_symmetry_from_cell(const double *cell, int ncell) {
  double b_over_a;
  double c_over_a;
  if (!cell || ncell != 9)
    return 0;
  int state = cpmdc_cell_rank3_state(cell);
  if (state == CPMDC_CELL_ZERO)
    return 0;
  if (state != CPMDC_CELL_FULL_RANK)
    return -3;
  if (!cell_is_diagonal(cell) || cell[0] == 0.0)
    return -2;
  b_over_a = cell[4] / cell[0];
  c_over_a = cell[8] / cell[0];
  if (fabs(b_over_a - 1.0) + fabs(c_over_a - 1.0) < 1e-5)
    return 1;
  return 8;
}

/* A set directive that names an isolated system keeps symmetry 0. */
static int caller_asked_isolated(struct RenderSetList *sets) {
  if (!sets)
    return 0;
  if (set_directives_have_prefix(sets, "SYSTEM", "POISSON SOLVER") == 1)
    return 1;
  if (set_directives_have_prefix(sets, "SYSTEM", "CLUSTER") == 1)
    return 1;
  if (set_directives_have_prefix(sets, "SYSTEM", "ISOLATED") == 1)
    return 1;
  return 0;
}

/* Hybrid functionals whose exact exchange CPMD evaluates without a range
 * separation. HF_INIT has no Hockney Green's function for that exchange in
 * an isolated cell and stops, so those decks get another Poisson solver. */
static int functional_needs_cluster_hfx(const char *name, size_t len) {
  static const char *const hybrids[] = {"PBE0", "B3LYP", "X3LYP", "B1LYP"};
  char up[64];
  if (!name || len == 0 || len >= sizeof(up))
    return 0;
  for (size_t i = 0; i < len; ++i)
    up[i] = (char)toupper((unsigned char)name[i]);
  up[len] = '\0';
  if (strncmp(up, "HYB_", 4) == 0)
    return 1;
  for (size_t i = 0; i < sizeof(hybrids) / sizeof(hybrids[0]); ++i) {
    if (strstr(up, hybrids[i]) != NULL)
      return 1;
  }
  return 0;
}

/* Schema defaults of the scalars a deck and the recorded configuration both
 * carry. CPMDParams and its &SYSTEM and &DFT sections store a default as an
 * absent field, so a value equal to its default reads as unset. */
#define CPMDC_DEFAULT_FUNCTIONAL "BLYP"
#define CPMDC_DEFAULT_CUTOFF_RY 70.0

struct ResolvedScalars {
  const char *functional;
  double cutoff_ry;
  int charge;
  int multiplicity;
  CPMDCTypedScalars typed;
};

static int system_charge_is_explicit(const struct CPMDSystemSection *sys) {
  return sys->hasCharge || sys->charge != 0;
}

static int typed_functional(capn_text text) {
  if (!text.str || text.len <= 0)
    return 0;
  return !(text.len == (int)sizeof(CPMDC_DEFAULT_FUNCTIONAL) - 1 &&
           memcmp(text.str, CPMDC_DEFAULT_FUNCTIONAL, (size_t)text.len) == 0);
}

static int typed_cutoff(double cutoff_ry) {
  return cutoff_ry > 0.0 && cutoff_ry != CPMDC_DEFAULT_CUTOFF_RY;
}

/* The functional, cutoff, charge, and multiplicity lines cpmdc writes. A
 * value that a typed field sets beats the overlay, the overlay beats a
 * schema default, and a typed &SYSTEM or &DFT section beats the top-level
 * field. A typed field sets a value when it differs from the schema default
 * (functional BLYP, cutoff 70 Ry, charge 0 with hasCharge false,
 * multiplicity 1). Zero charge with hasCharge true is explicit. The deck
 * renderers and the recorded configuration both read this result. Raw,
 * generic, and set sections, inputBlocks, and section directives are not
 * read here; the overlay merge rejects a set overlay scalar next to one,
 * render_dft_section() rejects a second FUNCTIONAL, and
 * render_system_section() rejects a second CUTOFF, CHARGE, or MULTIPLICITY
 * whether that value is the schema default or not. The overlay cutoff is in
 * Ry. */
static int resolve_scalars(struct CPMDParams *view,
                           const CPMDCScalarOverrides *overrides,
                           struct ResolvedScalars *out) {
  memset(out, 0, sizeof(*out));
  int nsec = struct_list_len(&view->inputSections.p);
  if (nsec < 0)
    return -1;

  capn_text functional = {0, NULL, NULL};
  double cutoff_ry = 0.0;
  int charge = 0;
  int multiplicity = 0;
  if (typed_functional(view->functional)) {
    functional = view->functional;
    out->typed.functional = 1;
  }
  if (typed_cutoff(view->cutOffRy)) {
    cutoff_ry = view->cutOffRy;
    out->typed.cutoff = 1;
  }
  if (view->hasCharge || view->charge != 0) {
    charge = view->charge;
    out->typed.charge = 1;
  }
  if (view->multiplicity > 1) {
    multiplicity = view->multiplicity;
    out->typed.multiplicity = 1;
  }
  for (int i = 0; i < nsec; ++i) {
    struct CPMDInputSection sec;
    get_CPMDInputSection(&sec, view->inputSections, i);
    if (sec.which == CPMDInputSection_system) {
      struct CPMDSystemSection body;
      read_CPMDSystemSection(&body, sec.system);
      if (typed_cutoff(body.cutOffRy)) {
        cutoff_ry = body.cutOffRy;
        out->typed.cutoff = 1;
      }
      if (system_charge_is_explicit(&body)) {
        charge = body.charge;
        out->typed.charge = 1;
      }
      if (body.multiplicity > 1) {
        multiplicity = body.multiplicity;
        out->typed.multiplicity = 1;
      }
    } else if (sec.which == CPMDInputSection_dft) {
      struct CPMDDftSection body;
      read_CPMDDftSection(&body, sec.dft);
      if (typed_functional(body.functional)) {
        functional = body.functional;
        out->typed.functional = 1;
      }
    }
  }

  if (out->typed.functional)
    out->functional = functional.str;
  else if (overrides && overrides->functional && overrides->functional[0])
    out->functional = overrides->functional;
  else
    out->functional = CPMDC_DEFAULT_FUNCTIONAL;

  if (out->typed.cutoff)
    out->cutoff_ry = cutoff_ry;
  else if (overrides && overrides->cutoff_ry > 0.0)
    out->cutoff_ry = overrides->cutoff_ry;
  else
    out->cutoff_ry = CPMDC_DEFAULT_CUTOFF_RY;

  if (out->typed.charge)
    out->charge = charge;
  else if (overrides && overrides->has_charge)
    out->charge = overrides->charge;
  else
    out->charge = 0;

  if (out->typed.multiplicity)
    out->multiplicity = multiplicity;
  else if (overrides && overrides->has_multiplicity)
    out->multiplicity = overrides->multiplicity;
  else
    out->multiplicity = 1;
  return 0;
}

static int typed_lsd(struct CPMDParams *view) {
  int nsec = struct_list_len(&view->inputSections.p);
  for (int i = 0; i < nsec; ++i) {
    struct CPMDInputSection sec;
    get_CPMDInputSection(&sec, view->inputSections, i);
    if (sec.which == CPMDInputSection_dft) {
      struct CPMDDftSection body;
      read_CPMDDftSection(&body, sec.dft);
      if (body.lsd)
        return 1;
    } else if (sec.which == CPMDInputSection_cpmd) {
      struct CPMDCpmdSection body;
      read_CPMDCpmdSection(&body, sec.cpmd);
      if (body.lsd)
        return 1;
    }
  }
  return 0;
}

/* The value of the MULTIPLICITY line, or 0 for no line. Multiplicity 1 is the
 * schema default of a typed field, so it reads as unset and has no line. An
 * overlay can ask for a singlet. CPMD would run an LSD deck with an odd
 * electron count and no line as a doublet, so that deck states the singlet
 * and the count is checked against it. CPMD refuses the line without LSD. */
static int multiplicity_line(struct CPMDParams *view,
                             const CPMDCScalarOverrides *overrides,
                             const struct ResolvedScalars *scalars) {
  if (scalars->multiplicity > 1)
    return scalars->multiplicity;
  return !scalars->typed.multiplicity && overrides &&
                 overrides->has_multiplicity && typed_lsd(view)
             ? 1
             : 0;
}

static int deck_needs_cluster_hfx(const char *functional) {
  return functional &&
         functional_needs_cluster_hfx(functional, strlen(functional));
}

/* The same prefix test render_dft_section() uses for FUNCTIONAL. A typed
 * directive or a SYSTEM.<keyword> set directive is an error whether the
 * resolved scalar is the schema default or not. */
static int reject_system_scalar_directive(struct CPMDSystemSection *sys,
                                          struct RenderSetList *sets,
                                          const char *keyword,
                                          const char *typed_reason,
                                          const char *set_reason) {
  int has = directives_have_prefix(sys->directives, keyword);
  if (has < 0)
    return -1;
  if (has) {
    g_render_reason = typed_reason;
    return -1;
  }
  if (set_directives_have_prefix(sets, "SYSTEM", keyword)) {
    g_render_reason = set_reason;
    return -1;
  }
  return 0;
}

static int render_system_section_with_cell(
    char *dst, size_t dst_size, size_t *used, struct CPMDSystemSection *sys,
    double default_cutoff, int default_charge, const double *cell_override,
    int override_ncell, int cluster_hfx, struct RenderSetList *sets, int emit_symmetry,
    int force_vectors, struct ConstantCutoffRequest *cc) {
  /* CUTOFF, CHARGE, and MULTIPLICITY below are the resolved scalars the
   * configuration records. CUTOFF is written on every deck, including the
   * default 70 Ry. CHARGE is written only when it is not 0, and MULTIPLICITY
   * as multiplicity_line() says. An omitted line is the schema default
   * (charge 0, multiplicity 1). A directive for one of those keywords is
   * rejected in either case. When the line is written, the directive would
   * be a second value. When the line is omitted, the directive would put a
   * value in the deck that the recorded configuration does not carry. There
   * is no fallback that keeps one and drops the other. */
  if (reject_system_scalar_directive(
          sys, sets, "CUTOFF",
          "a CUTOFF directive in the typed &SYSTEM section conflicts with "
          "the cutoff cpmdc writes; set cutOffRy instead",
          "a SYSTEM.CUTOFF set directive conflicts with the cutoff cpmdc "
          "writes; set cutOffRy instead") != 0)
    return -1;
  if (reject_system_scalar_directive(
          sys, sets, "CHARGE",
          "a CHARGE directive in the typed &SYSTEM section conflicts with "
          "the charge cpmdc writes; set charge instead",
          "a SYSTEM.CHARGE set directive conflicts with the charge cpmdc "
          "writes; set charge instead") != 0)
    return -1;
  if (reject_system_scalar_directive(
          sys, sets, "MULTIPLICITY",
          "a MULTIPLICITY directive in the typed &SYSTEM section conflicts "
          "with the multiplicity cpmdc writes; set multiplicity instead",
          "a SYSTEM.MULTIPLICITY set directive conflicts with the "
          "multiplicity cpmdc writes; set multiplicity instead") != 0)
    return -1;
  if (append_text(dst, dst_size, used, "&SYSTEM\n") != 0)
    return -1;
  int symmetry = sys->symmetry;
  int charge = system_charge_is_explicit(sys) ? sys->charge : default_charge;
  double cutoff = sys->cutOffRy > 0.0 ? sys->cutOffRy : default_cutoff;
  if ((cell_override && override_ncell == 9) ? force_vectors : sys->cellVectors)
    emit_symmetry = 0;
  if (emit_symmetry &&
      append_fmt(dst, dst_size, used, " SYMMETRY\n  %d\n", symmetry) != 0)
    return -1;
  if (sys->angstrom) {
    if (append_text(dst, dst_size, used, " ANGSTROM\n") != 0)
      return -1;
  }
  int ncell = list64_len(&sys->cell);
  if (ncell < 0)
    return -1;
  if (sys->cellVectors && (sys->cellAbsolute || sys->cellDegree))
    return -1;
  if (sys->cellVectors && ncell != 9)
    return -1;
  if ((sys->cellAbsolute || sys->cellDegree) && ncell != 6)
    return -1;
  if (override_ncell == 9 && cell_override) {
    if (append_cpmd_cell(dst, dst_size, used, cell_override, override_ncell, 0,
                         0, force_vectors, 1) != 0)
      return -1;
  } else if (ncell == 6 || ncell == 9) {
    double cell[9] = {0};
    for (int i = 0; i < ncell; ++i)
      cell[i] = capn_to_f64(capn_get64(sys->cell, i));
    if (append_cpmd_cell(dst, dst_size, used, cell, ncell, sys->cellAbsolute,
                         sys->cellDegree, sys->cellVectors, 0) != 0)
      return -1;
  }
  int n_reference_cell = list64_len(&sys->referenceCell);
  if (n_reference_cell < 0)
    return -1;
  if (n_reference_cell == 0 &&
      (sys->referenceCellAbsolute || sys->referenceCellDegree ||
       sys->referenceCellVectors))
    return -1;
  if (n_reference_cell > 0) {
    if (sys->referenceCellVectors &&
        (sys->referenceCellAbsolute || sys->referenceCellDegree))
      return -1;
    if (sys->referenceCellVectors && n_reference_cell != 9)
      return -1;
    if ((sys->referenceCellAbsolute || sys->referenceCellDegree) &&
        n_reference_cell != 6)
      return -1;
    if (append_text(dst, dst_size, used, " REFERENCE CELL") != 0)
      return -1;
    if ((n_reference_cell == 9 || sys->referenceCellVectors) &&
        append_text(dst, dst_size, used, " VECTORS") != 0)
      return -1;
    if (sys->referenceCellAbsolute &&
        append_text(dst, dst_size, used, " ABSOLUTE") != 0)
      return -1;
    if (sys->referenceCellDegree &&
        append_text(dst, dst_size, used, " DEGREE") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (append_f64_list_line(dst, dst_size, used, &sys->referenceCell,
                             n_reference_cell == 9 ? 9 : 6) != 0)
      return -1;
  }
  int n_classical_cell = list64_len(&sys->classicalCell);
  if (n_classical_cell < 0)
    return -1;
  if (n_classical_cell == 0 &&
      (sys->classicalCellAbsolute || sys->classicalCellDegree))
    return -1;
  if (n_classical_cell > 0) {
    if (n_classical_cell != 6)
      return -1;
    if (append_text(dst, dst_size, used, " CLASSICAL CELL") != 0)
      return -1;
    if (sys->classicalCellAbsolute &&
        append_text(dst, dst_size, used, " ABSOLUTE") != 0)
      return -1;
    if (sys->classicalCellDegree &&
        append_text(dst, dst_size, used, " DEGREE") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (append_f64_list_line(dst, dst_size, used, &sys->classicalCell, 6) != 0)
      return -1;
  }
  if (sys->isotropicCell) {
    if (append_text(dst, dst_size, used, " ISOTROPIC CELL\n") != 0)
      return -1;
  }
  if (sys->zFlexibleCell) {
    if (append_text(dst, dst_size, used, " ZFLEXIBLE CELL\n") != 0)
      return -1;
  }
  if (sys->checkSymmetryOff) {
    if (append_text(dst, dst_size, used, " CHECK SYMMETRY OFF\n  -1\n") != 0)
      return -1;
  } else if (sys->checkSymmetryPrecision > 0.0) {
    if (append_fmt(dst, dst_size, used, " CHECK SYMMETRY\n  %.10g\n",
                   sys->checkSymmetryPrecision) != 0)
      return -1;
  }
  if (sys->cutoffShape.str && sys->cutoffShape.len > 0) {
    if (append_text(dst, dst_size, used, " ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sys->cutoffShape) != 0)
      return -1;
    if (append_text(dst, dst_size, used, " CUTOFF\n") != 0)
      return -1;
  } else {
    if (append_text(dst, dst_size, used, " CUTOFF\n") != 0)
      return -1;
  }
  if (append_fmt(dst, dst_size, used, "  %.10g\n", cutoff) != 0)
    return -1;
  int n_hfx_cutoff = list64_len(&sys->hfxCutoff);
  if (n_hfx_cutoff < 0)
    return -1;
  if (n_hfx_cutoff > 0) {
    if (append_text(dst, dst_size, used, " HFX CUTOFF\n") != 0)
      return -1;
    if (append_f64_list_line(dst, dst_size, used, &sys->hfxCutoff, 2) != 0)
      return -1;
  }
  if (sys->densityCutOffRy > 0.0) {
    if (append_fmt(dst, dst_size, used, " DENSITY CUTOFF\n  %.10g\n",
                   sys->densityCutOffRy) != 0)
      return -1;
  }
  if (sys->densityCutoffNumber > 0) {
    if (append_fmt(dst, dst_size, used, " DENSITY CUTOFF NUMBER\n  %d\n",
                   sys->densityCutoffNumber) != 0)
      return -1;
  }
  if (sys->dual > 0.0) {
    if (append_fmt(dst, dst_size, used, " DUAL\n  %.10g\n", sys->dual) != 0)
      return -1;
  }
  int n_constant_cutoff = list64_len(&sys->constantCutoff);
  if (n_constant_cutoff < 0)
    return -1;
  if (n_constant_cutoff > 0) {
    if (append_text(dst, dst_size, used, " CONSTANT CUTOFF\n") != 0)
      return -1;
    if (append_f64_list_line(dst, dst_size, used, &sys->constantCutoff, 3) !=
        0)
      return -1;
  }
  if (cc && cc->cutoff_ry > 0.0 && !cc->emitted) {
    if (n_constant_cutoff > 0) {
      g_render_reason = "a constant cutoff was requested and the message "
                        "also sets system.constantCutoff";
      return -1;
    }
    double width = cc->width_ry > 0.0 ? cc->width_ry : 0.1 * cc->cutoff_ry;
    double height = cc->height_ry > 0.0 ? cc->height_ry : 50.0 * cutoff;
    if (cc->cutoff_ry + 2.0 * width > cutoff) {
      snprintf(g_render_reason_text, sizeof g_render_reason_text,
               "the constant cutoff %.6g Ry plus twice its width %.6g Ry "
               "exceeds the plane-wave cutoff %.6g Ry of the deck",
               cc->cutoff_ry, width, cutoff);
      g_render_reason = g_render_reason_text;
      return -1;
    }
    if (append_fmt(dst, dst_size, used, " CONSTANT CUTOFF\n  %.10g %.10g %.10g\n",
                   height, width, cc->cutoff_ry) != 0)
      return -1;
    cc->emitted = 1;
  }
  if (sys->boxWalls != 0.0) {
    if (append_fmt(dst, dst_size, used, " BOX WALLS\n  %.10g\n",
                   sys->boxWalls) != 0)
      return -1;
  }
  int has_scale_axis =
      sys->scaleX != 0.0 || sys->scaleY != 0.0 || sys->scaleZ != 0.0;
  if (sys->scale != 0.0 || has_scale_axis || sys->scaleCartesian) {
    if (append_text(dst, dst_size, used, " SCALE") != 0)
      return -1;
    if (sys->scaleCartesian &&
        append_text(dst, dst_size, used, " CARTESIAN") != 0)
      return -1;
    if (sys->scale != 0.0 &&
        append_fmt(dst, dst_size, used, " S=%.10g", sys->scale) != 0)
      return -1;
    if (sys->scaleX != 0.0 &&
        append_fmt(dst, dst_size, used, " SX=%.10g", sys->scaleX) != 0)
      return -1;
    if (sys->scaleY != 0.0 &&
        append_fmt(dst, dst_size, used, " SY=%.10g", sys->scaleY) != 0)
      return -1;
    if (sys->scaleZ != 0.0 &&
        append_fmt(dst, dst_size, used, " SZ=%.10g", sys->scaleZ) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (charge != 0) {
    if (append_fmt(dst, dst_size, used, " CHARGE\n  %d\n", charge) != 0)
      return -1;
  }
  if (sys->multiplicity > 0) {
    if (append_fmt(dst, dst_size, used, " MULTIPLICITY\n  %d\n",
                   sys->multiplicity) != 0)
      return -1;
  }
  if (sys->nSup > 0) {
    if (append_fmt(dst, dst_size, used, " NSUP\n  %d\n", sys->nSup) != 0)
      return -1;
  }
  if (sys->states > 0) {
    if (append_fmt(dst, dst_size, used, " STATES\n  %d\n", sys->states) != 0)
      return -1;
  }
  int n_occupation = list64_len(&sys->occupation);
  if (n_occupation < 0)
    return -1;
  if (n_occupation > 0) {
    if (sys->states <= 0)
      return -1;
    if (n_occupation != sys->states)
      return -1;
    if (append_text(dst, dst_size, used,
                    sys->occupationFixed ? " OCCUPATION FIXED\n"
                                         : " OCCUPATION\n") != 0)
      return -1;
    if (append_f64_list_line(dst, dst_size, used, &sys->occupation,
                             n_occupation) != 0)
      return -1;
  }
  int n_external_field = list64_len(&sys->externalField);
  if (n_external_field < 0)
    return -1;
  if (n_external_field > 0) {
    if (append_text(dst, dst_size, used, " EXTERNAL FIELD\n") != 0)
      return -1;
    if (append_f64_list_line(dst, dst_size, used, &sys->externalField, 3) != 0)
      return -1;
  }
  if (sys->wCut > 0.0) {
    if (append_fmt(dst, dst_size, used, " WCUT %.10g\n", sys->wCut) != 0)
      return -1;
  }
  int n_wgauss = list64_len(&sys->wGauss);
  if (n_wgauss < 0)
    return -1;
  if (n_wgauss > 0) {
    if (append_fmt(dst, dst_size, used, " WGAUSS %d\n", n_wgauss) != 0)
      return -1;
    for (int i = 0; i < n_wgauss; ++i) {
      if (append_fmt(dst, dst_size, used, "  %.10g\n",
                     capn_to_f64(capn_get64(sys->wGauss, i))) != 0)
        return -1;
    }
  }
  int has_couplings_fd = sys->couplingsFiniteDifference ||
                         sys->couplingsFiniteDifferenceDisplacement != 0.0;
  int has_couplings_prod = sys->couplingsProductDisplacement != 0.0;
  int n_couplings_linres_thresholds =
      list64_len(&sys->couplingsLinresThresholds);
  if (n_couplings_linres_thresholds < 0)
    return -1;
  int has_couplings_linres = sys->couplingsLinres ||
                             sys->couplingsLinresTolerance != 0.0 ||
                             sys->couplingsLinresNvects != 0 ||
                             sys->couplingsLinresSpecify ||
                             n_couplings_linres_thresholds > 0 ||
                             sys->couplingsLinresBruteForce;
  if (has_couplings_fd + has_couplings_prod + has_couplings_linres > 1)
    return -1;
  if (has_couplings_fd) {
    if (append_text(dst, dst_size, used, " COUPLINGS FD") != 0)
      return -1;
    if (sys->couplingsFiniteDifferenceDisplacement != 0.0 &&
        append_fmt(dst, dst_size, used, "=%.10g",
                   sys->couplingsFiniteDifferenceDisplacement) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  } else if (has_couplings_prod) {
    if (append_fmt(dst, dst_size, used, " COUPLINGS PROD=%.10g\n",
                   sys->couplingsProductDisplacement) != 0)
      return -1;
  } else if (has_couplings_linres) {
    if (sys->couplingsLinresNvects < 0)
      return -1;
    if (sys->couplingsLinresSpecify && sys->couplingsLinresNvects <= 0)
      return -1;
    if (n_couplings_linres_thresholds != 0 &&
        n_couplings_linres_thresholds != 6)
      return -1;
    if (append_text(dst, dst_size, used, " COUPLINGS LINRES") != 0)
      return -1;
    if (sys->couplingsLinresTolerance != 0.0 &&
        append_fmt(dst, dst_size, used, " TOL=%.10g",
                   sys->couplingsLinresTolerance) != 0)
      return -1;
    if (sys->couplingsLinresNvects > 0 &&
        append_fmt(dst, dst_size, used, " NVECT=%d",
                   sys->couplingsLinresNvects) != 0)
      return -1;
    if (sys->couplingsLinresSpecify &&
        append_text(dst, dst_size, used, " SPECIFY") != 0)
      return -1;
    if (n_couplings_linres_thresholds > 0 &&
        append_text(dst, dst_size, used, " THRESHOLDS") != 0)
      return -1;
    if (sys->couplingsLinresBruteForce &&
        append_text(dst, dst_size, used, " BRUTE FORCE") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (n_couplings_linres_thresholds > 0) {
      for (int i = 0; i < 6; i += 2) {
        if (append_fmt(dst, dst_size, used, "  %.10g %.10g\n",
                       capn_to_f64(capn_get64(sys->couplingsLinresThresholds,
                                              i)),
                       capn_to_f64(capn_get64(sys->couplingsLinresThresholds,
                                              i + 1))) != 0)
          return -1;
      }
    }
  }
  int n_coupling_surfaces = struct_list_len(&sys->couplingsSurfaces.p);
  if (n_coupling_surfaces < 0)
    return -1;
  if (n_coupling_surfaces > 0) {
    if (append_fmt(dst, dst_size, used, " COUPLINGS NSURF=%d\n",
                   n_coupling_surfaces) != 0)
      return -1;
    for (int i = 0; i < n_coupling_surfaces; ++i) {
      struct CPMDCouplingSurface surface;
      get_CPMDCouplingSurface(&surface, sys->couplingsSurfaces, i);
      if (surface.stateI <= 0 || surface.stateJ <= 0)
        return -1;
      if (append_fmt(dst, dst_size, used, "  %d %d %.10g\n", surface.stateI,
                     surface.stateJ, surface.coefficient) != 0)
        return -1;
    }
  }
  int n_coupling_atoms = list32_len(&sys->couplingsFiniteDifferenceAtoms);
  if (n_coupling_atoms < 0)
    return -1;
  if (n_coupling_atoms > 0) {
    if (append_fmt(dst, dst_size, used, " COUPLINGS NAT=%d\n",
                   n_coupling_atoms) != 0)
      return -1;
    if (append_i32_list_line(dst, dst_size, used,
                             &sys->couplingsFiniteDifferenceAtoms,
                             n_coupling_atoms) != 0)
      return -1;
  }
  int n_cdft_donor_atoms = list32_len(&sys->cdftDonorAtoms);
  if (n_cdft_donor_atoms < 0)
    return -1;
  int n_cdft_donor_weights = list32_len(&sys->cdftDonorWeights);
  if (n_cdft_donor_weights < 0)
    return -1;
  if (n_cdft_donor_weights > 0 &&
      n_cdft_donor_weights != n_cdft_donor_atoms)
    return -1;
  if (n_cdft_donor_atoms > 0) {
    if (append_fmt(dst, dst_size, used, " DONOR %d", n_cdft_donor_atoms) !=
        0)
      return -1;
    if (n_cdft_donor_weights > 0 &&
        append_text(dst, dst_size, used, " WMULT") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (append_i32_list_line(dst, dst_size, used, &sys->cdftDonorAtoms,
                             n_cdft_donor_atoms) != 0)
      return -1;
    if (n_cdft_donor_weights > 0 &&
        append_i32_list_line(dst, dst_size, used, &sys->cdftDonorWeights,
                             n_cdft_donor_weights) != 0)
      return -1;
  }
  int n_cdft_acceptor_atoms = list32_len(&sys->cdftAcceptorAtoms);
  if (n_cdft_acceptor_atoms < 0)
    return -1;
  int n_cdft_acceptor_hdas_donors =
      list32_len(&sys->cdftAcceptorHdasDonors);
  if (n_cdft_acceptor_hdas_donors < 0)
    return -1;
  int n_cdft_acceptor_weights = list32_len(&sys->cdftAcceptorWeights);
  if (n_cdft_acceptor_weights < 0)
    return -1;
  if (n_cdft_acceptor_hdas_donors > 0 && n_cdft_acceptor_weights > 0)
    return -1;
  if ((n_cdft_acceptor_hdas_donors > 0 &&
       n_cdft_acceptor_hdas_donors != n_cdft_acceptor_atoms) ||
      (n_cdft_acceptor_weights > 0 &&
       n_cdft_acceptor_weights != n_cdft_acceptor_atoms))
    return -1;
  if (n_cdft_acceptor_atoms > 0) {
    if (append_fmt(dst, dst_size, used, " ACCEPTOR %d",
                   n_cdft_acceptor_atoms) != 0)
      return -1;
    if (n_cdft_acceptor_hdas_donors > 0 &&
        append_text(dst, dst_size, used, " HDAS") != 0)
      return -1;
    if (n_cdft_acceptor_weights > 0 &&
        append_text(dst, dst_size, used, " WMULT") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (append_i32_list_line(dst, dst_size, used, &sys->cdftAcceptorAtoms,
                             n_cdft_acceptor_atoms) != 0)
      return -1;
    if (n_cdft_acceptor_hdas_donors > 0 &&
        append_i32_list_line(dst, dst_size, used,
                             &sys->cdftAcceptorHdasDonors,
                             n_cdft_acceptor_hdas_donors) != 0)
      return -1;
    if (n_cdft_acceptor_weights > 0 &&
        append_i32_list_line(dst, dst_size, used, &sys->cdftAcceptorWeights,
                             n_cdft_acceptor_weights) != 0)
      return -1;
  } else if (n_cdft_acceptor_hdas_donors > 0 ||
             n_cdft_acceptor_weights > 0) {
    return -1;
  }
  int has_point_group = sys->pointGroup.str && sys->pointGroup.len > 0;
  if (has_point_group) {
    if (append_text(dst, dst_size, used, " POINT GROUP") != 0)
      return -1;
    if (sys->pointGroupMolecule &&
        append_text(dst, dst_size, used, " MOLECULE") != 0)
      return -1;
    if (sys->pointGroupDelta > 0.0 &&
        append_fmt(dst, dst_size, used, " DELTA=%.10g",
                   sys->pointGroupDelta) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sys->pointGroup) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  } else if (sys->pointGroupMolecule || sys->pointGroupDelta > 0.0) {
    return -1;
  }
  int has_low_spin =
      sys->lowSpinExcitation.str && sys->lowSpinExcitation.len > 0;
  if (has_low_spin || sys->lowSpinExcitationLsets ||
      sys->lowSpinExcitationPenalty != 0.0) {
    if (append_text(dst, dst_size, used, " LOW SPIN EXCITATION") != 0)
      return -1;
    if (has_low_spin) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sys->lowSpinExcitation) != 0)
        return -1;
    }
    if (sys->lowSpinExcitationPenalty != 0.0 &&
        append_text(dst, dst_size, used, " PENALTY") != 0)
      return -1;
    if (sys->lowSpinExcitationLsets &&
        append_text(dst, dst_size, used, " LSETS") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sys->lowSpinExcitationPenalty != 0.0 &&
        append_fmt(dst, dst_size, used, "  %.10g\n",
                   sys->lowSpinExcitationPenalty) != 0)
      return -1;
  }
  int n_lse_parameters = list64_len(&sys->lseParameters);
  if (n_lse_parameters < 0)
    return -1;
  if (n_lse_parameters > 0) {
    if (append_text(dst, dst_size, used, " LSE PARAMETERS\n") != 0)
      return -1;
    if (append_f64_list_line(dst, dst_size, used, &sys->lseParameters, 2) !=
        0)
      return -1;
  }
  int n_modified_goedecker_parameters =
      list64_len(&sys->modifiedGoedeckerParameters);
  if (n_modified_goedecker_parameters < 0)
    return -1;
  if (n_modified_goedecker_parameters > 0) {
    if (append_text(dst, dst_size, used,
                    " MODIFIED GOEDECKER PARAMETERS\n") != 0)
      return -1;
    if (append_f64_list_line(dst, dst_size, used,
                             &sys->modifiedGoedeckerParameters, 2) != 0)
      return -1;
  } else if (sys->modifiedGoedecker) {
    if (append_text(dst, dst_size, used, " MODIFIED GOEDECKER\n") != 0)
      return -1;
  }
  if (sys->energyProfile) {
    if (append_text(dst, dst_size, used, " ENERGY PROFILE\n") != 0)
      return -1;
  }
  int field_has_poisson =
      sys->poissonSolver.str && sys->poissonSolver.len > 0;
  if (field_has_poisson) {
    if (append_text(dst, dst_size, used, " POISSON SOLVER ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sys->poissonSolver) != 0)
      return -1;
    if (sys->poissonParameter > 0.0) {
      if (append_text(dst, dst_size, used, " PARAMETER\n  ") != 0)
        return -1;
      if (append_fmt(dst, dst_size, used, "%.10g", sys->poissonParameter) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  int n_mesh = list32_len(&sys->mesh);
  if (n_mesh < 0)
    return -1;
  if (n_mesh > 0) {
    if (append_text(dst, dst_size, used, " MESH\n") != 0)
      return -1;
    if (append_i32_list_line(dst, dst_size, used, &sys->mesh, 3) != 0)
      return -1;
  }
  int n_kpoints = struct_list_len(&sys->kpoints.p);
  if (n_kpoints < 0)
    return -1;
  int n_monkhorst = list32_len(&sys->kpointsMonkhorstPack);
  if (n_monkhorst < 0)
    return -1;
  int n_monkhorst_shift = list64_len(&sys->kpointsMonkhorstShift);
  if (n_monkhorst_shift < 0)
    return -1;
  int n_kpoint_bands = struct_list_len(&sys->kpointBands.p);
  if (n_kpoint_bands < 0)
    return -1;
  int has_monkhorst_options = sys->kpointsMonkhorstSymmetrized ||
                              sys->kpointsMonkhorstFull ||
                              sys->kpointsMonkhorstKdp ||
                              n_monkhorst_shift > 0;
  int has_block_options = sys->kpointsBlock > 0 || sys->kpointsBlockAll ||
                          sys->kpointsBlockCalculated ||
                          sys->kpointsBlockNoSwap;
  if (n_kpoints > 0 &&
      (n_monkhorst > 0 || n_kpoint_bands > 0 || has_monkhorst_options))
    return -1;
  if (n_monkhorst > 0 && n_kpoint_bands > 0)
    return -1;
  if (n_kpoints > 0) {
    if (append_text(dst, dst_size, used, " KPOINTS") != 0)
      return -1;
    if (sys->kpointsScaled &&
        append_text(dst, dst_size, used, " SCALED") != 0)
      return -1;
    if (sys->kpointsOnlyDiagonal &&
        append_text(dst, dst_size, used, " ONLYDIAG") != 0)
      return -1;
    if (append_kpoints_block_options(dst, dst_size, used, sys) != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "\n  %d\n", n_kpoints) != 0)
      return -1;
    for (int i = 0; i < n_kpoints; ++i) {
      struct CPMDKPoint kp;
      get_CPMDKPoint(&kp, sys->kpoints, i);
      int n_coordinates = list64_len(&kp.coordinates);
      if (n_coordinates != 3)
        return -1;
      if (append_fmt(dst, dst_size, used, "  %.10g %.10g %.10g %.10g\n",
                     capn_to_f64(capn_get64(kp.coordinates, 0)),
                     capn_to_f64(capn_get64(kp.coordinates, 1)),
                     capn_to_f64(capn_get64(kp.coordinates, 2)),
                     kp.weight) != 0)
        return -1;
    }
  } else if (n_monkhorst > 0) {
    if (n_monkhorst != 3)
      return -1;
    if (sys->kpointsScaled)
      return -1;
    if (n_monkhorst_shift != 0 && n_monkhorst_shift != 3)
      return -1;
    if (append_text(dst, dst_size, used, " KPOINTS") != 0)
      return -1;
    if (sys->kpointsOnlyDiagonal &&
        append_text(dst, dst_size, used, " ONLYDIAG") != 0)
      return -1;
    if (append_kpoints_block_options(dst, dst_size, used, sys) != 0)
      return -1;
    if (append_text(dst, dst_size, used, " MONKHORST-PACK") != 0)
      return -1;
    if (sys->kpointsMonkhorstSymmetrized &&
        append_text(dst, dst_size, used, " SYMMETRIZED") != 0)
      return -1;
    if (sys->kpointsMonkhorstFull &&
        append_text(dst, dst_size, used, " FULL") != 0)
      return -1;
    if (sys->kpointsMonkhorstKdp &&
        append_text(dst, dst_size, used, " KDP") != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "\n  %d %d %d",
                   capn_get32(sys->kpointsMonkhorstPack, 0),
                   capn_get32(sys->kpointsMonkhorstPack, 1),
                   capn_get32(sys->kpointsMonkhorstPack, 2)) != 0)
      return -1;
    if (n_monkhorst_shift > 0 &&
        append_fmt(dst, dst_size, used, " SHIFT=%.10g %.10g %.10g",
                   capn_to_f64(capn_get64(sys->kpointsMonkhorstShift, 0)),
                   capn_to_f64(capn_get64(sys->kpointsMonkhorstShift, 1)),
                   capn_to_f64(capn_get64(sys->kpointsMonkhorstShift, 2))) !=
            0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  } else if (n_kpoint_bands > 0) {
    if (has_monkhorst_options)
      return -1;
    if (append_text(dst, dst_size, used, " KPOINTS") != 0)
      return -1;
    if (sys->kpointsOnlyDiagonal &&
        append_text(dst, dst_size, used, " ONLYDIAG") != 0)
      return -1;
    if (append_kpoints_block_options(dst, dst_size, used, sys) != 0)
      return -1;
    if (append_text(dst, dst_size, used, " BANDS") != 0)
      return -1;
    if (sys->kpointsScaled &&
        append_text(dst, dst_size, used, " SCALED") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    for (int i = 0; i < n_kpoint_bands; ++i) {
      struct CPMDKPointBand band;
      get_CPMDKPointBand(&band, sys->kpointBands, i);
      int n_start = list64_len(&band.start);
      int n_end = list64_len(&band.end);
      if (band.points <= 1 || n_start != 3 || n_end != 3)
        return -1;
      if (append_fmt(dst, dst_size, used,
                     "  %d %.10g %.10g %.10g %.10g %.10g %.10g\n",
                     band.points, capn_to_f64(capn_get64(band.start, 0)),
                     capn_to_f64(capn_get64(band.start, 1)),
                     capn_to_f64(capn_get64(band.start, 2)),
                     capn_to_f64(capn_get64(band.end, 0)),
                     capn_to_f64(capn_get64(band.end, 1)),
                     capn_to_f64(capn_get64(band.end, 2))) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "  0 0 0 0 0 0 0\n") != 0)
      return -1;
  } else if (sys->kpointsScaled || sys->kpointsOnlyDiagonal ||
             has_monkhorst_options || has_block_options) {
    return -1;
  }
  if (sys->doubleGrid.str && sys->doubleGrid.len > 0) {
    if (append_text(dst, dst_size, used, " DOUBLE GRID ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sys->doubleGrid) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sys->symmetrizeCoordinates) {
    if (append_text(dst, dst_size, used, " SYMMETRIZE COORDINATES\n") != 0)
      return -1;
  }
  if (sys->tesr > 0) {
    if (append_fmt(dst, dst_size, used, " TESR\n  %d\n", sys->tesr) != 0)
      return -1;
  }
  if (sys->pressure != 0.0) {
    if (append_fmt(dst, dst_size, used, " PRESSURE\n  %.10g\n",
                   sys->pressure) != 0)
      return -1;
  }
  int n_stress_tensor = list64_len(&sys->stressTensor);
  if (n_stress_tensor < 0)
    return -1;
  if (n_stress_tensor > 0) {
    if (append_text(dst, dst_size, used, " STRESS TENSOR\n") != 0)
      return -1;
    if (append_f64_list_line(dst, dst_size, used, &sys->stressTensor, 9) != 0)
      return -1;
  }
  if (sys->surface.str && sys->surface.len > 0) {
    if (append_text(dst, dst_size, used, " SURFACE ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sys->surface) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sys->polymer) {
    if (append_text(dst, dst_size, used, " POLYMER\n") != 0)
      return -1;
  }
  if (sys->cluster) {
    if (append_text(dst, dst_size, used, " CLUSTER\n") != 0)
      return -1;
  }
  if (sys->shockVelocity != 0.0) {
    if (append_fmt(dst, dst_size, used, " SHOCK VELOCITY\n  %.10g\n",
                   sys->shockVelocity) != 0)
      return -1;
  }
  int has_poisson = directives_have_prefix(sys->directives, "POISSON SOLVER");
  if (has_poisson < 0)
    return -1;
  int set_has_poisson =
      set_directives_have_prefix(sets, "SYSTEM", "POISSON SOLVER");
  if (set_has_poisson < 0)
    return -1;
  if (emit_symmetry && symmetry == 0 && !field_has_poisson && !has_poisson &&
      !set_has_poisson) {
    const char *solver = cluster_hfx ? " POISSON SOLVER TUCKERMAN\n"
                                     : " POISSON SOLVER HOCKNEY\n";
    if (append_text(dst, dst_size, used, solver) != 0)
      return -1;
  }
  if (append_directives(dst, dst_size, used, sys->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "SYSTEM") !=
      0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_system_section(char *dst, size_t dst_size, size_t *used,
                                 struct CPMDSystemSection *sys,
                                 double default_cutoff, int default_charge,
                                 int cluster_hfx, struct RenderSetList *sets,
                                 struct ConstantCutoffRequest *cc) {
  return render_system_section_with_cell(dst, dst_size, used, sys,
                                         default_cutoff, default_charge, NULL, 0,
                                         cluster_hfx, sets, 1, 0, cc);
}

/* The renderer names the scheme explicitly, matching CPMD's own
 * default. control_def sets cntl%taspc before keyword parsing, so a
 * line that names none of ASPC, POLY, and POLYNOMIAL already selects
 * the ASPC coefficients. OpenCPMD matches POLY, POLYNOMIAL, and ASPC
 * by presence, not position. POLY or POLYNOMIAL clears the flag, and
 * ASPC then sets it, so ASPC wins wherever it appears. Writing the
 * token leaves them unchanged. */
static int extrap_token_eq(const char *s, int n, const char *tok) {
  int m = (int)strlen(tok);
  return n == m && memcmp(s, tok, (size_t)m) == 0;
}

static int extrap_options_name_scheme(capn_text options) {
  const char *s = options.str;
  int i = 0;
  if (!s || options.len <= 0)
    return 0;
  while (i < options.len) {
    int start;
    while (i < options.len &&
           (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r'))
      i++;
    start = i;
    while (i < options.len && s[i] != ' ' && s[i] != '\t' && s[i] != '\n' &&
           s[i] != '\r')
      i++;
    if (extrap_token_eq(s + start, i - start, "ASPC") ||
        extrap_token_eq(s + start, i - start, "POLY") ||
        extrap_token_eq(s + start, i - start, "POLYNOMIAL"))
      return 1;
  }
  return 0;
}

static int render_cpmd_section(char *dst, size_t dst_size, size_t *used,
                               const struct CPMDCpmdSection *sec,
                               const char *task, capn_text file_path,
                               int spin_polarized, int want_vdw_correction,
                               struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&CPMD\n") != 0)
    return -1;
  int opt_wf = sec->optimizeWavefunction;
  int do_md = sec->molecularDynamics;
  if (task && (strcmp(task, "md") == 0 || strcmp(task, "MD") == 0))
    do_md = 1;
  if (task && (strcmp(task, "energy") == 0 || strcmp(task, "gradient") == 0 ||
               strcmp(task, "optimize") == 0))
    opt_wf = 1;
  if (opt_wf && !do_md) {
    if (append_text(dst, dst_size, used, " OPTIMIZE WAVEFUNCTION\n") != 0)
      return -1;
  }
  if (sec->optimizeGeometry ||
      (sec->optimizeGeometryOptions.str &&
       sec->optimizeGeometryOptions.len > 0) ||
      sec->optimizeGeometrySample > 0) {
    if (append_text(dst, dst_size, used, " OPTIMIZE GEOMETRY") != 0)
      return -1;
    if (sec->optimizeGeometryOptions.str &&
        sec->optimizeGeometryOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->optimizeGeometryOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->optimizeGeometrySample > 0 &&
        append_fmt(dst, dst_size, used, "  %d\n",
                   sec->optimizeGeometrySample) != 0)
      return -1;
  }
  if ((sec->optimizeCombinedOptions.str &&
       sec->optimizeCombinedOptions.len > 0) ||
      sec->optimizeCombinedSample > 0) {
    if (append_text(dst, dst_size, used, " OPTIMIZE COMBINED") != 0)
      return -1;
    if (sec->optimizeCombinedOptions.str &&
        sec->optimizeCombinedOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->optimizeCombinedOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->optimizeCombinedSample > 0 &&
        append_fmt(dst, dst_size, used, "  %d\n",
                   sec->optimizeCombinedSample) != 0)
      return -1;
  }
  if (do_md) {
    if (append_text(dst, dst_size, used, " MOLECULAR DYNAMICS\n") != 0)
      return -1;
  }
  if (sec->isolatedMolecule) {
    if (append_text(dst, dst_size, used, " ISOLATED MOLECULE\n") != 0)
      return -1;
  }
  if (sec->molecularDynamicsCp) {
    if (append_text(dst, dst_size, used, " MOLECULAR DYNAMICS CP\n") != 0)
      return -1;
  }
  if (sec->molecularDynamicsBo) {
    if (append_text(dst, dst_size, used, " MOLECULAR DYNAMICS BO\n") != 0)
      return -1;
  }
  if (sec->molecularDynamicsEh) {
    if (append_text(dst, dst_size, used, " MOLECULAR DYNAMICS EH\n") != 0)
      return -1;
  }
  if (sec->molecularDynamicsPt) {
    if (append_text(dst, dst_size, used, " MOLECULAR DYNAMICS PT\n") != 0)
      return -1;
  }
  if (sec->molecularDynamicsClassical) {
    if (append_text(dst, dst_size, used,
                    " MOLECULAR DYNAMICS CLASSICAL\n") != 0)
      return -1;
  }
  if (sec->molecularDynamicsFile.str && sec->molecularDynamicsFile.len > 0) {
    if (append_text(dst, dst_size, used, " MOLECULAR DYNAMICS FILE\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->molecularDynamicsFile) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->molecularDynamicsFileOptions.str &&
      sec->molecularDynamicsFileOptions.len > 0) {
    if (append_text(dst, dst_size, used, " MOLECULAR DYNAMICS FILE ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->molecularDynamicsFileOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->molecularDynamicsBdTrajectories > 0) {
    if (append_fmt(dst, dst_size, used, " MOLECULAR DYNAMICS BD\n  %d\n",
                   sec->molecularDynamicsBdTrajectories) != 0)
      return -1;
  }
  if (sec->parrinelloRahmanOptions.str &&
      sec->parrinelloRahmanOptions.len > 0) {
    if (append_text(dst, dst_size, used, " PARRINELLO-RAHMAN ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->parrinelloRahmanOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->cheby) {
    if (append_text(dst, dst_size, used, " CHEBY\n") != 0)
      return -1;
  }
  if (sec->cayley) {
    if (append_text(dst, dst_size, used, " CAYLEY\n") != 0)
      return -1;
  }
  if (sec->rungeKutta) {
    if (append_text(dst, dst_size, used, " RUNGE-KUTTA\n") != 0)
      return -1;
  }
  if (sec->forceMatch) {
    if (append_text(dst, dst_size, used, " FORCEMATCH\n") != 0)
      return -1;
  }
  if (sec->debugOptions.str && sec->debugOptions.len > 0) {
    if (append_text(dst, dst_size, used, " DEBUG ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->debugOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if ((sec->kohnShamEnergiesOptions.str &&
       sec->kohnShamEnergiesOptions.len > 0) ||
      sec->kohnShamEnergiesCount > 0) {
    if (append_text(dst, dst_size, used, " KOHN-SHAM ENERGIES") != 0)
      return -1;
    if (sec->kohnShamEnergiesOptions.str &&
        sec->kohnShamEnergiesOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->kohnShamEnergiesOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->kohnShamEnergiesCount > 0 &&
        append_fmt(dst, dst_size, used, "  %d\n",
                   sec->kohnShamEnergiesCount) != 0)
      return -1;
  }
  if (sec->surfaceHoppingOptions.str &&
      sec->surfaceHoppingOptions.len > 0) {
    if (append_text(dst, dst_size, used, " SURFACE HOPPING ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->surfaceHoppingOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  int has_roks_expert = sec->roksExpertPayload.str &&
                        sec->roksExpertPayload.len > 0;
  if ((sec->roksOptions.str && sec->roksOptions.len > 0) ||
      has_roks_expert) {
    if (append_text(dst, dst_size, used, " ROKS") != 0)
      return -1;
    if (sec->roksOptions.str && sec->roksOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->roksOptions) != 0)
        return -1;
    }
    if (has_roks_expert && !text_has_word_ci(sec->roksOptions, "EXPERT") &&
        append_text(dst, dst_size, used, " EXPERT") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (has_roks_expert) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->roksExpertPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->pathSampling) {
    if (append_text(dst, dst_size, used, " PATH SAMPLING\n") != 0)
      return -1;
  }
  if (sec->fixrhoUpwfnOptions.str && sec->fixrhoUpwfnOptions.len > 0) {
    if (append_text(dst, dst_size, used, " FIXRHO UPWFN ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->fixrhoUpwfnOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->fixrhoVectors > 0) {
    if (append_fmt(dst, dst_size, used, " FIXRHO VECT\n  %d\n",
                   sec->fixrhoVectors) != 0)
      return -1;
  }
  if (sec->fixrhoLoop.str && sec->fixrhoLoop.len > 0) {
    if (append_text(dst, dst_size, used, " FIXRHO LOOP\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->fixrhoLoop) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->fixrhoWftol > 0.0) {
    if (append_fmt(dst, dst_size, used, " FIXRHO WFTOL\n  %.10g\n",
                   sec->fixrhoWftol) != 0)
      return -1;
  }
  if (sec->bogoliubovCorrection.str &&
      sec->bogoliubovCorrection.len > 0) {
    if (append_text(dst, dst_size, used, " BOGOLIUBOV CORRECTION ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->bogoliubovCorrection) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if ((sec->vibrationalAnalysisOptions.str &&
       sec->vibrationalAnalysisOptions.len > 0) ||
      sec->vibrationalAnalysisSample > 0 ||
      sec->vibrationalAnalysisMode > 0) {
    if (append_text(dst, dst_size, used, " VIBRATIONAL ANALYSIS") != 0)
      return -1;
    if (sec->vibrationalAnalysisOptions.str &&
        sec->vibrationalAnalysisOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->vibrationalAnalysisOptions) != 0)
        return -1;
    }
    if (sec->vibrationalAnalysisSample > 0 &&
        append_text(dst, dst_size, used, " SAMPLE") != 0)
      return -1;
    if (sec->vibrationalAnalysisMode > 0 &&
        append_fmt(dst, dst_size, used, " MODE=%d",
                   sec->vibrationalAnalysisMode) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->vibrationalAnalysisSample > 0 &&
        append_fmt(dst, dst_size, used, "  %d\n",
                   sec->vibrationalAnalysisSample) != 0)
      return -1;
  }
  if (sec->electronicSpectra) {
    if (append_text(dst, dst_size, used, " ELECTRONIC SPECTRA\n") != 0)
      return -1;
  }
  /* EXP05-C: resolve a copy. The section pointer stays const. */
  capn_list32 spin_orbit = sec->spinOrbitCouplingStates;
  int n_spin_orbit = list32_len(&spin_orbit);
  if (n_spin_orbit < 0)
    return -1;
  if (n_spin_orbit > 0) {
    if (n_spin_orbit != 2)
      return -1;
    if (append_text(dst, dst_size, used, " SPIN-ORBIT COUPLING\n") != 0)
      return -1;
    if (append_i32_list_line(dst, dst_size, used, &spin_orbit, 2) != 0)
      return -1;
  }
  if (sec->propagationSpectra) {
    if (append_text(dst, dst_size, used, " PROPAGATION SPECTRA\n") != 0)
      return -1;
  }
  if (sec->propagationDistrub) {
    if (append_text(dst, dst_size, used, " PROPAGATION DISTRUB\n") != 0)
      return -1;
  }
  if (sec->gaugePulse) {
    if (append_text(dst, dst_size, used, " GAUGEPULSE\n") != 0)
      return -1;
  }
  if (sec->gaugeFieldFrequency > 0.0) {
    if (append_fmt(dst, dst_size, used, " GAUGEFIELD\n  %.10g\n",
                   sec->gaugeFieldFrequency) != 0)
      return -1;
  }
  if (sec->nacv) {
    if (append_text(dst, dst_size, used, " NACV\n") != 0)
      return -1;
  }
  if (sec->orbitalHardnessOptions.str &&
      sec->orbitalHardnessOptions.len > 0) {
    if (append_text(dst, dst_size, used, " ORBITAL HARDNESS ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->orbitalHardnessOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->pathIntegral) {
    if (append_text(dst, dst_size, used, " PATH INTEGRAL\n") != 0)
      return -1;
  }
  if (sec->pathMinimization) {
    if (append_text(dst, dst_size, used, " PATH MINIMIZATION\n") != 0)
      return -1;
  }
  if ((sec->langevinOptions.str && sec->langevinOptions.len > 0) ||
      (sec->langevinParameter.str && sec->langevinParameter.len > 0)) {
    if (append_text(dst, dst_size, used, " LANGEVIN") != 0)
      return -1;
    if (sec->langevinOptions.str && sec->langevinOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->langevinOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->langevinParameter.str && sec->langevinParameter.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->langevinParameter) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->qmmmEasy) {
    if (append_text(dst, dst_size, used, " QMMMEASY\n") != 0)
      return -1;
  }
  if (sec->interfaceOptions.str && sec->interfaceOptions.len > 0) {
    if (append_text(dst, dst_size, used, " INTERFACE ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->interfaceOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if ((sec->trotterFactorPayload.str &&
       sec->trotterFactorPayload.len > 0) ||
      sec->trotterFactorCount > 0) {
    if (append_text(dst, dst_size, used, " TROTTER FACTOR") != 0)
      return -1;
    if (sec->trotterFactorCount > 0 &&
        append_fmt(dst, dst_size, used, "=%d",
                   sec->trotterFactorCount) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->trotterFactorPayload.str &&
        sec->trotterFactorPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->trotterFactorPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->trotterFactorization > 0.0) {
    if (append_fmt(dst, dst_size, used, " TROTTER FACTORIZATION\n  %.10g\n",
                   sec->trotterFactorization) != 0)
      return -1;
  }
  if (sec->trotterFactorizationOff) {
    if (append_text(dst, dst_size, used,
                    " TROTTER FACTORIZATION OFF\n") != 0)
      return -1;
  }
  if (sec->linearResponse) {
    if (append_text(dst, dst_size, used, " LINEAR RESPONSE\n") != 0)
      return -1;
  }
  if (sec->harmonicReference.str && sec->harmonicReference.len > 0) {
    if (append_text(dst, dst_size, used, " HARMONIC REFERENCE ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->harmonicReference) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->scaledMasses.str && sec->scaledMasses.len > 0) {
    if (append_text(dst, dst_size, used, " SCALED MASSES ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->scaledMasses) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->tddft) {
    if (append_text(dst, dst_size, used, " TDDFT\n") != 0)
      return -1;
  }
  if (sec->lsd || spin_polarized) {
    if (append_text(dst, dst_size, used, " LSD\n") != 0)
      return -1;
  }
  if (sec->ssic > 0.0) {
    if (append_fmt(dst, dst_size, used, " SSIC\n  %.10g\n", sec->ssic) != 0)
      return -1;
  }
  if ((sec->nonorthogonalOrbitalsOptions.str &&
       sec->nonorthogonalOrbitalsOptions.len > 0) ||
      sec->nonorthogonalOrbitalsLimit > 0.0) {
    if (append_text(dst, dst_size, used, " NONORTHOGONAL ORBITALS") != 0)
      return -1;
    if (sec->nonorthogonalOrbitalsOptions.str &&
        sec->nonorthogonalOrbitalsOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->nonorthogonalOrbitalsOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->nonorthogonalOrbitalsLimit > 0.0 &&
        append_fmt(dst, dst_size, used, "  %.10g\n",
                   sec->nonorthogonalOrbitalsLimit) != 0)
      return -1;
  }
  if (sec->lanczosDiagonalizationOptions.str &&
      sec->lanczosDiagonalizationOptions.len > 0) {
    if (append_text(dst, dst_size, used, " LANCZOS DIAGONALIZATION ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->lanczosDiagonalizationOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if ((sec->lanczosParametersPayload.str &&
       sec->lanczosParametersPayload.len > 0) ||
      sec->lanczosParametersCount > 0) {
    if (append_text(dst, dst_size, used, " LANCZOS PARAMETERS") != 0)
      return -1;
    if (sec->lanczosParametersCount > 0 &&
        append_fmt(dst, dst_size, used, " N=%d",
                   sec->lanczosParametersCount) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->lanczosParametersPayload.str &&
        sec->lanczosParametersPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->lanczosParametersPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->davidsonDiagonalization) {
    if (append_text(dst, dst_size, used, " DAVIDSON DIAGONALIZATION\n") != 0)
      return -1;
  }
  if (sec->davidsonParameters.str && sec->davidsonParameters.len > 0) {
    if (append_text(dst, dst_size, used, " DAVIDSON PARAMETERS\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->davidsonParameters) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->alexanderMixing > 0.0) {
    if (append_fmt(dst, dst_size, used, " ALEXANDER MIXING\n  %.10g\n",
                   sec->alexanderMixing) != 0)
      return -1;
  }
  if ((sec->andersonMixingPayload.str &&
       sec->andersonMixingPayload.len > 0) ||
      sec->andersonMixingCount > 0 || sec->andersonMixingGspace) {
    if (append_text(dst, dst_size, used, " ANDERSON MIXING") != 0)
      return -1;
    if (sec->andersonMixingGspace &&
        append_text(dst, dst_size, used, " G-SPACE") != 0)
      return -1;
    if (sec->andersonMixingCount > 0 &&
        append_fmt(dst, dst_size, used, " N=%d",
                   sec->andersonMixingCount) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->andersonMixingPayload.str &&
        sec->andersonMixingPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->andersonMixingPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if ((sec->broydenMixingOptions.str &&
       sec->broydenMixingOptions.len > 0) ||
      (sec->broydenMixingPayload.str &&
       sec->broydenMixingPayload.len > 0)) {
    if (append_text(dst, dst_size, used, " BROYDEN MIXING") != 0)
      return -1;
    if (sec->broydenMixingOptions.str &&
        sec->broydenMixingOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->broydenMixingOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->broydenMixingPayload.str &&
        sec->broydenMixingPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->broydenMixingPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if ((sec->diisMixingPayload.str && sec->diisMixingPayload.len > 0) ||
      sec->diisMixingCount > 0) {
    if (append_text(dst, dst_size, used, " DIIS MIXING") != 0)
      return -1;
    if (sec->diisMixingCount > 0 &&
        append_fmt(dst, dst_size, used, " N=%d", sec->diisMixingCount) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->diisMixingPayload.str && sec->diisMixingPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->diisMixingPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->moverhoMixing > 0.0) {
    if (append_fmt(dst, dst_size, used, " MOVERHO\n  %.10g\n",
                   sec->moverhoMixing) != 0)
      return -1;
  }
  if ((sec->extrapolateWfnOptions.str &&
       sec->extrapolateWfnOptions.len > 0) ||
      sec->extrapolateWfnOrder > 0) {
    int xl_kind = xlbomd_classify(sec->extrapolateWfnOptions.str,
                                  sec->extrapolateWfnOptions.len,
                                  sec->extrapolateWfnOrder, NULL);
    if (xl_kind < 0) {
      g_render_reason = "EXTRAPOLATE WFN XLBOMD order must be 0 or 3 through 9";
      return -1;
    }
    if (xl_kind != CPMDC_WFN_EXTRAP_XLBOMD) {
      if (append_text(dst, dst_size, used, " EXTRAPOLATE WFN") != 0)
        return -1;
      if (sec->extrapolateWfnOptions.str &&
          sec->extrapolateWfnOptions.len > 0) {
        if (append_text(dst, dst_size, used, " ") != 0)
          return -1;
        if (append_capn_text(dst, dst_size, used, sec->extrapolateWfnOptions) !=
            0)
          return -1;
      }
      if (!extrap_options_name_scheme(sec->extrapolateWfnOptions)) {
        if (append_text(dst, dst_size, used, " ASPC") != 0)
          return -1;
      }
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
      if (sec->extrapolateWfnOrder > 0 &&
          append_fmt(dst, dst_size, used, "  %d\n", sec->extrapolateWfnOrder) !=
              0)
        return -1;
    }
  }
  if (sec->extrapolateConstraintOrder > 0) {
    if (append_fmt(dst, dst_size, used,
                   " EXTRAPOLATE CONSTRAINT\n  %d\n",
                   sec->extrapolateConstraintOrder) != 0)
      return -1;
  }
  if (sec->tsdeOptions.str && sec->tsdeOptions.len > 0) {
    if (append_text(dst, dst_size, used, " TSDE ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->tsdeOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->tsdpOptions.str && sec->tsdpOptions.len > 0) {
    if (append_text(dst, dst_size, used, " TSDP ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->tsdpOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->tcgp) {
    if (append_text(dst, dst_size, used, " TCGP\n") != 0)
      return -1;
  }
  if (sec->tsdc) {
    if (append_text(dst, dst_size, used, " TSDC\n") != 0)
      return -1;
  }
  if (sec->steepestDescentOptions.str &&
      sec->steepestDescentOptions.len > 0) {
    if (append_text(dst, dst_size, used, " STEEPEST DESCENT ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->steepestDescentOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->conjugateGradientOptions.str &&
      sec->conjugateGradientOptions.len > 0) {
    if (append_text(dst, dst_size, used, " CONJUGATE GRADIENT ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->conjugateGradientOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if ((sec->odiisOptions.str && sec->odiisOptions.len > 0) ||
      sec->odiisVectors > 0) {
    if (append_text(dst, dst_size, used, " ODIIS") != 0)
      return -1;
    if (sec->odiisOptions.str && sec->odiisOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->odiisOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->odiisVectors > 0 &&
        append_fmt(dst, dst_size, used, "  %d\n", sec->odiisVectors) != 0)
      return -1;
  }
  if (sec->hamiltonianCutoff > 0.0) {
    if (append_fmt(dst, dst_size, used, " HAMILTONIAN CUTOFF\n  %.10g\n",
                   sec->hamiltonianCutoff) != 0)
      return -1;
  }
  if (sec->gdiisVectors > 0) {
    if (append_fmt(dst, dst_size, used, " GDIIS\n  %d\n",
                   sec->gdiisVectors) != 0)
      return -1;
  }
  if ((sec->lbfgsOptions.str && sec->lbfgsOptions.len > 0) ||
      (sec->lbfgsPayload.str && sec->lbfgsPayload.len > 0)) {
    if (append_text(dst, dst_size, used, " LBFGS") != 0)
      return -1;
    if (sec->lbfgsOptions.str && sec->lbfgsOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->lbfgsOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->lbfgsPayload.str && sec->lbfgsPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->lbfgsPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->lbfgsNtrust > 0) {
    if (append_fmt(dst, dst_size, used, " LBFGS NTRUST\n  %d\n",
                   sec->lbfgsNtrust) != 0)
      return -1;
  }
  if (sec->lbfgsNrestt > 0) {
    if (append_fmt(dst, dst_size, used, " LBFGS NRESTT\n  %d\n",
                   sec->lbfgsNrestt) != 0)
      return -1;
  }
  if (sec->lbfgsNtrstr > 0) {
    if (append_fmt(dst, dst_size, used, " LBFGS NTRSTR\n  %d\n",
                   sec->lbfgsNtrstr) != 0)
      return -1;
  }
  if (sec->lbfgsTrustr > 0.0) {
    if (append_fmt(dst, dst_size, used, " LBFGS TRUSTR\n  %.10g\n",
                   sec->lbfgsTrustr) != 0)
      return -1;
  }
  if ((sec->prfoOptions.str && sec->prfoOptions.len > 0) ||
      (sec->prfoPayload.str && sec->prfoPayload.len > 0)) {
    if (append_text(dst, dst_size, used, " PRFO") != 0)
      return -1;
    if (sec->prfoOptions.str && sec->prfoOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->prfoOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->prfoPayload.str && sec->prfoPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->prfoPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->prfoMode > 0) {
    if (append_fmt(dst, dst_size, used, " PRFO MODE\n  %d\n",
                   sec->prfoMode) != 0)
      return -1;
  }
  if (sec->prfoMdlock > 0) {
    if (append_fmt(dst, dst_size, used, " PRFO MDLOCK\n  %d\n",
                   sec->prfoMdlock) != 0)
      return -1;
  }
  if (sec->prfoTolenv > 0.0) {
    if (append_fmt(dst, dst_size, used, " PRFO TOLENV\n  %.10g\n",
                   sec->prfoTolenv) != 0)
      return -1;
  }
  if (sec->prfoTrustp > 0.0) {
    if (append_fmt(dst, dst_size, used, " PRFO TRUSTP\n  %.10g\n",
                   sec->prfoTrustp) != 0)
      return -1;
  }
  if (sec->prfoOmin > 0.0) {
    if (append_fmt(dst, dst_size, used, " PRFO OMIN\n  %.10g\n",
                   sec->prfoOmin) != 0)
      return -1;
  }
  if (sec->prfoNsvib > 0) {
    if (append_fmt(dst, dst_size, used, " PRFO NSVIB\n  %d\n",
                   sec->prfoNsvib) != 0)
      return -1;
  }
  /* EXP05-C: resolve a copy. The section pointer stays const. */
  capn_list32 prfo_core = sec->prfoCoreAtoms;
  int n_prfo_core = list32_len(&prfo_core);
  if (n_prfo_core < 0)
    return -1;
  if (n_prfo_core > 0) {
    if (append_fmt(dst, dst_size, used, " PRFO CORE=%d\n",
                   n_prfo_core) != 0)
      return -1;
    if (append_i32_list_line(dst, dst_size, used, &prfo_core,
                             n_prfo_core) != 0)
      return -1;
  }
  if (sec->prfoNsmaxp > 0) {
    if (append_fmt(dst, dst_size, used, " PRFO NSMAXP\n  %d\n",
                   sec->prfoNsmaxp) != 0)
      return -1;
  }
  if (sec->prfoProjectedHessian) {
    if (append_text(dst, dst_size, used, " PRFO PRJHES\n") != 0)
      return -1;
  }
  if (sec->prfoDisplacement > 0.0) {
    if (append_fmt(dst, dst_size, used, " PRFO DISPL\n  %.10g\n",
                   sec->prfoDisplacement) != 0)
      return -1;
  }
  if (sec->prfoHessianType > 0) {
    if (append_fmt(dst, dst_size, used, " PRFO HESSTYPE\n  %d\n",
                   sec->prfoHessianType) != 0)
      return -1;
  }
  if (sec->hesscore) {
    if (append_text(dst, dst_size, used, " HESSCORE\n") != 0)
      return -1;
  }
  if (sec->bfgs) {
    if (append_text(dst, dst_size, used, " BFGS\n") != 0)
      return -1;
  }
  if (sec->rfoOrder > 0) {
    if (append_fmt(dst, dst_size, used, " RFO ORDER=%d\n",
                   sec->rfoOrder) != 0)
      return -1;
  }
  if ((sec->inrParametersPayload.str &&
       sec->inrParametersPayload.len > 0) ||
      sec->inrParametersCount > 0) {
    if (append_text(dst, dst_size, used, " INR PARAMETERS") != 0)
      return -1;
    if (sec->inrParametersCount > 0 &&
        append_fmt(dst, dst_size, used, " N=%d",
                   sec->inrParametersCount) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->inrParametersPayload.str &&
        sec->inrParametersPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->inrParametersPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if ((sec->implicitNewtonOptions.str &&
       sec->implicitNewtonOptions.len > 0) ||
      sec->implicitNewtonMaxIter > 0) {
    if (append_text(dst, dst_size, used, " IMPLICIT NEWTON") != 0)
      return -1;
    if (sec->implicitNewtonOptions.str &&
        sec->implicitNewtonOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->implicitNewtonOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->implicitNewtonMaxIter > 0 &&
        append_fmt(dst, dst_size, used, "  %d\n",
                   sec->implicitNewtonMaxIter) != 0)
      return -1;
  }
  if (sec->mixsd > 0.0) {
    if (append_fmt(dst, dst_size, used, " MIXSD\n  %.10g\n",
                   sec->mixsd) != 0)
      return -1;
  }
  if (sec->mixdiis > 0.0) {
    if (append_fmt(dst, dst_size, used, " MIXDIIS\n  %.10g\n",
                   sec->mixdiis) != 0)
      return -1;
  }
  if (sec->restartOptions.str && sec->restartOptions.len > 0) {
    if (append_text(dst, dst_size, used, " RESTART ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->restartOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if ((sec->intFileOptions.str && sec->intFileOptions.len > 0) ||
      (sec->intFileName.str && sec->intFileName.len > 0)) {
    if (append_text(dst, dst_size, used, " INTFILE") != 0)
      return -1;
    if (sec->intFileOptions.str && sec->intFileOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->intFileOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->intFileName.str && sec->intFileName.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->intFileName) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->initializeWavefunctionOptions.str &&
      sec->initializeWavefunctionOptions.len > 0) {
    if (append_text(dst, dst_size, used,
                    " INITIALIZE WAVEFUNCTION ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->initializeWavefunctionOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->rattleParameters.str && sec->rattleParameters.len > 0) {
    if (append_text(dst, dst_size, used, " RATTLE\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->rattleParameters) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->orthogonalizationOptions.str &&
      sec->orthogonalizationOptions.len > 0) {
    if (append_text(dst, dst_size, used, " ORTHOGONALIZATION ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->orthogonalizationOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->quenchOptions.str && sec->quenchOptions.len > 0) {
    if (append_text(dst, dst_size, used, " QUENCH ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->quenchOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if ((sec->randomizeOptions.str && sec->randomizeOptions.len > 0) ||
      sec->randomizeAmplitude > 0.0) {
    if (append_text(dst, dst_size, used, " RANDOMIZE") != 0)
      return -1;
    if (sec->randomizeOptions.str && sec->randomizeOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->randomizeOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->randomizeAmplitude > 0.0 &&
        append_fmt(dst, dst_size, used, "  %.10g\n",
                   sec->randomizeAmplitude) != 0)
      return -1;
  }
  if (sec->useMts) {
    if (append_text(dst, dst_size, used, " USE_MTS\n") != 0)
      return -1;
  }
  if (sec->nabdyZmax > 0) {
    if (append_fmt(dst, dst_size, used, " NABDY_ZMAX\n  %d\n",
                   sec->nabdyZmax) != 0)
      return -1;
  }
  if (sec->nabdySoft > 0.0) {
    if (append_fmt(dst, dst_size, used, " NABDY_SOFT\n  %.10g\n",
                   sec->nabdySoft) != 0)
      return -1;
  }
  if (sec->nabdyRedistributeAmplitude) {
    if (append_text(dst, dst_size, used, " NABDY_REDISTR_AMPLI\n") != 0)
      return -1;
  }
  if (sec->nabdyScaleP) {
    if (append_text(dst, dst_size, used, " NABDY_SCALEP\n") != 0)
      return -1;
  }
  if (sec->nabdyThermo.str && sec->nabdyThermo.len > 0) {
    if (append_text(dst, dst_size, used, " NABDY_THERMO\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->nabdyThermo) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->convergenceOrbitals > 0.0) {
    if (append_fmt(dst, dst_size, used, " CONVERGENCE ORBITALS\n  %.10g\n",
                   sec->convergenceOrbitals) != 0)
      return -1;
  }
  if (sec->maxStep > 0) {
    if (append_fmt(dst, dst_size, used, " MAXSTEP\n  %d\n", sec->maxStep) != 0)
      return -1;
  }
  if (sec->maxIter > 0) {
    if (append_fmt(dst, dst_size, used, " MAXITER\n  %d\n", sec->maxIter) != 0)
      return -1;
  }
  if (sec->convergenceGeometry > 0.0) {
    if (append_fmt(dst, dst_size, used, " CONVERGENCE GEOMETRY\n  %.10g\n",
                   sec->convergenceGeometry) != 0)
      return -1;
  }
  if (sec->convergenceCell > 0.0) {
    if (append_fmt(dst, dst_size, used, " CONVERGENCE CELL\n  %.10g\n",
                   sec->convergenceCell) != 0)
      return -1;
  }
  if (sec->convergenceAdapt > 0.0) {
    if (append_fmt(dst, dst_size, used, " CONVERGENCE ADAPT\n  %.10g\n",
                   sec->convergenceAdapt) != 0)
      return -1;
  }
  if (sec->convergenceEnergy > 0.0) {
    if (append_fmt(dst, dst_size, used, " CONVERGENCE ENERGY\n  %.10g\n",
                   sec->convergenceEnergy) != 0)
      return -1;
  }
  if (sec->convergenceCalfor > 0.0) {
    if (append_fmt(dst, dst_size, used, " CONVERGENCE CALFOR\n  %.10g\n",
                   sec->convergenceCalfor) != 0)
      return -1;
  }
  if (sec->convergenceRelax > 0) {
    if (append_fmt(dst, dst_size, used, " CONVERGENCE RELAX\n  %d\n",
                   sec->convergenceRelax) != 0)
      return -1;
  }
  if (sec->convergenceRhofix > 0.0) {
    if (append_fmt(dst, dst_size, used, " CONVERGENCE RHOFIX\n  %.10g\n",
                   sec->convergenceRhofix) != 0)
      return -1;
  }
  if (sec->convergenceInitial > 0.0) {
    if (append_fmt(dst, dst_size, used, " CONVERGENCE INITIAL\n  %.10g\n",
                   sec->convergenceInitial) != 0)
      return -1;
  }
  if (sec->convergenceConstraint.str && sec->convergenceConstraint.len > 0) {
    if (append_text(dst, dst_size, used, " CONVERGENCE CONSTRAINT\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->convergenceConstraint) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->timestep > 0.0) {
    if (append_fmt(dst, dst_size, used, " TIMESTEP\n  %.10g\n", sec->timestep) !=
        0)
      return -1;
  }
  if (sec->maxRuntime > 0.0) {
    if (append_fmt(dst, dst_size, used, " MAXRUNTIME\n  %.10g\n",
                   sec->maxRuntime) != 0)
      return -1;
  }
  if (sec->timestepElectrons > 0.0) {
    if (append_fmt(dst, dst_size, used, " TIMESTEP ELECTRONS\n  %.10g\n",
                   sec->timestepElectrons) != 0)
      return -1;
  }
  if (sec->timestepIons > 0.0) {
    if (append_fmt(dst, dst_size, used, " TIMESTEP IONS\n  %.10g\n",
                   sec->timestepIons) != 0)
      return -1;
  }
  if (sec->electronMass > 0.0) {
    if (append_fmt(dst, dst_size, used, " EMASS\n  %.10g\n",
                   sec->electronMass) != 0)
      return -1;
  }
  if (sec->cellMass > 0.0) {
    if (append_fmt(dst, dst_size, used, " CMASS\n  %.10g\n", sec->cellMass) !=
        0)
      return -1;
  }
  if (sec->temperatureElectron > 0.0) {
    if (append_fmt(dst, dst_size, used, " TEMPERATURE ELECTRON\n  %.10g\n",
                   sec->temperatureElectron) != 0)
      return -1;
  }
  if (sec->temperature > 0.0) {
    if (sec->temperatureRamp) {
      if (append_fmt(dst, dst_size, used,
                     " TEMPERATURE RAMP\n  %.10g %.10g %.10g\n",
                     sec->temperature, sec->temperatureRampTime,
                     sec->temperatureRampRate) != 0)
        return -1;
    } else {
      if (append_fmt(dst, dst_size, used, " TEMPERATURE\n  %.10g\n",
                     sec->temperature) != 0)
        return -1;
    }
  }
  if (sec->rescaleOldVelocities) {
    if (append_text(dst, dst_size, used, " RESCALE OLD VELOCITIES\n") != 0)
      return -1;
  }
  if (sec->reverseVelocities) {
    if (append_text(dst, dst_size, used, " REVERSE VELOCITIES\n") != 0)
      return -1;
  }
  if (sec->subtractComVelocity > 0) {
    if (append_fmt(dst, dst_size, used, " SUBTRACT COMVEL\n  %d\n",
                   sec->subtractComVelocity) != 0)
      return -1;
  }
  if (sec->subtractRotVelocity > 0) {
    if (append_fmt(dst, dst_size, used, " SUBTRACT ROTVEL\n  %d\n",
                   sec->subtractRotVelocity) != 0)
      return -1;
  }
  if (sec->prngSeed > 0) {
    if (append_fmt(dst, dst_size, used, " PRNGSEED\n  %d\n", sec->prngSeed) !=
        0)
      return -1;
  }
  if (sec->tempControlIons.str && sec->tempControlIons.len > 0) {
    if (append_text(dst, dst_size, used, " TEMPCONTROL IONS\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->tempControlIons) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->tempControlElectrons.str && sec->tempControlElectrons.len > 0) {
    if (append_text(dst, dst_size, used, " TEMPCONTROL ELECTRONS\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->tempControlElectrons) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->tempControlCell.str && sec->tempControlCell.len > 0) {
    if (append_text(dst, dst_size, used, " TEMPCONTROL CELL\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->tempControlCell) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->berendsenIons.str && sec->berendsenIons.len > 0) {
    if (append_text(dst, dst_size, used, " BERENDSEN IONS\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->berendsenIons) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->berendsenElectrons.str && sec->berendsenElectrons.len > 0) {
    if (append_text(dst, dst_size, used, " BERENDSEN ELECTRONS\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->berendsenElectrons) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->berendsenCell.str && sec->berendsenCell.len > 0) {
    if (append_text(dst, dst_size, used, " BERENDSEN CELL\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->berendsenCell) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->nose) {
    if (append_text(dst, dst_size, used, " NOSE\n") != 0)
      return -1;
  }
  int has_nose_ions = sec->noseIonsThermostat.str &&
                      sec->noseIonsThermostat.len > 0;
  int has_nose_ions_options = sec->noseIonsOptions.str &&
                              sec->noseIonsOptions.len > 0;
  int has_nose_electrons = sec->noseElectronsThermostat.str &&
                           sec->noseElectronsThermostat.len > 0;
  if (has_nose_ions || has_nose_ions_options) {
    if (append_text(dst, dst_size, used, " NOSE IONS") != 0)
      return -1;
    if (has_nose_ions_options) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->noseIonsOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (has_nose_ions) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->noseIonsThermostat) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  } else if (sec->noseIons) {
    if (append_text(dst, dst_size, used, " NOSE IONS\n") != 0)
      return -1;
  }
  int has_nose_ions_local =
      sec->noseIonsLocalThermostatCount > 0 ||
      (sec->noseIonsLocalThermostats.str &&
       sec->noseIonsLocalThermostats.len > 0) ||
      sec->noseIonsLocalRangeCount > 0 ||
      (sec->noseIonsLocalRanges.str && sec->noseIonsLocalRanges.len > 0);
  if (has_nose_ions_local) {
    if (append_text(dst, dst_size, used, " NOSE IONS LOCAL") != 0)
      return -1;
    if (sec->noseIonsLocalT0) {
      if (append_text(dst, dst_size, used, " T0") != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->noseIonsLocalThermostatCount > 0) {
      if (append_fmt(dst, dst_size, used, "  %d\n",
                     sec->noseIonsLocalThermostatCount) != 0)
        return -1;
    }
    if (sec->noseIonsLocalThermostats.str &&
        sec->noseIonsLocalThermostats.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->noseIonsLocalThermostats) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
    if (sec->noseIonsLocalRangeCount > 0) {
      if (append_fmt(dst, dst_size, used, "  %d\n",
                     sec->noseIonsLocalRangeCount) != 0)
        return -1;
    }
    if (sec->noseIonsLocalRanges.str && sec->noseIonsLocalRanges.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->noseIonsLocalRanges) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  int has_nose_ions_cafes =
      sec->noseIonsCafesGroupCount > 0 ||
      (sec->noseIonsCafesGroups.str && sec->noseIonsCafesGroups.len > 0);
  if (has_nose_ions_cafes) {
    if (append_text(dst, dst_size, used, " NOSE IONS CAFES\n") != 0)
      return -1;
    if (sec->noseIonsCafesGroupCount > 0) {
      if (append_fmt(dst, dst_size, used, "  %d\n",
                     sec->noseIonsCafesGroupCount) != 0)
        return -1;
    }
    if (sec->noseIonsCafesGroups.str && sec->noseIonsCafesGroups.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->noseIonsCafesGroups) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (has_nose_electrons) {
    if (append_text(dst, dst_size, used, " NOSE ELECTRONS\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->noseElectronsThermostat) !=
        0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  } else if (sec->noseElectrons) {
    if (append_text(dst, dst_size, used, " NOSE ELECTRONS\n") != 0)
      return -1;
  }
  if (sec->noseCellThermostat.str && sec->noseCellThermostat.len > 0) {
    if (append_text(dst, dst_size, used, " NOSE CELL\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->noseCellThermostat) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->noseParameters.str && sec->noseParameters.len > 0) {
    if (append_text(dst, dst_size, used, " NOSE PARAMETERS\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->noseParameters) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->useInStream) {
    if (append_text(dst, dst_size, used, " USE_IN_STREAM\n") != 0)
      return -1;
  }
  if (sec->useOutStream) {
    if (append_text(dst, dst_size, used, " USE_OUT_STREAM\n") != 0)
      return -1;
  }
  if (sec->useCublas) {
    if (append_text(dst, dst_size, used, " USE_CUBLAS\n") != 0)
      return -1;
  }
  if (sec->useCufft) {
    if (append_text(dst, dst_size, used, " USE_CUFFT\n") != 0)
      return -1;
  }
  if (sec->blasNStreamsPerDevice > 0) {
    if (append_fmt(dst, dst_size, used,
                   " BLAS_N_STREAMS_PER_DEVICE\n  %d\n",
                   sec->blasNStreamsPerDevice) != 0)
      return -1;
  }
  if (sec->blasNDevicesPerTask > 0) {
    if (append_fmt(dst, dst_size, used,
                   " BLAS_N_DEVICES_PER_TASK\n  %d\n",
                   sec->blasNDevicesPerTask) != 0)
      return -1;
  }
  if (sec->fftNStreamsPerDevice > 0) {
    if (append_fmt(dst, dst_size, used,
                   " FFT_N_STREAMS_PER_DEVICE\n  %d\n",
                   sec->fftNStreamsPerDevice) != 0)
      return -1;
  }
  if (sec->fftNDevicesPerTask > 0) {
    if (append_fmt(dst, dst_size, used,
                   " FFT_N_DEVICES_PER_TASK\n  %d\n",
                   sec->fftNDevicesPerTask) != 0)
      return -1;
  }
  if (sec->useMpiIo) {
    if (append_text(dst, dst_size, used, " USE_MPI_IO\n") != 0)
      return -1;
  }
  if (sec->traceOptions.str && sec->traceOptions.len > 0) {
    if (append_text(dst, dst_size, used, " TRACE ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->traceOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->traceProcedure.str && sec->traceProcedure.len > 0) {
    if (append_text(dst, dst_size, used, " TRACE_PROCEDURE\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->traceProcedure) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->traceMaxDepth > 0) {
    if (append_fmt(dst, dst_size, used, " TRACE_MAX_DEPTH\n  %d\n",
                   sec->traceMaxDepth) != 0)
      return -1;
  }
  if (sec->traceMaxCalls > 0) {
    if (append_fmt(dst, dst_size, used, " TRACE_MAX_CALLS\n  %d\n",
                   sec->traceMaxCalls) != 0)
      return -1;
  }
  if (sec->berendsen.str && sec->berendsen.len > 0) {
    if (append_text(dst, dst_size, used, " BERENDSEN\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->berendsen) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->langevin) {
    if (append_text(dst, dst_size, used, " LANGEVIN\n") != 0)
      return -1;
  }
  if (sec->annealing.str && sec->annealing.len > 0) {
    if (append_text(dst, dst_size, used, " ANNEALING\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->annealing) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->annealingIons > 0.0) {
    if (append_fmt(dst, dst_size, used, " ANNEALING IONS\n  %.10g\n",
                   sec->annealingIons) != 0)
      return -1;
  }
  if (sec->annealingElectrons > 0.0) {
    if (append_fmt(dst, dst_size, used, " ANNEALING ELECTRONS\n  %.10g\n",
                   sec->annealingElectrons) != 0)
      return -1;
  }
  if (sec->annealingCell > 0.0) {
    if (append_fmt(dst, dst_size, used, " ANNEALING CELL\n  %.10g\n",
                   sec->annealingCell) != 0)
      return -1;
  }
  if (sec->damping.str && sec->damping.len > 0) {
    if (append_text(dst, dst_size, used, " DAMPING\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->damping) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->dampingIons > 0.0) {
    if (append_fmt(dst, dst_size, used, " DAMPING IONS\n  %.10g\n",
                   sec->dampingIons) != 0)
      return -1;
  }
  if (sec->dampingElectrons > 0.0) {
    if (append_fmt(dst, dst_size, used, " DAMPING ELECTRONS\n  %.10g\n",
                   sec->dampingElectrons) != 0)
      return -1;
  }
  if (sec->dampingCell > 0.0) {
    if (append_fmt(dst, dst_size, used, " DAMPING CELL\n  %.10g\n",
                   sec->dampingCell) != 0)
      return -1;
  }
  if (append_text_keyword_arg(dst, dst_size, used, "HESSIAN", sec->hessian) !=
      0)
    return -1;
  if (append_text_keyword_arg(dst, dst_size, used, "PROJECT", sec->project) !=
      0)
    return -1;
  if (sec->stressTensorSample > 0) {
    if (append_text(dst, dst_size, used, " STRESS TENSOR") != 0)
      return -1;
    if (sec->stressTensorVirial &&
        append_text(dst, dst_size, used, " VIRIAL") != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "\n  %d\n",
                   sec->stressTensorSample) != 0)
      return -1;
  }
  if (sec->classStressSample > 0) {
    if (append_fmt(dst, dst_size, used, " CLASSTRESS\n  %d\n",
                   sec->classStressSample) != 0)
      return -1;
  }
  if (sec->quench) {
    if (append_text(dst, dst_size, used, " QUENCH\n") != 0)
      return -1;
  }
  if (sec->rattle &&
      !(sec->rattleParameters.str && sec->rattleParameters.len > 0)) {
    /* OpenCPMD control_utils reads maxit and epsog on the line after RATTLE;
     * supply control_def defaults (30, 1.0e-6) when rattleParameters is unset. */
    if (append_text(dst, dst_size, used, " RATTLE\n") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "  30 1.0e-6\n") != 0)
      return -1;
  }
  /* OpenCPMD 062582b has no SHAKE keyword in &CPMD; constraints use RATTLE.
   * CPMDCpmdSection.shake stays on the struct for wire compatibility and is
   * not written. */
  if (sec->constraint.str && sec->constraint.len > 0) {
    if (append_text(dst, dst_size, used, " CONSTRAINT\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->constraint) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->trotter.str && sec->trotter.len > 0) {
    if (append_text(dst, dst_size, used, " TROTTER\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->trotter) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->restart) {
    if (append_text(dst, dst_size, used, " RESTART\n") != 0)
      return -1;
  }
  if (sec->printOptions.str && sec->printOptions.len > 0) {
    if (append_text(dst, dst_size, used, " PRINT\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->printOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if ((sec->structureOptions.str && sec->structureOptions.len > 0) ||
      (sec->structureSelection.str && sec->structureSelection.len > 0)) {
    if (append_text(dst, dst_size, used, " STRUCTURE") != 0)
      return -1;
    if (sec->structureOptions.str && sec->structureOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->structureOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->structureSelection.str && sec->structureSelection.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->structureSelection) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->storeOptions.str && sec->storeOptions.len > 0) {
    if (append_text(dst, dst_size, used, " STORE\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->storeOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->storeSelection.str && sec->storeSelection.len > 0 &&
      sec->storeInterval > 0) {
    if (append_text(dst, dst_size, used, " STORE ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->storeSelection) != 0)
      return -1;
    if (sec->storeSelfConsistentInterval > 0) {
      if (append_fmt(dst, dst_size, used, "\n  %d SC=%d\n",
                     sec->storeInterval,
                     sec->storeSelfConsistentInterval) != 0)
        return -1;
    } else if (append_fmt(dst, dst_size, used, "\n  %d\n",
                          sec->storeInterval) != 0) {
      return -1;
    }
  }
  if (append_text_keyword_arg(dst, dst_size, used, "STORE OFF",
                              sec->storeOffSelection) != 0)
    return -1;
  if (sec->restFileCount > 0) {
    int has_samples = sec->restFileSample.str && sec->restFileSample.len > 0;
    if (append_text(dst, dst_size, used,
                    has_samples ? " RESTFILE SAMPLE\n  " : " RESTFILE\n  ") !=
        0)
      return -1;
    if (append_fmt(dst, dst_size, used, "%d\n", sec->restFileCount) != 0)
      return -1;
    if (has_samples) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->restFileSample) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  int has_traj_options = sec->trajectoryOptions.str &&
                         sec->trajectoryOptions.len > 0;
  int has_traj_range = sec->trajectoryRange.str && sec->trajectoryRange.len > 0;
  if (has_traj_options || has_traj_range || sec->trajectorySample > 0) {
    if (append_text(dst, dst_size, used, " TRAJECTORY") != 0)
      return -1;
    if (has_traj_options) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->trajectoryOptions) != 0)
        return -1;
    }
    if (has_traj_range && append_text(dst, dst_size, used, " RANGE") != 0)
      return -1;
    if (sec->trajectorySample > 0 &&
        append_text(dst, dst_size, used, " SAMPLE") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (has_traj_range) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->trajectoryRange) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
    if (sec->trajectorySample > 0 &&
        append_fmt(dst, dst_size, used, "  %d\n", sec->trajectorySample) != 0)
      return -1;
  }
  if (sec->movieSample > 0) {
    if (append_fmt(dst, dst_size, used, " MOVIE SAMPLE\n  %d\n",
                   sec->movieSample) != 0)
      return -1;
  }
  if (sec->movieOff) {
    if (append_text(dst, dst_size, used, " MOVIE OFF\n") != 0)
      return -1;
  }
  if (sec->energyBands) {
    if (append_text(dst, dst_size, used, " ENERGYBANDS\n") != 0)
      return -1;
  }
  if (sec->externalPotential || sec->externalPotentialAdd) {
    if (append_text(dst, dst_size, used, " EXTERNAL POTENTIAL") != 0)
      return -1;
    if (sec->externalPotentialAdd &&
        append_text(dst, dst_size, used, " ADD") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->electrostaticPotential || sec->electrostaticPotentialSample > 0) {
    if (append_text(dst, dst_size, used, " ELECTROSTATIC POTENTIAL") != 0)
      return -1;
    if (sec->electrostaticPotentialSample > 0 &&
        append_fmt(dst, dst_size, used, " SAMPLE=%d",
                   sec->electrostaticPotentialSample) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->dipoleDynamics || sec->dipoleDynamicsSample > 0 ||
      sec->dipoleDynamicsWannier) {
    if (append_text(dst, dst_size, used, " DIPOLE DYNAMICS") != 0)
      return -1;
    if (sec->dipoleDynamicsSample > 0 &&
        append_text(dst, dst_size, used, " SAMPLE") != 0)
      return -1;
    if (sec->dipoleDynamicsWannier &&
        append_text(dst, dst_size, used, " WANNIER") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->dipoleDynamicsSample > 0 &&
        append_fmt(dst, dst_size, used, "  %d\n",
                   sec->dipoleDynamicsSample) != 0)
      return -1;
  }
  if (sec->rhoOut || sec->rhoOutSample > 0 || sec->rhoOutBandsCount > 0) {
    if (append_text(dst, dst_size, used, " RHOOUT") != 0)
      return -1;
    if (sec->rhoOutBandsCount > 0 &&
        append_text(dst, dst_size, used, " BANDS") != 0)
      return -1;
    if (sec->rhoOutSample > 0 &&
        append_fmt(dst, dst_size, used, " SAMPLE=%d", sec->rhoOutSample) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->rhoOutBandsCount > 0) {
      if (append_fmt(dst, dst_size, used, "  %d\n",
                     sec->rhoOutBandsCount) != 0)
        return -1;
      if (sec->rhoOutBands.str && sec->rhoOutBands.len > 0) {
        if (append_text(dst, dst_size, used, "  ") != 0)
          return -1;
        if (append_capn_text(dst, dst_size, used, sec->rhoOutBands) != 0)
          return -1;
        if (append_text(dst, dst_size, used, "\n") != 0)
          return -1;
      }
    }
  }
  if (sec->elf || (sec->elfParameters.str && sec->elfParameters.len > 0)) {
    if (append_text(dst, dst_size, used,
                    (sec->elfParameters.str && sec->elfParameters.len > 0)
                        ? " ELF PARAMETER\n  "
                        : " ELF\n") != 0)
      return -1;
    if (sec->elfParameters.str && sec->elfParameters.len > 0) {
      if (append_capn_text(dst, dst_size, used, sec->elfParameters) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->wannierParameters.str && sec->wannierParameters.len > 0) {
    if (append_text(dst, dst_size, used, " WANNIER PARAMETER\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->wannierParameters) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (append_text_keyword_arg(dst, dst_size, used, "WANNIER OPTIMIZATION",
                              sec->wannierOptimization) != 0)
    return -1;
  if (sec->wannierNproc > 0) {
    if (append_fmt(dst, dst_size, used, " WANNIER NPROC\n  %d\n",
                   sec->wannierNproc) != 0)
      return -1;
  }
  if (sec->wannierRelocalizeInScf) {
    if (append_text(dst, dst_size, used,
                    " WANNIER RELOCALIZE_IN_SCF\n") != 0)
      return -1;
  }
  if (sec->wannierRecomputeDipoleMatricesEvery > 0) {
    if (append_fmt(dst, dst_size, used,
                   " WANNIER RECOMPUTE_DIPOLE_MATRICES_EVERY\n  %d\n",
                   sec->wannierRecomputeDipoleMatricesEvery) != 0)
      return -1;
  }
  if (sec->wannierRelocalizeEvery > 0) {
    if (append_fmt(dst, dst_size, used,
                   " WANNIER RELOCALIZE_EVERY\n  %d\n",
                   sec->wannierRelocalizeEvery) != 0)
      return -1;
  }
  if (append_text_keyword_arg(dst, dst_size, used, "WANNIER TYPE",
                              sec->wannierType) != 0)
    return -1;
  if (sec->wannierReference.str && sec->wannierReference.len > 0) {
    if (append_text(dst, dst_size, used, " WANNIER REFERENCE\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->wannierReference) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->wannierSerial) {
    if (append_text(dst, dst_size, used, " WANNIER SERIAL\n") != 0)
      return -1;
  }
  if (sec->wannierDos) {
    if (append_text(dst, dst_size, used, " WANNIER DOS\n") != 0)
      return -1;
  }
  if (sec->wannierMolecular) {
    if (append_text(dst, dst_size, used, " WANNIER MOLECULAR\n") != 0)
      return -1;
  }
  if (sec->wannierWfnOutOptions.str && sec->wannierWfnOutOptions.len > 0) {
    if (append_text(dst, dst_size, used, " WANNIER WFNOUT ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->wannierWfnOutOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->wannierWfnOutPayload.str && sec->wannierWfnOutPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->wannierWfnOutPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->paraUseMpiInPlace) {
    if (append_text(dst, dst_size, used, " PARA_USE_MPI_IN_PLACE\n") != 0)
      return -1;
  }
  if (sec->paraBuffSize > 0) {
    if (append_fmt(dst, dst_size, used, " PARA_BUFF_SIZE\n  %d\n",
                   sec->paraBuffSize) != 0)
      return -1;
  }
  if (sec->paraStackBuffSize > 0) {
    if (append_fmt(dst, dst_size, used, " PARA_STACK_BUFF_SIZE\n  %d\n",
                   sec->paraStackBuffSize) != 0)
      return -1;
  }
  if (append_text_keyword_arg(dst, dst_size, used, "COMPRESS", sec->compress) !=
      0)
    return -1;
  if (append_text_keyword_arg(dst, dst_size, used, "MEMORY", sec->memory) != 0)
    return -1;
  if (sec->checkMemory) {
    if (append_text(dst, dst_size, used, " CHECK MEMORY\n") != 0)
      return -1;
  }
  if (sec->realSpaceWfn || sec->realSpaceWfnKeep ||
      sec->realSpaceWfnSize > 0.0) {
    if (append_text(dst, dst_size, used, " REAL SPACE WFN") != 0)
      return -1;
    if (sec->realSpaceWfnKeep &&
        append_text(dst, dst_size, used, " KEEP") != 0)
      return -1;
    if (sec->realSpaceWfnSize > 0.0 &&
        append_text(dst, dst_size, used, " SIZE") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->realSpaceWfnSize > 0.0 &&
        append_fmt(dst, dst_size, used, "  %.10g\n",
                   sec->realSpaceWfnSize) != 0)
      return -1;
  }
  if (sec->splineOptions.str && sec->splineOptions.len > 0) {
    if (append_text(dst, dst_size, used, " SPLINE ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->splineOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->splinePoints > 0 &&
        append_fmt(dst, dst_size, used, "  %d\n", sec->splinePoints) != 0)
      return -1;
    if (sec->splineRange > 0.0 &&
        append_fmt(dst, dst_size, used, "  %.10g\n", sec->splineRange) != 0)
      return -1;
  }
  if (sec->finiteDifferences.str && sec->finiteDifferences.len > 0) {
    if (append_text(dst, dst_size, used, " FINITE DIFFERENCES\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->finiteDifferences) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->taskGroups.str && sec->taskGroups.len > 0 &&
      sec->taskGroupsCount > 0) {
    if (append_text(dst, dst_size, used, " TASKGROUPS ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->taskGroups) != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "\n  %d\n",
                   sec->taskGroupsCount) != 0)
      return -1;
  }
  if (sec->distributeFnl.str && sec->distributeFnl.len > 0) {
    if (append_text(dst, dst_size, used, " DISTRIBUTE FNL ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->distributeFnl) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->cpGroups.str && sec->cpGroups.len > 0) {
    if (append_text(dst, dst_size, used, " CP_GROUPS\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->cpGroups) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->fileFusionPayload.str && sec->fileFusionPayload.len > 0) {
    if (append_text(dst, dst_size, used, " FILE FUSION\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->fileFusionPayload) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->fileMergePayload.str && sec->fileMergePayload.len > 0) {
    if (append_text(dst, dst_size, used, " FILE MERGE\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->fileMergePayload) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->fileSeparationPayload.str &&
      sec->fileSeparationPayload.len > 0) {
    if (append_text(dst, dst_size, used, " FILE SEPARATION\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->fileSeparationPayload) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->noReset > 0) {
    if (append_fmt(dst, dst_size, used, " NO_RESET\n  %d\n",
                   sec->noReset) != 0)
      return -1;
  }
  if (sec->filePath.str && sec->filePath.len > 0) {
    if (append_text(dst, dst_size, used, " FILEPATH\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->filePath) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->benchmark.str && sec->benchmark.len > 0) {
    if (append_text(dst, dst_size, used, " BENCHMARK\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->benchmark) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->mirror) {
    if (append_text(dst, dst_size, used, " MIRROR\n") != 0)
      return -1;
  }
  if (sec->shiftPotential.str && sec->shiftPotential.len > 0) {
    if (append_text(dst, dst_size, used, " SHIFT POTENTIAL\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->shiftPotential) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->glocalizationParameters.str &&
      sec->glocalizationParameters.len > 0) {
    if (append_text(dst, dst_size, used,
                    " GLOCALIZATION PARAMETERS\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->glocalizationParameters) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (append_text_keyword_arg(dst, dst_size, used,
                              "GLOCALIZATION OPTIMIZATION",
                              sec->glocalizationOptimization) != 0)
    return -1;
  if (append_text_keyword_arg(dst, dst_size, used, "GFUNCTIONAL TYPE",
                              sec->gfunctionalType) != 0)
    return -1;
  if (sec->spreadRspace.str && sec->spreadRspace.len > 0) {
    if (append_text(dst, dst_size, used, " SPREAD RSPACE=") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->spreadRspace) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (append_text_keyword_arg(dst, dst_size, used, "PIPPO",
                              sec->gUnitarityOptions) != 0)
    return -1;
  if (sec->stepTuning) {
    if (append_text(dst, dst_size, used, " STEP TUNING\n") != 0)
      return -1;
  }
  if (sec->gAntisym || sec->gAntisymPenalty) {
    if (append_text(dst, dst_size, used, " G_ANTISYM") != 0)
      return -1;
    if (sec->gAntisymPenalty &&
        append_text(dst, dst_size, used, " PENALTY") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->gKick) {
    if (append_text(dst, dst_size, used, " G_KICK\n") != 0)
      return -1;
  }
  if (sec->gComplex) {
    if (append_text(dst, dst_size, used, " G_COMPLEX\n") != 0)
      return -1;
  }
  if (sec->gReal) {
    if (append_text(dst, dst_size, used, " G_REAL\n") != 0)
      return -1;
  }
  if (sec->readMatrix) {
    if (append_text(dst, dst_size, used, " READ MATRIX\n") != 0)
      return -1;
  }
  if (sec->gStepTune) {
    if (append_text(dst, dst_size, used, " G_STEP TUNE\n") != 0)
      return -1;
  }
  if (sec->glocWfnOutOptions.str && sec->glocWfnOutOptions.len > 0) {
    if (append_text(dst, dst_size, used, " GLOC WFNOUT ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used,
                         sec->glocWfnOutOptions) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->glocWfnOutPayload.str && sec->glocWfnOutPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->glocWfnOutPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->noGeoCheck) {
    if (append_text(dst, dst_size, used, " NO_GEO_CHECK\n") != 0)
      return -1;
  }
  if (sec->brokenSymmetry) {
    if (append_text(dst, dst_size, used, " BROKEN\n") != 0)
      return -1;
  }
  if (append_text_keyword_arg(dst, dst_size, used, "DISTRIBUTED LINALG",
                              sec->distributedLinalg) != 0)
    return -1;
  if (append_text_keyword_arg(dst, dst_size, used, "LINALG NEWORTHO",
                              sec->linalgNewOrtho) != 0)
    return -1;
  if (sec->disorthoBlockSize > 0) {
    if (append_fmt(dst, dst_size, used, " DISORTHO_BSIZE\n  %d\n",
                   sec->disorthoBlockSize) != 0)
      return -1;
  }
  if (sec->statesBlockSize > 0) {
    if (append_fmt(dst, dst_size, used, " BLOCKSIZE STATES\n  %d\n",
                   sec->statesBlockSize) != 0)
      return -1;
  }
  if (append_text_keyword_arg(dst, dst_size, used, "ALLTOALL",
                              sec->allToAllPrecision) != 0)
    return -1;
  if (sec->gshell) {
    if (append_text(dst, dst_size, used, " GSHELL\n") != 0)
      return -1;
  }
  if (sec->localPotential) {
    if (append_text(dst, dst_size, used, " LOCAL POTENTIAL\n") != 0)
      return -1;
  }
  if (sec->centerMoleculeOff) {
    if (append_text(dst, dst_size, used, " CENTER MOLECULE OFF\n") != 0)
      return -1;
  }
  if (sec->centerMoleculeOn) {
    if (append_text(dst, dst_size, used, " CENTER MOLECULE ON\n") != 0)
      return -1;
  }
  if (sec->diis) {
    if (append_text(dst, dst_size, used, " DIIS\n") != 0)
      return -1;
  }
  if (sec->odiis) {
    if (append_text(dst, dst_size, used, " ODIIS\n") != 0)
      return -1;
  }
  if (sec->pcg) {
    if (append_text(dst, dst_size, used, " PCG\n") != 0)
      return -1;
  }
  if (sec->diagonalization) {
    if (append_text(dst, dst_size, used, " DIAGONALIZATION\n") != 0)
      return -1;
  }
  if (sec->freeEnergy) {
    if (append_text(dst, dst_size, used, " FREE-ENERGY\n") != 0)
      return -1;
  }
  if (sec->_interface) {
    if (append_text(dst, dst_size, used, " INTERFACE\n") != 0)
      return -1;
  }
  if (sec->qmmm) {
    if (append_text(dst, dst_size, used, " QMMM\n") != 0)
      return -1;
  }
  if (sec->bicanonicalEnsemble) {
    if (append_text(dst, dst_size, used, " BICANONICAL ENSEMBLE\n") != 0)
      return -1;
  }
  if (sec->cdft || (sec->cdftOptions.str && sec->cdftOptions.len > 0) ||
      (sec->cdftPayload.str && sec->cdftPayload.len > 0) ||
      (sec->cdftHdaPayload.str && sec->cdftHdaPayload.len > 0)) {
    if (append_text(dst, dst_size, used, " CDFT") != 0)
      return -1;
    if (sec->cdftOptions.str && sec->cdftOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->cdftOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->cdftPayload.str && sec->cdftPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->cdftPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
    if (sec->cdftHdaPayload.str && sec->cdftHdaPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->cdftHdaPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->vgfactor.str && sec->vgfactor.len > 0) {
    if (append_text(dst, dst_size, used, " VGFACTOR\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->vgfactor) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (sec->vMirror) {
    if (append_text(dst, dst_size, used, " VMIRROR\n") != 0)
      return -1;
  }
  if ((sec->combineSystemsOptions.str &&
       sec->combineSystemsOptions.len > 0) ||
      (sec->combineSystemsPayload.str &&
       sec->combineSystemsPayload.len > 0) ||
      (sec->combineSystemsSabPayload.str &&
       sec->combineSystemsSabPayload.len > 0)) {
    if (append_text(dst, dst_size, used, " COMBINE SYSTEMS") != 0)
      return -1;
    if (sec->combineSystemsOptions.str &&
        sec->combineSystemsOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->combineSystemsOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->combineSystemsPayload.str &&
        sec->combineSystemsPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->combineSystemsPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
    if (sec->combineSystemsSabPayload.str &&
        sec->combineSystemsSabPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used,
                           sec->combineSystemsSabPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if ((sec->kshamOptions.str && sec->kshamOptions.len > 0) ||
      (sec->kshamPayload.str && sec->kshamPayload.len > 0)) {
    if (append_text(dst, dst_size, used, " KSHAM") != 0)
      return -1;
    if (sec->kshamOptions.str && sec->kshamOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->kshamOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->kshamPayload.str && sec->kshamPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->kshamPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->czonesSet.str && sec->czonesSet.len > 0) {
    if (append_text(dst, dst_size, used, " CZONES SET\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sec->czonesSet) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if ((sec->woutOptions.str && sec->woutOptions.len > 0) ||
      (sec->woutPayload.str && sec->woutPayload.len > 0)) {
    if (append_text(dst, dst_size, used, " WOUT") != 0)
      return -1;
    if (sec->woutOptions.str && sec->woutOptions.len > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->woutOptions) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (sec->woutPayload.str && sec->woutPayload.len > 0) {
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, sec->woutPayload) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (sec->xfmqcTrajectories > 0) {
    if (append_fmt(dst, dst_size, used, " XFMQC\n  %d\n",
                   sec->xfmqcTrajectories) != 0)
      return -1;
  }
  if (sec->properties) {
    if (append_text(dst, dst_size, used, " PROPERTIES\n") != 0)
      return -1;
  }
  if (append_text_keyword_arg(dst, dst_size, used, "VDW CORRECTION",
                              sec->vdwCorrection) != 0)
    return -1;
  if (append_text_keyword_arg(dst, dst_size, used, "VDW WANNIER",
                              sec->vdwWannier) != 0)
    return -1;
  if (sec->dcacp) {
    if (append_text(dst, dst_size, used, " DCACP\n") != 0)
      return -1;
  }
  if (want_vdw_correction &&
      !(sec->vdwCorrection.str && sec->vdwCorrection.len > 0) &&
      !(sec->vdwWannier.str && sec->vdwWannier.len > 0) && !sec->dcacp) {
    int has_vdw_dir = directives_have_prefix(sec->directives, "VDW");
    if (has_vdw_dir < 0)
      return -1;
    int set_has_vdw = set_directives_have_prefix(sets, "CPMD", "VDW");
    if (set_has_vdw < 0)
      return -1;
    if (!has_vdw_dir && !set_has_vdw) {
      if (append_text(dst, dst_size, used, " VDW CORRECTION\n") != 0)
        return -1;
    }
  }
  if (sec->restartWavefunction) {
    if (append_text(dst, dst_size, used, " RESTART WAVEFUNCTION\n") != 0)
      return -1;
  }
  if (sec->trajectory) {
    if (append_text(dst, dst_size, used, " TRAJECTORY\n") != 0)
      return -1;
  }
  if (append_directives(dst, dst_size, used, sec->directives) != 0)
    return -1;
  int has_filepath = directives_have_prefix(sec->directives, "FILEPATH");
  if (has_filepath < 0)
    return -1;
  int set_has_filepath = set_directives_have_prefix(sets, "CPMD", "FILEPATH");
  if (set_has_filepath < 0)
    return -1;
  if (!has_filepath && !set_has_filepath) {
    if (append_file_path_directive(dst, dst_size, used, file_path) != 0)
      return -1;
  }
  if (append_set_directives_for_section(dst, dst_size, used, sets, "CPMD") != 0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_dft_section(char *dst, size_t dst_size, size_t *used,
                              const struct CPMDDftSection *dft,
                              const char *functional,
                              struct RenderSetList *sets) {
  /* The FUNCTIONAL line below is the resolved functional the configuration
   * records. A second FUNCTIONAL from the directives or a set directive
   * would follow it in the same section. */
  int has_functional = directives_have_prefix(dft->directives, "FUNCTIONAL");
  if (has_functional < 0)
    return -1;
  if (has_functional) {
    g_render_reason = "a FUNCTIONAL directive in the typed &DFT section "
                      "conflicts with the functional cpmdc writes; set "
                      "functional instead";
    return -1;
  }
  if (set_directives_have_prefix(sets, "DFT", "FUNCTIONAL")) {
    g_render_reason = "a DFT.FUNCTIONAL set directive conflicts with the "
                      "functional cpmdc writes; set functional instead";
    return -1;
  }
  if (append_text(dst, dst_size, used, "&DFT\n") != 0)
    return -1;
  if (append_fmt(dst, dst_size, used, " FUNCTIONAL %s\n", functional) != 0)
    return -1;
  if (dft->gcCutoff > 0.0) {
    if (append_fmt(dst, dst_size, used, " GC-CUTOFF\n  %.10g\n",
                   dft->gcCutoff) != 0)
      return -1;
  }
  if (dft->xcDriver.str && dft->xcDriver.len > 0) {
    if (append_text(dst, dst_size, used, " XC_DRIVER\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, dft->xcDriver) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (dft->libxc.str && dft->libxc.len > 0) {
    if (append_text(dst, dst_size, used, " LIBXC\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, dft->libxc) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (dft->lrKernel.str && dft->lrKernel.len > 0) {
    if (append_text(dst, dst_size, used, " LR KERNEL\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, dft->lrKernel) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (dft->refunct.str && dft->refunct.len > 0) {
    if (append_text(dst, dst_size, used, " REFUNCT\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, dft->refunct) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (dft->mtsHighFunc.str && dft->mtsHighFunc.len > 0) {
    if (append_text(dst, dst_size, used, " MTS_HIGH_FUNC\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, dft->mtsHighFunc) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (dft->mtsLowFunc.str && dft->mtsLowFunc.len > 0) {
    if (append_text(dst, dst_size, used, " MTS_LOW_FUNC\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, dft->mtsLowFunc) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (dft->hfx) {
    if (append_text(dst, dst_size, used, " HARTREE-FOCK\n") != 0)
      return -1;
  }
  if (dft->hfxScreening.str && dft->hfxScreening.len > 0) {
    const char *p = dft->hfxScreening.str;
    int len = dft->hfxScreening.len;
    while (len > 0 && isspace((unsigned char)*p)) {
      ++p;
      --len;
    }
    if (len > 0 &&
        (isdigit((unsigned char)*p) || *p == '+' || *p == '-' || *p == '.')) {
      if (append_text(dst, dst_size, used, " HFX-SCREENING RADIUS\n") != 0)
        return -1;
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, dft->hfxScreening) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    } else {
      if (append_text(dst, dst_size, used, " HFX-SCREENING ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, dft->hfxScreening) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (dft->hubbard.str && dft->hubbard.len > 0) {
    if (append_text(dst, dst_size, used, " HUBBARD\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, dft->hubbard) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (dft->alpha > 0.0) {
    if (append_fmt(dst, dst_size, used, " ALPHA\n  %.10g\n", dft->alpha) != 0)
      return -1;
  }
  if (dft->beta > 0.0) {
    if (append_fmt(dst, dst_size, used, " BETA\n  %.10g\n", dft->beta) != 0)
      return -1;
  }
  if (dft->oldCode) {
    if (append_text(dst, dst_size, used, " OLDCODE\n") != 0)
      return -1;
  }
  if (dft->newCode) {
    if (append_text(dst, dst_size, used, " NEWCODE\n") != 0)
      return -1;
  }
  if (dft->correlation.str && dft->correlation.len > 0) {
    if (append_text(dst, dst_size, used, " CORRELATION\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, dft->correlation) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (dft->exchange.str && dft->exchange.len > 0) {
    if (append_text(dst, dst_size, used, " EXCHANGE\n  ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, dft->exchange) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (dft->becke88) {
    if (append_text(dst, dst_size, used, " BECKE88\n") != 0)
      return -1;
  }
  /* EXP05-C: resolve a copy. The section pointer stays const. */
  capn_ptr hubbard = dft->hubbardU.p;
  int nhub = struct_list_len(&hubbard);
  if (nhub < 0)
    return -1;
  if (nhub > 0) {
    /* OpenCPMD &DFT: HUBBARD [NUATM=n] then n blocks of
     *   uatm U alpha nl
     *   shell l   (nl lines)
     * Cap'n stores element/L/U only; emit NUATM and best-effort atom index i+1. */
    if (append_fmt(dst, dst_size, used, " HUBBARD NUATM=%d\n", nhub) != 0)
      return -1;
    for (int i = 0; i < nhub; ++i) {
      struct CPMDHubbardU hub;
      get_CPMDHubbardU(&hub, dft->hubbardU, i);
      /* uatm U alpha nl — alpha default 0; one projector shell with given l. */
      if (append_fmt(dst, dst_size, used, "  %d %.6f 0.0 1\n", i + 1, hub.u) !=
          0)
        return -1;
      if (append_fmt(dst, dst_size, used, "  1 %d\n", hub.l) != 0)
        return -1;
    }
  }
  if (dft->hfxWfcCutoff > 0.0) {
    /* OpenCPMD dftin requires RADIUS on the HFX SCREENING line before reading
     * the numeric screening threshold on the following line. */
    if (append_text(dst, dst_size, used, " HFX SCREENING RADIUS\n") != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "  %.6f\n", dft->hfxWfcCutoff) != 0)
      return -1;
  }
  if (dft->hfxBlock > 0) {
    if (append_fmt(dst, dst_size, used, " HFX_BLOCK_SIZE\n  %d\n",
                   dft->hfxBlock) != 0)
      return -1;
  }
  if (dft->hfxDistribution.str && dft->hfxDistribution.len > 0) {
    /* HFX_DISTRIBUTION BLOCK_CYCLIC|DYNAMIC on the keyword line. */
    if (text_eq_ci(dft->hfxDistribution, "BLOCK-CYCLIC")) {
      if (append_text(dst, dst_size, used,
                      " HFX_DISTRIBUTION BLOCK_CYCLIC\n") != 0)
        return -1;
    } else {
      if (append_text(dst, dst_size, used, " HFX_DISTRIBUTION ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, dft->hfxDistribution) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (append_directives(dst, dst_size, used, dft->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "DFT") != 0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

/* Per-species PP options of the LMAX line: the LOC and SKIP channels. */
static int append_psp_options(char *dst, size_t dst_size, size_t *used,
                              const struct CPMDAtomsPseudopotential *psp);

/* Per-species PP options CPMD reads only from the *file line:
 * KLEINMAN-BYLANDER, RAGGIO=, NLCC, and UPF, which a path ending in .upf
 * takes. On the LMAX line CPMD ignores them: it integrates the projectors by
 * Gauss-Hermite, keeps the default Gaussian width, drops the core charge, and
 * reads a UPF file as its own format. */
static int append_star_options(char *dst, size_t dst_size, size_t *used,
                               const struct CPMDAtomsPseudopotential *psp);

/* CPMD &ATOMS: *filename.psp then LMAX=S|P|D and coordinates (Angstrom). */
static const char *lmax_letter(int lmax) {
  if (lmax <= 0)
    return "S";
  if (lmax == 1)
    return "P";
  if (lmax == 2)
    return "D";
  return "F";
}

static int append_psp_options(char *dst, size_t dst_size, size_t *used,
                              const struct CPMDAtomsPseudopotential *psp) {
  if (psp->loc >= 0) {
    if (append_fmt(dst, dst_size, used, " LOC=%s", lmax_letter(psp->loc)) != 0)
      return -1;
  }
  if (psp->skip >= 0) {
    if (append_fmt(dst, dst_size, used, " SKIP=%s",
                   lmax_letter(psp->skip)) != 0)
      return -1;
  }
  return 0;
}

static int path_is_upf(const struct CPMDAtomsPseudopotential *psp) {
  static const char suffix[] = ".upf";
  if (!psp->path.str || psp->path.len < 4)
    return 0;
  const char *tail = psp->path.str + psp->path.len - 4;
  for (int i = 0; i < 4; ++i)
    if (tolower((unsigned char)tail[i]) != suffix[i])
      return 0;
  return 1;
}

static int append_star_options(char *dst, size_t dst_size, size_t *used,
                               const struct CPMDAtomsPseudopotential *psp) {
  if (psp->kleinmanBylander &&
      append_text(dst, dst_size, used, " KLEINMAN-BYLANDER") != 0)
    return -1;
  if (psp->raggio > 0.0 &&
      append_fmt(dst, dst_size, used, " RAGGIO=%.6f", psp->raggio) != 0)
    return -1;
  if (psp->nonlinearCore && append_text(dst, dst_size, used, " NLCC") != 0)
    return -1;
  if (path_is_upf(psp) && append_text(dst, dst_size, used, " UPF") != 0)
    return -1;
  return 0;
}

static int cstr_eq_ci(const char *a, const char *b) {
  if (!a || !b)
    return 0;
  while (*a && *b) {
    if (tolower((unsigned char)*a) != tolower((unsigned char)*b))
      return 0;
    ++a;
    ++b;
  }
  return *a == '\0' && *b == '\0';
}

static capn_text trim_capn_text(capn_text t) {
  if (!t.str || t.len <= 0)
    return empty_text;
  const char *s = t.str;
  int len = t.len;
  while (len > 0 && isspace((unsigned char)*s)) {
    ++s;
    --len;
  }
  while (len > 0 && isspace((unsigned char)s[len - 1]))
    --len;
  capn_text out = {len, s, t.seg};
  return out;
}

static int is_fix_atom_kind(capn_text kind) {
  capn_text t = trim_capn_text(kind);
  return text_eq_ci(t, "FIX") || text_eq_ci(t, "FIX ATOM") ||
         text_eq_ci(t, "FIX ATOMS");
}

static int is_fix_flag_kind(capn_text kind) {
  capn_text t = trim_capn_text(kind);
  return text_eq_ci(t, "FIX ALL") || text_eq_ci(t, "FIX COM") ||
         text_eq_ci(t, "FIX QM") || text_eq_ci(t, "FIX MM") ||
         text_eq_ci(t, "FIX SOLUTE");
}

static int starts_with_fix_ci(capn_text kind) {
  capn_text t = trim_capn_text(kind);
  if (t.len < 3 || !t.str)
    return 0;
  if (tolower((unsigned char)t.str[0]) != 'f' ||
      tolower((unsigned char)t.str[1]) != 'i' ||
      tolower((unsigned char)t.str[2]) != 'x')
    return 0;
  return t.len == 3 || isspace((unsigned char)t.str[3]);
}

/* Typed &ATOMS blocks beyond pseudopotentials: constraints, isotopes,
 * velocities, dummy atoms, change-bonds, generate. Shared by the plain and
 * geometry-merged renderers. */
static int append_atoms_extras(char *dst, size_t dst_size, size_t *used,
                               struct CPMDAtomsSection *atoms, int n_species) {
  int ncon = struct_list_len(&atoms->constraints.p);
  if (ncon < 0)
    return -1;
  if (ncon > 0) {
    if (append_text(dst, dst_size, used, " CONSTRAINTS\n") != 0)
      return -1;
    int n_struct = 0;
    for (int i = 0; i < ncon; ++i) {
      struct CPMDAtomConstraint con;
      get_CPMDAtomConstraint(&con, atoms->constraints, i);
      if (is_fix_atom_kind(con.kind)) {
        int nat = list32_len(&con.atoms);
        if (nat < 0)
          return -1;
        if (append_text(dst, dst_size, used, "  FIX ATOM\n") != 0)
          return -1;
        if (append_fmt(dst, dst_size, used, "  %d ", nat) != 0)
          return -1;
        if (append_i32_list_inline(dst, dst_size, used, &con.atoms) != 0)
          return -1;
        if (append_text(dst, dst_size, used, "\n") != 0)
          return -1;
      } else if (is_fix_flag_kind(con.kind)) {
        if (append_text(dst, dst_size, used, "  ") != 0)
          return -1;
        if (append_capn_text(dst, dst_size, used, trim_capn_text(con.kind)) !=
            0)
          return -1;
        if (append_text(dst, dst_size, used, "\n") != 0)
          return -1;
      } else if (starts_with_fix_ci(con.kind)) {
        if (append_text(dst, dst_size, used, "  ") != 0)
          return -1;
        if (append_capn_text(dst, dst_size, used, trim_capn_text(con.kind)) !=
            0)
          return -1;
        if (append_text(dst, dst_size, used, "\n") != 0)
          return -1;
        int nat = list32_len(&con.atoms);
        if (nat < 0)
          return -1;
        if (nat > 0) {
          if (append_text(dst, dst_size, used, "  ") != 0)
            return -1;
          if (append_i32_list_inline(dst, dst_size, used, &con.atoms) != 0)
            return -1;
          if (append_text(dst, dst_size, used, "\n") != 0)
            return -1;
        }
      } else {
        ++n_struct;
      }
    }
    if (n_struct > 0) {
      if (append_text(dst, dst_size, used, "  FIX STRUCTURE\n") != 0)
        return -1;
      if (append_fmt(dst, dst_size, used, "  %d\n", n_struct) != 0)
        return -1;
      for (int i = 0; i < ncon; ++i) {
        struct CPMDAtomConstraint con;
        get_CPMDAtomConstraint(&con, atoms->constraints, i);
        if (is_fix_atom_kind(con.kind) || is_fix_flag_kind(con.kind) ||
            starts_with_fix_ci(con.kind))
          continue;
        if (append_text(dst, dst_size, used, "  ") != 0)
          return -1;
        if (append_capn_text(dst, dst_size, used, trim_capn_text(con.kind)) !=
            0)
          return -1;
        if (append_text(dst, dst_size, used, " ") != 0)
          return -1;
        if (append_i32_list_inline(dst, dst_size, used, &con.atoms) != 0)
          return -1;
        if (con.target != 0.0) {
          if (append_fmt(dst, dst_size, used, " %.6f", con.target) != 0)
            return -1;
        }
        if (con.growth != 0.0) {
          if (append_fmt(dst, dst_size, used, " GROWTH %.6f", con.growth) != 0)
            return -1;
        }
        if (append_text(dst, dst_size, used, "\n") != 0)
          return -1;
      }
    }
    if (append_text(dst, dst_size, used, " END CONSTRAINTS\n") != 0)
      return -1;
  }
  int niso = struct_list_len(&atoms->isotopes.p);
  if (niso < 0)
    return -1;
  if (niso > 0) {
    if (append_text(dst, dst_size, used, " ISOTOPE\n") != 0)
      return -1;
    for (int i = 0; i < niso; ++i) {
      struct CPMDIsotope iso;
      get_CPMDIsotope(&iso, atoms->isotopes, i);
      if (append_fmt(dst, dst_size, used, "  %.6f\n", iso.mass) != 0)
        return -1;
    }
  }
  int nvel = struct_list_len(&atoms->velocities.p);
  if (nvel < 0)
    return -1;
  if (nvel > 0) {
    if (append_text(dst, dst_size, used, " VELOCITIES\n") != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "  %d", nvel) != 0)
      return -1;
    for (int i = 0; i < nvel; ++i) {
      struct CPMDAtomVelocity vel;
      get_CPMDAtomVelocity(&vel, atoms->velocities, i);
      if (append_fmt(dst, dst_size, used, " %d", vel.atom) != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    for (int i = 0; i < nvel; ++i) {
      struct CPMDAtomVelocity vel;
      get_CPMDAtomVelocity(&vel, atoms->velocities, i);
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_f64_list_inline(dst, dst_size, used, &vel.velocity) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, " END VELOCITIES\n") != 0)
      return -1;
  }
  int ndum = struct_list_len(&atoms->dummyAtoms.p);
  if (ndum < 0)
    return -1;
  if (ndum > 0) {
    if (append_text(dst, dst_size, used, " DUMMY ATOMS\n") != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "  %d\n", ndum) != 0)
      return -1;
    for (int i = 0; i < ndum; ++i) {
      struct CPMDDummyAtom dummy;
      get_CPMDDummyAtom(&dummy, atoms->dummyAtoms, i);
      if (dummy.type == 1) {
        if (append_text(dst, dst_size, used, "  TYPE1 ") != 0)
          return -1;
        if (append_f64_list_inline(dst, dst_size, used, &dummy.weights) != 0)
          return -1;
        if (append_text(dst, dst_size, used, "\n") != 0)
          return -1;
      } else {
        int ndat = list32_len(&dummy.atoms);
        if (ndat < 0)
          return -1;
        if (append_fmt(dst, dst_size, used, "  TYPE%d %d ", dummy.type,
                       ndat) != 0)
          return -1;
        if (append_i32_list_inline(dst, dst_size, used, &dummy.atoms) != 0)
          return -1;
        if (dummy.type != 2 && dummy.type != 3) {
          if (append_text(dst, dst_size, used, " ") != 0)
            return -1;
          if (append_f64_list_inline(dst, dst_size, used, &dummy.weights) != 0)
            return -1;
        }
        if (append_text(dst, dst_size, used, "\n") != 0)
          return -1;
      }
    }
  }
  int nbond = pointer_list_len(&atoms->changeBonds);
  if (nbond < 0)
    return -1;
  if (nbond > 0) {
    if (append_text(dst, dst_size, used, " CHANGE BONDS\n") != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "  %d\n", nbond) != 0)
      return -1;
    for (int i = 0; i < nbond; ++i) {
      capn_text line = capn_get_text(atoms->changeBonds, i, empty_text);
      if (append_text(dst, dst_size, used, "  ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, line) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  if (atoms->generate) {
    if (append_text(dst, dst_size, used, " GENERATE COORDINATES\n") != 0)
      return -1;
    if (n_species > 0) {
      if (append_text(dst, dst_size, used, " ") != 0)
        return -1;
      for (int i = 0; i < n_species; ++i) {
        if (append_text(dst, dst_size, used, " 1") != 0)
          return -1;
      }
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
  }
  return 0;
}

static int render_atoms_section(char *dst, size_t dst_size, size_t *used,
                                struct CPMDAtomsSection *atoms,
                                struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&ATOMS\n") != 0)
    return -1;
  int npsp = struct_list_len(&atoms->pseudopotentials.p);
  if (npsp < 0)
    return -1;
  for (int i = 0; i < npsp; ++i) {
    struct CPMDAtomsPseudopotential psp;
    get_CPMDAtomsPseudopotential(&psp, atoms->pseudopotentials, i);
    /* path is the PP filename (e.g. O_MT_BLYP.psp); element is Z symbol only.
     * The embed geometry merge keys on this comment; the *file line has no
     * element symbol of its own. */
    if (psp.element.str && psp.element.len > 0) {
      if (append_text(dst, dst_size, used, "!SPECIES ") != 0)
        return -1;
      if (append_capn_text(dst, dst_size, used, psp.element) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, "*") != 0)
      return -1;
    if (psp.path.str && psp.path.len > 0) {
      if (append_capn_text(dst, dst_size, used, psp.path) != 0)
        return -1;
    } else if (psp.element.str && psp.element.len > 0) {
      if (append_capn_text(dst, dst_size, used, psp.element) != 0)
        return -1;
      if (append_text(dst, dst_size, used, ".psp") != 0)
        return -1;
    } else {
      return -1;
    }
    if (append_star_options(dst, dst_size, used, &psp) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, " LMAX=%s",
                   lmax_letter(psp.lmax >= 0 ? psp.lmax : 0)) != 0)
      return -1;
    if (append_psp_options(dst, dst_size, used, &psp) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    /* Coordinate counts filled by geometry merge (see render_deck_with_geometry). */
    if (append_text(dst, dst_size, used, "   0\n") != 0)
      return -1;
  }
  if (append_atoms_extras(dst, dst_size, used, atoms, npsp) != 0)
    return -1;
  if (append_directives(dst, dst_size, used, atoms->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "ATOMS") != 0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

/* Typed long-tail sections (v1.6.0): RESP, EXTE, VECTORS. */
static int render_resp_section(char *dst, size_t dst_size, size_t *used,
                               struct CPMDRespSection *resp,
                               struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&RESP\n") != 0)
    return -1;
  /* OpenCPMD 062582b &RESP reads linear-response tasks (NMR, RAMAN, PHONONS,
   * ...), not RESP charge-fitting WEIGHT/HYPERBOLIC/BETA; hyperbolic ESP
   * charges live in &PROP CHARGES HYPER. CPMDRespSection.restraintStrength,
   * .hyperbolic, and .tightness stay on the struct for wire compatibility and
   * are not written. */
  if (append_directives(dst, dst_size, used, resp->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "RESP") !=
      0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_exte_section(char *dst, size_t dst_size, size_t *used,
                               struct CPMDExteSection *exte,
                               struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&EXTE\n") != 0)
    return -1;
  /* OpenCPMD 062582b &EXTE reads external potential grid data, not EFIELD;
   * uniform electric fields live in &SYSTEM EXTERNAL FIELD.
   * CPMDExteSection.externalField stays on the struct for wire compatibility
   * and is not written. */
  if (append_directives(dst, dst_size, used, exte->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "EXTE") !=
      0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_vectors_section(char *dst, size_t dst_size, size_t *used,
                                  struct CPMDVectorsSection *vectors,
                                  struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&VECTORS\n") != 0)
    return -1;
  /* OpenCPMD 062582b &VECTORS reads coupling vectors (FIXED), not NEWORTHO
   * (LINALG NEWORTHO in &CPMD) or OVERLAP (&RESP). CPMDVectorsSection.newOrtho
   * and .overlap stay on the struct for wire compatibility and are not
   * written. */
  if (append_directives(dst, dst_size, used, vectors->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets,
                                        "VECTORS") != 0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

/* Typed long-tail sections (v1.5.0): PROP, LINRES, PIMD, PATH, TDDFT. */
static int render_prop_section(char *dst, size_t dst_size, size_t *used,
                               struct CPMDPropSection *prop,
                               struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&PROP\n") != 0)
    return -1;
  if (prop->dipoleMoment &&
      append_text(dst, dst_size, used, " DIPOLE MOMENT\n") != 0)
    return -1;
  if (prop->localize && append_text(dst, dst_size, used, " LOCALIZE\n") != 0)
    return -1;
  /* `polarizability` is a request to the session, which runs the linear
   * response (cpmdc_params_wants_polarizability()). POLARIZABILITY of &PROP
   * takes a state count from the next line and works in a PROPERTIES run
   * only, so it is not written. */
  int ncenter = list64_len(&prop->cubecenter);
  if (ncenter < 0)
    return -1;
  if (ncenter > 0) {
    if (append_text(dst, dst_size, used, " CUBECENTER\n ") != 0)
      return -1;
    if (append_f64_list_inline(dst, dst_size, used, &prop->cubecenter) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (prop->cubefileDensity &&
      append_text(dst, dst_size, used, " CUBEFILE DENSITY\n") != 0)
    return -1;
  int norb = list32_len(&prop->cubefileOrbitals);
  if (norb < 0)
    return -1;
  if (norb > 0) {
    if (append_fmt(dst, dst_size, used, " CUBEFILE ORBITALS\n  %d\n ",
                   norb) != 0)
      return -1;
    if (append_i32_list_inline(dst, dst_size, used,
                               &prop->cubefileOrbitals) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  if (prop->chargesGaussian &&
      append_text(dst, dst_size, used, " CHARGES\n") != 0)
    return -1;
  if (append_directives(dst, dst_size, used, prop->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "PROP") !=
      0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_linres_section(char *dst, size_t dst_size, size_t *used,
                                 struct CPMDLinresSection *linres,
                                 struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&LINRES\n") != 0)
    return -1;
  if (linres->convergence > 0.0 &&
      append_fmt(dst, dst_size, used, " CONVERGENCE\n  %g\n",
                 linres->convergence) != 0)
    return -1;
  if (linres->maxSteps > 0 &&
      append_fmt(dst, dst_size, used, " MAXSTEP\n  %d\n",
                 linres->maxSteps) != 0)
    return -1;
  if (linres->hthrs > 0.0 &&
      append_fmt(dst, dst_size, used, " HTHRS\n  %g\n", linres->hthrs) != 0)
    return -1;
  if (append_directives(dst, dst_size, used, linres->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets,
                                        "LINRES") != 0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_pimd_section(char *dst, size_t dst_size, size_t *used,
                               struct CPMDPimdSection *pimd,
                               struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&PIMD\n") != 0)
    return -1;
  if (pimd->replicas > 0 &&
      append_fmt(dst, dst_size, used, " TROTTER DIMENSION\n  %d\n",
                 pimd->replicas) != 0)
    return -1;
  if (pimd->facmass > 0.0 &&
      append_fmt(dst, dst_size, used, " FACMASS\n  %g\n",
                 pimd->facmass) != 0)
    return -1;
  if (pimd->centroidDynamics &&
      append_text(dst, dst_size, used, " CENTROID DYNAMICS\n") != 0)
    return -1;
  if (pimd->normalModes) {
    /* OpenCPMD pi_cntl reads facstage on the line following NORMAL MODES. */
    if (append_text(dst, dst_size, used, " NORMAL MODES\n") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "  1.0\n") != 0)
      return -1;
  }
  if (pimd->staging) {
    /* OpenCPMD pi_cntl reads facstage on the line following STAGING. */
    if (append_text(dst, dst_size, used, " STAGING\n") != 0)
      return -1;
    if (append_text(dst, dst_size, used, "  1.0\n") != 0)
      return -1;
  }
  if (append_directives(dst, dst_size, used, pimd->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "PIMD") !=
      0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_path_section(char *dst, size_t dst_size, size_t *used,
                               struct CPMDPathSection *path,
                               struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&PATH\n") != 0)
    return -1;
  if (path->replicaNumber > 0 &&
      append_fmt(dst, dst_size, used, " REPLICA NUMBER\n  %d\n",
                 path->replicaNumber) != 0)
    return -1;
  /* OpenCPMD 062582b &PATH (pm_cntl) has no SPRING keyword; CPMDPathSection
   * keeps nebSpring on the struct for wire compatibility and does not write
   * it. */
  if (path->factor > 0.0 &&
      append_fmt(dst, dst_size, used, " FACTOR\n  %g\n", path->factor) != 0)
    return -1;
  if (path->nloop > 0 &&
      append_fmt(dst, dst_size, used, " NLOOP\n  %d\n", path->nloop) != 0)
    return -1;
  if (path->alpha > 0.0 &&
      append_fmt(dst, dst_size, used, " ALPHA\n  %g\n", path->alpha) != 0)
    return -1;
  if (append_directives(dst, dst_size, used, path->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "PATH") !=
      0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_tddft_section(char *dst, size_t dst_size, size_t *used,
                                struct CPMDTddftSection *tddft,
                                struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&TDDFT\n") != 0)
    return -1;
  if (tddft->states > 0) {
    /* OpenCPMD tddft_input requires SINGLET, TRIPLET, or MIXED on the STATES
     * line to populate ns_sin / ns_tri / ns_mix. */
    if (append_text(dst, dst_size, used, " STATES SINGLET\n") != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "  %d\n", tddft->states) != 0)
      return -1;
  }
  if (tddft->tammDancoff &&
      append_text(dst, dst_size, used, " TAMM-DANCOFF\n") != 0)
    return -1;
  if (tddft->diagonalizer.str && tddft->diagonalizer.len > 0) {
    if (append_text(dst, dst_size, used, " DIAGONALIZER ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, tddft->diagonalizer) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  /* OpenCPMD 062582b reads CONVERGENCE in &LINRES, not in &TDDFT.
   * CPMDTddftSection.convergence stays on the struct and is not written. */
  if (append_directives(dst, dst_size, used, tddft->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets,
                                        "TDDFT") != 0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static const char *cpmd_dftd3_func(const char *functional) {
  if (!functional || !functional[0])
    return NULL;
  static const struct {
    const char *cpmd_name;
    const char *d3_name;
  } map[] = {
      {"BLYP", "b-lyp"},       {"B3LYP", "b3-lyp"},   {"BP86", "b-p"},
      {"BP", "b-p"},           {"TPSS", "tpss"},      {"PBE", "pbe"},
      {"REVPBE", "revpbe"},    {"PBE0", "pbe0"},      {"HSE06", "hse06"},
      {"REVPBE0", "revpbe0"},  {"CAM-B3LYP", "cam-b3lyp"},
      {"HCTH", "hcth120"},     {"PW91", "pwgga"},     {"OLYP", "o-lyp"},
      {"PBES", "pbesol"},      {"OPBE", "opbe"},
  };
  for (size_t i = 0; i < sizeof(map) / sizeof(map[0]); ++i) {
    if (cstr_eq_ci(functional, map[i].cpmd_name))
      return map[i].d3_name;
  }
  return NULL;
}

static const char *cpmd_s6grimme_func(double s6, const char *functional) {
  if (fabs(s6 - 0.60) < 1.0e-6)
    return "PBE0";
  if (fabs(s6 - 0.75) < 1.0e-6)
    return "PBE";
  if (fabs(s6 - 1.00) < 1.0e-6)
    return "TPSS";
  if (fabs(s6 - 1.05) < 1.0e-6)
    return (functional && (cstr_eq_ci(functional, "BP86") ||
                           cstr_eq_ci(functional, "BP")))
               ? "BP86"
               : "B3LYP";
  if (fabs(s6 - 1.20) < 1.0e-6)
    return "BLYP";
  if (fabs(s6 - 1.25) < 1.0e-6)
    return "REVPBE";
  return NULL;
}

/* Typed &VDW: empirical Grimme dispersion controls (OpenCPMD vdwin/empvdwin). */
static int render_vdw_section(char *dst, size_t dst_size, size_t *used,
                              struct CPMDVdwSection *vdw,
                              const char *functional,
                              struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&VDW\n") != 0)
    return -1;
  int ncell = list32_len(&vdw->vdwCell);
  if (ncell < 0)
    return -1;
  capn_text grimme = trim_capn_text(vdw->grimme);
  int has_grimme = grimme.str && grimme.len > 0;
  int want_empirical = vdw->empiricalCorrection || has_grimme ||
                       vdw->s6 > 0.0 || vdw->vdwCutoff > 0.0 || ncell > 0;
  if (want_empirical) {
    if (append_text(dst, dst_size, used, " EMPIRICAL CORRECTION\n") != 0)
      return -1;
    if (has_grimme) {
      if (text_eq_ci(grimme, "D2") || text_eq_ci(grimme, "DFT-D2")) {
        if (append_text(dst, dst_size, used, "  ALL DFT-D2\n") != 0)
          return -1;
      } else if (text_eq_ci(grimme, "D3") || text_eq_ci(grimme, "DFT-D3")) {
        if (append_text(dst, dst_size, used, "  ALL DFT-D3\n") != 0)
          return -1;
        const char *d3_func = cpmd_dftd3_func(functional);
        if (d3_func) {
          if (append_text(dst, dst_size, used,
                          "  DFT-D3 FUNCTIONAL VERSION=3\n") != 0)
            return -1;
          if (append_fmt(dst, dst_size, used, "   %s\n", d3_func) != 0)
            return -1;
        }
      } else if (text_eq_ci(grimme, "D3BJ") || text_eq_ci(grimme, "D3-BJ") ||
                 text_eq_ci(grimme, "D3(BJ)") ||
                 text_eq_ci(grimme, "DFT-D3(BJ)") ||
                 text_eq_ci(grimme, "DFT-D3BJ")) {
        if (append_text(dst, dst_size, used, "  ALL DFT-D3\n") != 0)
          return -1;
        const char *d3_func = cpmd_dftd3_func(functional);
        if (d3_func) {
          if (append_text(dst, dst_size, used,
                          "  DFT-D3 FUNCTIONAL VERSION=4\n") != 0)
            return -1;
          if (append_fmt(dst, dst_size, used, "   %s\n", d3_func) != 0)
            return -1;
        }
      } else {
        g_render_reason = "vdwParams.grimme must be D2, D3, or D3BJ "
                          "(OpenCPMD ALL DFT-D2 / ALL DFT-D3)";
        return -1;
      }
    }
    if (vdw->s6 > 0.0) {
      const char *s6_func = cpmd_s6grimme_func(vdw->s6, functional);
      if (!s6_func) {
        g_render_reason =
            "vdwParams.s6 / vanDerWaalsS6 must match an OpenCPMD S6GRIMME "
            "table value (0.60, 0.75, 1.00, 1.05, 1.20, 1.25)";
        return -1;
      }
      if (append_text(dst, dst_size, used, "  S6GRIMME\n") != 0)
        return -1;
      if (append_fmt(dst, dst_size, used, "   %s\n", s6_func) != 0)
        return -1;
    }
    if (vdw->vdwCutoff > 0.0) {
      if (append_text(dst, dst_size, used, "  VDW-CUTOFF\n") != 0)
        return -1;
      if (append_fmt(dst, dst_size, used, "   %.6f\n", vdw->vdwCutoff) != 0)
        return -1;
    }
    if (ncell > 0) {
      if (append_text(dst, dst_size, used, "  VDW-CELL\n") != 0)
        return -1;
      if (append_text(dst, dst_size, used, "   ") != 0)
        return -1;
      if (append_i32_list_inline(dst, dst_size, used, &vdw->vdwCell) != 0)
        return -1;
      if (append_text(dst, dst_size, used, "\n") != 0)
        return -1;
    }
    if (append_text(dst, dst_size, used, " END EMPIRICAL CORRECTION\n") != 0)
      return -1;
  }
  /* OpenCPMD 062582b empvdwin has no RADIUS keyword (FRAGMENT RADIUS belongs
   * to WANNIER CORRECTION). CPMDVdwSection.radius stays on the struct for wire
   * compatibility and is not written. */
  if (append_directives(dst, dst_size, used, vdw->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "VDW") != 0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_generic_section(char *dst, size_t dst_size, size_t *used,
                                  const struct CPMDGenericSection *sec,
                                  struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&") != 0)
    return -1;
  if (append_capn_text(dst, dst_size, used, sec->name) != 0)
    return -1;
  if (append_text(dst, dst_size, used, "\n") != 0)
    return -1;
  if (append_directives(dst, dst_size, used, sec->directives) != 0)
    return -1;
  if (sec->name.str && sec->name.len > 0) {
    char section[64];
    size_t n = (size_t)sec->name.len;
    if (n >= sizeof(section))
      return -1;
    memcpy(section, sec->name.str, n);
    section[n] = '\0';
    if (append_set_directives_for_section(dst, dst_size, used, sets, section) !=
        0)
      return -1;
  }
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int append_subsections(char *dst, size_t dst_size, size_t *used,
                              CPMDGenericSection_list subsections) {
  int nsub = struct_list_len(&subsections.p);
  if (nsub < 0)
    return -1;
  for (int i = 0; i < nsub; ++i) {
    struct CPMDGenericSection sub;
    get_CPMDGenericSection(&sub, subsections, i);
    if (!sub.name.str || sub.name.len <= 0)
      return -1;
    if (append_text(dst, dst_size, used, " ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sub.name) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    if (append_directives(dst, dst_size, used, sub.directives) != 0)
      return -1;
    if (append_text(dst, dst_size, used, " END ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, used, sub.name) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
  }
  return 0;
}

static int render_directive_section(char *dst, size_t dst_size, size_t *used,
                                    const char *section,
                                    const struct CPMDDirectiveSection *sec,
                                    struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&") != 0)
    return -1;
  if (append_text(dst, dst_size, used, section) != 0)
    return -1;
  if (append_text(dst, dst_size, used, "\n") != 0)
    return -1;
  if (append_directives(dst, dst_size, used, sec->directives) != 0)
    return -1;
  if (append_subsections(dst, dst_size, used, sec->subsections) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, section) != 0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

static int render_typed_directive_section(char *dst, size_t dst_size,
                                          size_t *used,
                                          const struct CPMDInputSection *sec,
                                          struct RenderSetList *sets) {
#define CPMDC_RENDER_DIRECTIVE_CASE(kind, section_name)                         \
  case CPMDInputSection_##kind: {                                               \
    struct CPMDDirectiveSection body;                                           \
    read_CPMDDirectiveSection(&body, sec->kind);                                \
    return render_directive_section(dst, dst_size, used, section_name, &body,   \
                                    sets);                                      \
  }
  switch (sec->which) {
    CPMDC_RENDER_DIRECTIVE_CASE(atom, "ATOM")
    CPMDC_RENDER_DIRECTIVE_CASE(basis, "BASIS")
    CPMDC_RENDER_DIRECTIVE_CASE(clas, "CLAS")
    CPMDC_RENDER_DIRECTIVE_CASE(eam, "EAM")
    CPMDC_RENDER_DIRECTIVE_CASE(exte, "EXTE")
    CPMDC_RENDER_DIRECTIVE_CASE(hardness, "HARDNESS")
    CPMDC_RENDER_DIRECTIVE_CASE(info, "INFO")
    CPMDC_RENDER_DIRECTIVE_CASE(linres, "LINRES")
    CPMDC_RENDER_DIRECTIVE_CASE(molstates, "MOLSTATES")
    CPMDC_RENDER_DIRECTIVE_CASE(mts, "MTS")
    CPMDC_RENDER_DIRECTIVE_CASE(nlcc, "NLCC")
    CPMDC_RENDER_DIRECTIVE_CASE(path, "PATH")
    CPMDC_RENDER_DIRECTIVE_CASE(pimd, "PIMD")
    CPMDC_RENDER_DIRECTIVE_CASE(potential, "POTENTIAL")
    CPMDC_RENDER_DIRECTIVE_CASE(prop, "PROP")
    CPMDC_RENDER_DIRECTIVE_CASE(ptddft, "PTDDFT")
    CPMDC_RENDER_DIRECTIVE_CASE(resp, "RESP")
    CPMDC_RENDER_DIRECTIVE_CASE(tddft, "TDDFT")
    CPMDC_RENDER_DIRECTIVE_CASE(vdw, "VDW")
    CPMDC_RENDER_DIRECTIVE_CASE(vectors, "VECTORS")
    CPMDC_RENDER_DIRECTIVE_CASE(wavefunction, "WAVEFUNCTION")
  default:
    return -1;
  }
#undef CPMDC_RENDER_DIRECTIVE_CASE
}

static int ascii_ieq_n(const char *a, const char *b, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    if (toupper((unsigned char)a[i]) != toupper((unsigned char)b[i]))
      return 0;
  }
  return 1;
}

static int line_has_word(const char *line, size_t len, const char *word) {
  size_t n = strlen(word);
  for (size_t i = 0; i + n <= len; ++i) {
    if (ascii_ieq_n(line + i, word, n))
      return 1;
  }
  return 0;
}

const char *cpmdc_params_deck_conflict(const char *input_deck) {
  enum { SECTION_OTHER, SECTION_CPMD, SECTION_SYSTEM } section = SECTION_OTHER;
  int dipole_dynamics = 0;
  int kpoints = 0;
  const char *line = input_deck;
  while (line && *line) {
    const char *start = line;
    while (*line && *line != '\n')
      line++;
    size_t len = (size_t)(line - start);
    if (*line == '\n')
      line++;
    while (len > 0 && (*start == ' ' || *start == '\t')) {
      start++;
      len--;
    }
    /* CPMD comments run from '!' through the end of the line. */
    for (size_t i = 0; i < len; ++i) {
      if (start[i] == '!') {
        len = i;
        break;
      }
    }
    while (len > 0 && (start[len - 1] == ' ' || start[len - 1] == '\t' ||
                       start[len - 1] == '\r'))
      len--;
    if (len == 0)
      continue;
    if (*start == '&') {
      size_t name = 1;
      while (name < len && start[name] != ' ' && start[name] != '\t' &&
             start[name] != '\r')
        name++;
      name--;
      if (name == 3 && ascii_ieq_n(start + 1, "END", 3))
        section = SECTION_OTHER;
      else if (name == 4 && ascii_ieq_n(start + 1, "CPMD", 4))
        section = SECTION_CPMD;
      else if (name == 6 && ascii_ieq_n(start + 1, "SYSTEM", 6))
        section = SECTION_SYSTEM;
      else
        section = SECTION_OTHER;
      continue;
    }
    if (section == SECTION_CPMD && line_has_word(start, len, "DIPOLE") &&
        line_has_word(start, len, "DYNAMICS"))
      dipole_dynamics = 1;
    else if (section == SECTION_SYSTEM && len >= 6 &&
             ascii_ieq_n(start, "KPOINT", 6))
      kpoints = 1;
  }
  if (dipole_dynamics && kpoints)
    return "DIPOLE DYNAMICS cannot be combined with KPOINTS, because OpenCPMD "
           "stops in localize2 on a k-point calculation; use a Gamma-point "
           "deck";
  return NULL;
}

int cpmdc_params_reject_unsupported_inputs(const char *functional,
                                           const char *input_deck) {
  if (functional && (strcmp(functional, "PBEoriginal") == 0 ||
                     strcmp(functional, "PBEORIGINAL") == 0 ||
                     strcmp(functional, "pbeoriginal") == 0))
    return -1;
  if (!input_deck)
    return 0;
  const char *line = input_deck;
  while (*line) {
    const char *start = line;
    while (*line && *line != '\n')
      line++;
    size_t len = (size_t)(line - start);
    char buf[128];
    if (len >= sizeof(buf))
      len = sizeof(buf) - 1;
    memcpy(buf, start, len);
    buf[len] = '\0';
    /* Trim leading spaces */
    char *s = buf;
    while (*s == ' ' || *s == '\t')
      s++;
    if (strcmp(s, "N_STREAMS") == 0 || strncmp(s, "N_STREAMS ", 10) == 0)
      return -1;
    if (strstr(s, "PBEoriginal") || strstr(s, "PBEORIGINAL"))
      return -1;
    if (*line == '\n')
      line++;
  }
  return 0;
}




int cpmdc_params_root(const void *params_capnp, size_t params_capnp_size_bytes,
                      struct capn *arena, CPMDParams_ptr *params) {
  if (!params_capnp || params_capnp_size_bytes == 0 || !arena || !params)
    return -1;
  memset(arena, 0, sizeof(*arena));
  memset(params, 0, sizeof(*params));
  if (capn_init_mem(arena, (const uint8_t *)params_capnp,
                    params_capnp_size_bytes, 0) != 0)
    return -1;
  params->p = capn_getp(capn_root(arena), 0, 1);
  if (params->p.type != CAPN_STRUCT) {
    cpmdc_params_release(arena);
    memset(params, 0, sizeof(*params));
    return -1;
  }
  return 0;
}

void cpmdc_params_release(struct capn *arena) {
  if (!arena)
    return;
  capn_free(arena);
  memset(arena, 0, sizeof(*arena));
}

const char *cpmdc_params_text_or(capn_text text, const char *fallback) {
  if (text.str && text.len > 0)
    return text.str;
  return fallback ? fallback : "";
}

int cpmdc_params_has_explicit_charge(CPMDParams_ptr params) {
  if (params.p.type != CAPN_STRUCT)
    return 0;
  struct CPMDParams view;
  read_CPMDParams(&view, params);
  if (view.hasCharge || view.charge != 0)
    return 1;
  int nsec = struct_list_len(&view.inputSections.p);
  if (nsec <= 0)
    return 0;
  for (int i = 0; i < nsec; ++i) {
    struct CPMDInputSection sec;
    get_CPMDInputSection(&sec, view.inputSections, i);
    if (sec.which == CPMDInputSection_system) {
      struct CPMDSystemSection body;
      read_CPMDSystemSection(&body, sec.system);
      if (system_charge_is_explicit(&body))
        return 1;
    }
  }
  return 0;
}

int cpmdc_params_typed_scalars(CPMDParams_ptr params,
                               CPMDCTypedScalars *typed) {
  if (params.p.type == CAPN_NULL || !typed)
    return -1;
  struct CPMDParams view;
  read_CPMDParams(&view, params);
  struct ResolvedScalars resolved;
  if (resolve_scalars(&view, NULL, &resolved) != 0)
    return -1;
  *typed = resolved.typed;
  return 0;
}

/* A default free-energy deck asks for every Lanczos root.
 * OpenCPMD tightens the beta^2 bound as the density residual falls.
 * The last line of that table is 1.0e-17 below a residual of 1.2e-3.
 * One Friesner cycle in a Krylov space of 6 leaves the free-energy OH
 * cell at DRHOMAX 6.234E-06 after 400 steps, with B2MAX 2.865E-11 and
 * 6 of 8 states inside the bound, so CONVERGENCE ORBITALS 1.0e-6 is
 * never met. Without tools/opencpmd_lanczos_gzero.patch, a Krylov space
 * of 24 makes state 8 NaN on the first diagonalization of that cell. Six
 * cycles in a Krylov space of 12, on the same table and with every root
 * requested, reach DRHOMAX 9.694E-07 at step 129, with B2MAX 9.746E-18,
 * 8 of 8 states, and an electronic gradient of 9.69383E-07. The lines
 * below are that deck. */
static void arm_default_free_energy_lanczos(struct CPMDCpmdSection *sec) {
  static const char options[] = "ALL";
  static const char table[] =
      "6 12 -1 1.0e-7\n"
      "  0.1 1.0e-8\n"
      "  0.07 1.0e-10\n"
      "  0.05 1.0e-11\n"
      "  0.02 1.0e-12\n"
      "  0.01 1.0e-13\n"
      "  0.007 1.0e-14\n"
      "  0.004 1.0e-15\n"
      "  0.002 1.0e-16\n"
      "  0.0012 1.0e-17";
  sec->lanczosDiagonalizationOptions.str = options;
  sec->lanczosDiagonalizationOptions.len = (int)(sizeof(options) - 1);
  sec->lanczosParametersCount = 10;
  sec->lanczosParametersPayload.str = table;
  sec->lanczosParametersPayload.len = (int)(sizeof(table) - 1);
}

int cpmdc_params_effective_config_ov(CPMDParams_ptr params,
                                     const CPMDCScalarOverrides *overrides,
                                     char *functional, size_t functional_size,
                                     double *cutoff_ry, int *charge,
                                     int *multiplicity) {
  if (params.p.type == CAPN_NULL || !functional || functional_size == 0 ||
      !cutoff_ry || !charge || !multiplicity)
    return -1;
  struct CPMDParams view;
  read_CPMDParams(&view, params);
  struct ResolvedScalars resolved;
  if (resolve_scalars(&view, overrides, &resolved) != 0)
    return -1;
  snprintf(functional, functional_size, "%s", resolved.functional);
  *cutoff_ry = resolved.cutoff_ry;
  *charge = resolved.charge;
  *multiplicity = resolved.multiplicity;
  return 0;
}

int cpmdc_params_effective_config(CPMDParams_ptr params, char *functional,
                                  size_t functional_size, double *cutoff_ry,
                                  int *charge, int *multiplicity) {
  return cpmdc_params_effective_config_ov(params, NULL, functional,
                                          functional_size, cutoff_ry, charge,
                                          multiplicity);
}

int cpmdc_params_render_input_deck(CPMDParams_ptr params, char *dst,
                                   size_t dst_size) {
  return cpmdc_params_render_input_deck_ov(params, NULL, dst, dst_size);
}

int cpmdc_params_render_input_deck_alloc(CPMDParams_ptr params,
                                         const CPMDCScalarOverrides *overrides,
                                         char **deck) {
  size_t cap = 4096u;
  char *buf = NULL;
  if (!deck)
    return -1;
  *deck = NULL;
  if (params.p.type == CAPN_NULL)
    return -1;
  for (int attempt = 0; attempt < 24; ++attempt) {
    char *next = (char *)realloc(buf, cap);
    if (!next) {
      free(buf);
      return -1;
    }
    buf = next;
    if (cpmdc_params_render_input_deck_ov(params, overrides, buf, cap) == 0) {
      *deck = buf;
      return 0;
    }
    if (!g_deck_overflow || cap > (SIZE_MAX / 2u)) {
      free(buf);
      return -1;
    }
    cap *= 2u;
  }
  free(buf);
  return -1;
}

/* A raw block that already opens a section is that section. The name is
 * compared case-insensitively and must end at a non-letter, so &DFT does
 * not match &DFTFOO. */
static int raw_section_name_is(const char *s, size_t n, const char *name) {
  size_t nlen = strlen(name);
  if (!s || n < nlen + 1 || s[0] != '&')
    return 0;
  for (size_t i = 0; i < nlen; ++i) {
    char c = s[1 + i];
    if (c >= 'a' && c <= 'z')
      c = (char)(c - 'a' + 'A');
    if (c != name[i])
      return 0;
  }
  if (nlen + 1 < n) {
    char c = s[nlen + 1];
    if ((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z'))
      return 0;
  }
  return 1;
}

static void note_raw_sections(const char *s, size_t n, int *has_system,
                              int *has_cpmd, int *has_dft, int *has_atoms) {
  size_t i = 0;
  if (!s)
    return;
  while (i < n) {
    size_t line = i;
    while (line < n && (s[line] == ' ' || s[line] == '\t'))
      line++;
    if (line < n && s[line] == '&') {
      const char *at = s + line;
      size_t left = n - line;
      if (raw_section_name_is(at, left, "SYSTEM"))
        *has_system = 1;
      else if (raw_section_name_is(at, left, "CPMD"))
        *has_cpmd = 1;
      else if (raw_section_name_is(at, left, "DFT"))
        *has_dft = 1;
      else if (raw_section_name_is(at, left, "ATOMS"))
        *has_atoms = 1;
    }
    while (i < n && s[i] != '\n')
      i++;
    if (i < n)
      i++;
  }
}

static void note_capn_sections(capn_text block, int *has_system, int *has_cpmd,
                               int *has_dft, int *has_atoms) {
  note_raw_sections(block.str, block.len, has_system, has_cpmd, has_dft,
                    has_atoms);
}

int cpmdc_params_render_input_deck_ov(CPMDParams_ptr params,
                                      const CPMDCScalarOverrides *overrides,
                                      char *dst, size_t dst_size) {
  g_deck_overflow = 0;
  g_render_reason = NULL;
  struct ConstantCutoffRequest cc = constant_cutoff_request(overrides);
  if (params.p.type == CAPN_NULL || !dst || dst_size == 0)
    return -1;
  dst[0] = '\0';
  size_t used = 0;

  struct CPMDParams view;
  read_CPMDParams(&view, params);

  if (view.title.str && view.title.len > 0) {
    if (append_text(dst, dst_size, &used, "! ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, &used, view.title) != 0)
      return -1;
    if (append_text(dst, dst_size, &used, "\n\n") != 0)
      return -1;
  }

  int nblocks = pointer_list_len(&view.inputBlocks);
  if (nblocks < 0)
    return -1;
  for (int i = 0; i < nblocks; ++i) {
    capn_text block = capn_get_text(view.inputBlocks, i, empty_text);
    if (append_capn_text(dst, dst_size, &used, block) != 0)
      return -1;
    if (append_text(dst, dst_size, &used, "\n\n") != 0)
      return -1;
  }

  const char *task = cpmdc_params_text_or(view.task, "gradient");
  capn_text file_path = selected_file_path(&view);
  struct ResolvedScalars scalars;
  if (resolve_scalars(&view, overrides, &scalars) != 0)
    return -1;
  const char *functional = scalars.functional;
  double cutoff = scalars.cutoff_ry;
  int charge = scalars.charge;
  int mult = scalars.multiplicity;
  int mult_line = multiplicity_line(&view, overrides, &scalars);

  int has_system = 0, has_cpmd = 0, has_dft = 0, has_atoms = 0;
  for (int i = 0; i < nblocks; ++i) {
    capn_text block = capn_get_text(view.inputBlocks, i, empty_text);
    note_capn_sections(block, &has_system, &has_cpmd, &has_dft, &has_atoms);
  }
  int nsec = struct_list_len(&view.inputSections.p);
  if (nsec < 0)
    return -1;
  int spin_polarized = mult > 1;
  int want_vdw_correction = 0;
  for (int i = 0; i < nsec; ++i) {
    struct CPMDInputSection sec;
    get_CPMDInputSection(&sec, view.inputSections, i);
    if (!spin_polarized && sec.which == CPMDInputSection_dft) {
      struct CPMDDftSection body;
      read_CPMDDftSection(&body, sec.dft);
      spin_polarized = body.lsd;
    }
    if (!want_vdw_correction && sec.which == CPMDInputSection_vdwParams) {
      struct CPMDVdwSection vdw;
      read_CPMDVdwSection(&vdw, sec.vdwParams);
      int ncell = list32_len(&vdw.vdwCell);
      if (ncell < 0)
        return -1;
      capn_text grimme = trim_capn_text(vdw.grimme);
      if (vdw.empiricalCorrection || (grimme.str && grimme.len > 0) ||
          vdw.s6 > 0.0 || vdw.vdwCutoff > 0.0 || ncell > 0 ||
          (overrides && overrides->vdw_s6 > 0.0))
        want_vdw_correction = 1;
    }
  }
  int cluster_hfx =
      deck_needs_cluster_hfx(functional);
  struct RenderSetList sets;
  if (collect_set_directives(view.inputSections, &sets) != 0)
    return -1;

  for (int i = 0; i < nsec; ++i) {
    struct CPMDInputSection sec;
    get_CPMDInputSection(&sec, view.inputSections, i);
    switch (sec.which) {
    case CPMDInputSection_generic: {
      struct CPMDGenericSection body;
      read_CPMDGenericSection(&body, sec.generic);
      if (render_generic_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_system: {
      struct CPMDSystemSection body;
      read_CPMDSystemSection(&body, sec.system);
      has_system = 1;
      body.cutOffRy = cutoff;
      body.charge = charge;
      body.multiplicity = mult_line;
      if (render_system_section(dst, dst_size, &used, &body, cutoff, charge,
                                cluster_hfx, &sets, &cc) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_cpmd: {
      struct CPMDCpmdSection body;
      read_CPMDCpmdSection(&body, sec.cpmd);
      has_cpmd = 1;
      if (overrides && overrides->free_energy) {
        if (!body.freeEnergy)
          body.freeEnergy = 1;
        if (overrides->temperature_electron > 0.0 &&
            body.temperatureElectron <= 0.0)
          body.temperatureElectron = overrides->temperature_electron;
      }
      if (render_cpmd_section(dst, dst_size, &used, &body, task, file_path,
                              spin_polarized, want_vdw_correction, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_dft: {
      struct CPMDDftSection body;
      read_CPMDDftSection(&body, sec.dft);
      has_dft = 1;
      if (render_dft_section(dst, dst_size, &used, &body, functional, &sets) !=
          0)
        return -1;
      break;
    }
    case CPMDInputSection_atoms: {
      struct CPMDAtomsSection body;
      read_CPMDAtomsSection(&body, sec.atoms);
      has_atoms = 1;
      if (render_atoms_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_vdwParams: {
      struct CPMDVdwSection vdw_body;
      read_CPMDVdwSection(&vdw_body, sec.vdwParams);
      if (overrides && overrides->vdw_s6 > 0.0 && vdw_body.s6 <= 0.0)
        vdw_body.s6 = overrides->vdw_s6;
      if (render_vdw_section(dst, dst_size, &used, &vdw_body, functional,
                             &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_propParams: {
      struct CPMDPropSection body;
      read_CPMDPropSection(&body, sec.propParams);
      if (render_prop_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_linresParams: {
      struct CPMDLinresSection body;
      read_CPMDLinresSection(&body, sec.linresParams);
      if (render_linres_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_pimdParams: {
      struct CPMDPimdSection body;
      read_CPMDPimdSection(&body, sec.pimdParams);
      if (render_pimd_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_pathParams: {
      struct CPMDPathSection body;
      read_CPMDPathSection(&body, sec.pathParams);
      if (render_path_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_tddftParams: {
      struct CPMDTddftSection body;
      read_CPMDTddftSection(&body, sec.tddftParams);
      if (render_tddft_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_respParams: {
      struct CPMDRespSection body;
      read_CPMDRespSection(&body, sec.respParams);
      if (render_resp_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_exteParams: {
      struct CPMDExteSection body;
      read_CPMDExteSection(&body, sec.exteParams);
      if (render_exte_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_vectorsParams: {
      struct CPMDVectorsSection body;
      read_CPMDVectorsSection(&body, sec.vectorsParams);
      if (render_vectors_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_set: {
      break;
    }
    case CPMDInputSection_raw:
      note_capn_sections(sec.raw, &has_system, &has_cpmd, &has_dft, &has_atoms);
      if (append_capn_text(dst, dst_size, &used, sec.raw) != 0)
        return -1;
      if (append_text(dst, dst_size, &used, "\n\n") != 0)
        return -1;
      break;
    case CPMDInputSection_atom:
    case CPMDInputSection_basis:
    case CPMDInputSection_clas:
    case CPMDInputSection_eam:
    case CPMDInputSection_exte:
    case CPMDInputSection_hardness:
    case CPMDInputSection_info:
    case CPMDInputSection_linres:
    case CPMDInputSection_molstates:
    case CPMDInputSection_mts:
    case CPMDInputSection_nlcc:
    case CPMDInputSection_path:
    case CPMDInputSection_pimd:
    case CPMDInputSection_potential:
    case CPMDInputSection_prop:
    case CPMDInputSection_ptddft:
    case CPMDInputSection_resp:
    case CPMDInputSection_tddft:
    case CPMDInputSection_vdw:
    case CPMDInputSection_vectors:
    case CPMDInputSection_wavefunction:
      if (render_typed_directive_section(dst, dst_size, &used, &sec, &sets) != 0)
        return -1;
      break;
    default:
      return -1;
    }
  }

  if (!has_cpmd) {
    struct CPMDCpmdSection def;
    memset(&def, 0, sizeof(def));
    def.optimizeWavefunction = 1;
    def.convergenceOrbitals = 1.0e-6;
    if (overrides && overrides->free_energy) {
      def.freeEnergy = 1;
      if (overrides->temperature_electron > 0.0)
        def.temperatureElectron = overrides->temperature_electron;
      arm_default_free_energy_lanczos(&def);
    }
    if (render_cpmd_section(dst, dst_size, &used, &def, task, file_path,
                            spin_polarized, want_vdw_correction, &sets) != 0)
      return -1;
  }
  if (!has_system) {
    struct CPMDSystemSection def;
    int emit_symmetry = (caller_asked_isolated(&sets) || cluster_hfx) ? 1 : 0;
    memset(&def, 0, sizeof(def));
    def.symmetry = 0;
    def.angstrom = 1;
    def.cutOffRy = cutoff;
    def.charge = charge;
    def.multiplicity = mult_line;
    if (render_system_section_with_cell(dst, dst_size, &used, &def, cutoff,
                                        charge, NULL, 0, cluster_hfx, &sets, emit_symmetry,
                                        0, &cc) != 0)
      return -1;
  }
  if (!has_dft) {
    struct CPMDDftSection def;
    memset(&def, 0, sizeof(def));
    if (render_dft_section(dst, dst_size, &used, &def, functional, &sets) != 0)
      return -1;
  }
  if (!has_atoms) {
    struct CPMDAtomsSection def;
    memset(&def, 0, sizeof(def));
    if (render_atoms_section(dst, dst_size, &used, &def, &sets) != 0)
      return -1;
  }
  if (render_remaining_set_sections(dst, dst_size, &used, &sets) != 0)
    return -1;
  if (constant_cutoff_unplaced(&cc))
    return -1;

  return 0;
}

static int element_z(const char *sym, size_t len) {
  if (!sym || len == 0)
    return -1;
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
  char normalized[3] = {'\0', '\0', '\0'};
  size_t used = 0;
  for (size_t i = 0; i < len && used < 2; ++i) {
    unsigned char c = (unsigned char)sym[i];
    if (c == '\0' || isspace(c))
      break;
    if (!isalpha(c))
      return -1;
    normalized[used++] = (char)ascii_upper(c);
  }
  if (used == 0)
    return -1;
  for (size_t i = 0; i < sizeof(symbols) / sizeof(symbols[0]); ++i) {
    if (strcmp(normalized, symbols[i]) == 0)
      return (int)i + 1;
  }
  return -1;
}

static int render_atoms_with_geometry(char *dst, size_t dst_size, size_t *used,
                                      struct CPMDAtomsSection *atoms,
                                      int n_atoms, const double *pos,
                                      const int *z,
                                      struct RenderSetList *sets) {
  if (append_text(dst, dst_size, used, "&ATOMS\n") != 0)
    return -1;
  int npsp = struct_list_len(&atoms->pseudopotentials.p);
  if (npsp < 0)
    return -1;
  if (npsp == 0) {
    /* Default BLYP PPs for H/O when Cap'n Proto omits atoms list. */
    static const struct {
      int z;
      const char *path;
      const char *lmax;
    } defs[] = {{8, "O_MT_BLYP.psp", "P"}, {1, "H_CVB_BLYP.psp", "S"}};
    int covered = 0;
    int emitted_species = 0;
    for (size_t d = 0; d < sizeof(defs) / sizeof(defs[0]); ++d) {
      int count = 0;
      for (int j = 0; j < n_atoms; ++j)
        if (z[j] == defs[d].z)
          ++count;
      if (count == 0)
        continue;
      ++emitted_species;
      covered += count;
      if (append_fmt(dst, dst_size, used, "*%s\n LMAX=%s\n   %d\n", defs[d].path,
                     defs[d].lmax, count) != 0)
        return -1;
      for (int j = 0; j < n_atoms; ++j) {
        if (z[j] != defs[d].z)
          continue;
        if (append_fmt(dst, dst_size, used, "  %.6f  %.6f  %.6f\n", pos[3 * j],
                       pos[3 * j + 1], pos[3 * j + 2]) != 0)
          return -1;
      }
    }
    if (covered != n_atoms)
      return -1;
    if (append_atoms_extras(dst, dst_size, used, atoms, emitted_species) != 0)
      return -1;
    if (append_directives(dst, dst_size, used, atoms->directives) != 0)
      return -1;
    if (append_set_directives_for_section(dst, dst_size, used, sets, "ATOMS") !=
        0)
      return -1;
    return append_text(dst, dst_size, used, "&END\n\n");
  }
  int covered = 0;
  int emitted_species = 0;
  for (int i = 0; i < npsp; ++i) {
    struct CPMDAtomsPseudopotential psp;
    get_CPMDAtomsPseudopotential(&psp, atoms->pseudopotentials, i);
    int zz = element_z(psp.element.str, (size_t)psp.element.len);
    if (zz < 0)
      return -1;
    int count = 0;
    for (int j = 0; j < n_atoms; ++j)
      if (z[j] == zz)
        ++count;
    if (count == 0)
      continue;
    ++emitted_species;
    covered += count;
    if (append_text(dst, dst_size, used, "*") != 0)
      return -1;
    if (psp.path.str && psp.path.len > 0) {
      if (append_capn_text(dst, dst_size, used, psp.path) != 0)
        return -1;
    } else {
      return -1;
    }
    if (append_star_options(dst, dst_size, used, &psp) != 0)
      return -1;
    if (append_text(dst, dst_size, used, "\n") != 0)
      return -1;
    {
      int lmax = psp.lmax;
      if (lmax < 0)
        lmax = zz == 14 ? 2 : (zz == 8 ? 1 : 0);
      if (append_fmt(dst, dst_size, used, " LMAX=%s", lmax_letter(lmax)) != 0)
        return -1;
    }
    /* Strasbourg Si pseudopotential is d-channel with the local projector
     * on d. An omitted loc must not drop LOC and leave the default s. */
    if (zz == 14 && psp.loc < 0 &&
        append_text(dst, dst_size, used, " LOC=D") != 0)
      return -1;
    if (append_psp_options(dst, dst_size, used, &psp) != 0)
      return -1;
    if (append_fmt(dst, dst_size, used, "\n   %d\n", count) != 0)
      return -1;
    for (int j = 0; j < n_atoms; ++j) {
      if (z[j] != zz)
        continue;
      if (append_fmt(dst, dst_size, used, "  %.6f  %.6f  %.6f\n", pos[3 * j],
                     pos[3 * j + 1], pos[3 * j + 2]) != 0)
        return -1;
    }
  }
  if (covered != n_atoms)
    return -1;
  if (append_atoms_extras(dst, dst_size, used, atoms, emitted_species) != 0)
    return -1;
  if (append_directives(dst, dst_size, used, atoms->directives) != 0)
    return -1;
  if (append_set_directives_for_section(dst, dst_size, used, sets, "ATOMS") != 0)
    return -1;
  return append_text(dst, dst_size, used, "&END\n\n");
}

int cpmdc_params_render_deck_with_geometry(
    CPMDParams_ptr params, int n_atoms, const double *positions_ang,
    const int *atomic_numbers, const double *cell_ang, int has_cell, char *dst,
    size_t dst_size) {
  return cpmdc_params_render_deck_with_geometry_ov(
      params, NULL, n_atoms, positions_ang, atomic_numbers, cell_ang, has_cell,
      dst, dst_size);
}

int cpmdc_params_render_deck_with_geometry_ov(
    CPMDParams_ptr params, const CPMDCScalarOverrides *overrides, int n_atoms,
    const double *positions_ang, const int *atomic_numbers,
    const double *cell_ang, int has_cell, char *dst, size_t dst_size) {
  g_deck_overflow = 0;
  g_render_reason = NULL;
  struct ConstantCutoffRequest cc = constant_cutoff_request(overrides);
  if (params.p.type == CAPN_NULL || !dst || dst_size == 0 || n_atoms <= 0 ||
      !positions_ang || !atomic_numbers)
    return -1;
  dst[0] = '\0';
  size_t used = 0;
  struct CPMDParams view;
  read_CPMDParams(&view, params);

  if (view.title.str && view.title.len > 0) {
    if (append_text(dst, dst_size, &used, "! ") != 0)
      return -1;
    if (append_capn_text(dst, dst_size, &used, view.title) != 0)
      return -1;
    if (append_text(dst, dst_size, &used, "\n\n") != 0)
      return -1;
  }

  int nblocks = pointer_list_len(&view.inputBlocks);
  if (nblocks < 0)
    return -1;
  for (int i = 0; i < nblocks; ++i) {
    capn_text block = capn_get_text(view.inputBlocks, i, empty_text);
    if (append_capn_text(dst, dst_size, &used, block) != 0)
      return -1;
    if (append_text(dst, dst_size, &used, "\n\n") != 0)
      return -1;
  }

  const char *task = cpmdc_params_text_or(view.task, "gradient");
  capn_text file_path = selected_file_path(&view);
  struct ResolvedScalars scalars;
  if (resolve_scalars(&view, overrides, &scalars) != 0)
    return -1;
  const char *functional = scalars.functional;
  double cutoff = scalars.cutoff_ry;
  int charge = scalars.charge;
  int mult = scalars.multiplicity;
  int mult_line = multiplicity_line(&view, overrides, &scalars);

  int has_system = 0, has_cpmd = 0, has_dft = 0, has_atoms = 0;
  for (int i = 0; i < nblocks; ++i) {
    capn_text block = capn_get_text(view.inputBlocks, i, empty_text);
    note_capn_sections(block, &has_system, &has_cpmd, &has_dft, &has_atoms);
  }
  int nsec = struct_list_len(&view.inputSections.p);
  if (nsec < 0)
    return -1;
  int spin_polarized = mult > 1;
  int want_vdw_correction = 0;
  for (int i = 0; i < nsec; ++i) {
    struct CPMDInputSection sec;
    get_CPMDInputSection(&sec, view.inputSections, i);
    if (!spin_polarized && sec.which == CPMDInputSection_dft) {
      struct CPMDDftSection body;
      read_CPMDDftSection(&body, sec.dft);
      spin_polarized = body.lsd;
    }
    if (!want_vdw_correction && sec.which == CPMDInputSection_vdwParams) {
      struct CPMDVdwSection vdw;
      read_CPMDVdwSection(&vdw, sec.vdwParams);
      int ncell = list32_len(&vdw.vdwCell);
      if (ncell < 0)
        return -1;
      capn_text grimme = trim_capn_text(vdw.grimme);
      if (vdw.empiricalCorrection || (grimme.str && grimme.len > 0) ||
          vdw.s6 > 0.0 || vdw.vdwCutoff > 0.0 || ncell > 0 ||
          (overrides && overrides->vdw_s6 > 0.0))
        want_vdw_correction = 1;
    }
  }
  int cluster_hfx =
      deck_needs_cluster_hfx(functional);
  struct RenderSetList sets;
  if (collect_set_directives(view.inputSections, &sets) != 0)
    return -1;

  struct CPMDAtomsSection atoms_body;
  memset(&atoms_body, 0, sizeof(atoms_body));

  for (int i = 0; i < nsec; ++i) {
    struct CPMDInputSection sec;
    get_CPMDInputSection(&sec, view.inputSections, i);
    switch (sec.which) {
    case CPMDInputSection_generic: {
      struct CPMDGenericSection body;
      read_CPMDGenericSection(&body, sec.generic);
      if (render_generic_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_system: {
      struct CPMDSystemSection body;
      read_CPMDSystemSection(&body, sec.system);
      has_system = 1;
      body.cutOffRy = cutoff;
      body.charge = charge;
      body.multiplicity = mult_line;
      if (render_system_section_with_cell(
              dst, dst_size, &used, &body, cutoff, charge,
              has_cell ? cell_ang : NULL, has_cell ? 9 : 0, cluster_hfx, &sets, 1,
              has_cell ? 1 : 0, &cc) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_cpmd: {
      struct CPMDCpmdSection body;
      read_CPMDCpmdSection(&body, sec.cpmd);
      has_cpmd = 1;
      if (overrides && overrides->free_energy) {
        if (!body.freeEnergy)
          body.freeEnergy = 1;
        if (overrides->temperature_electron > 0.0 &&
            body.temperatureElectron <= 0.0)
          body.temperatureElectron = overrides->temperature_electron;
      }
      if (render_cpmd_section(dst, dst_size, &used, &body, task, file_path,
                              spin_polarized, want_vdw_correction, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_dft: {
      struct CPMDDftSection body;
      read_CPMDDftSection(&body, sec.dft);
      has_dft = 1;
      if (render_dft_section(dst, dst_size, &used, &body, functional, &sets) !=
          0)
        return -1;
      break;
    }
    case CPMDInputSection_atoms: {
      read_CPMDAtomsSection(&atoms_body, sec.atoms);
      has_atoms = 1;
      if (render_atoms_with_geometry(dst, dst_size, &used, &atoms_body, n_atoms,
                                     positions_ang, atomic_numbers, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_vdwParams: {
      struct CPMDVdwSection vdw_body;
      read_CPMDVdwSection(&vdw_body, sec.vdwParams);
      if (overrides && overrides->vdw_s6 > 0.0 && vdw_body.s6 <= 0.0)
        vdw_body.s6 = overrides->vdw_s6;
      if (render_vdw_section(dst, dst_size, &used, &vdw_body, functional,
                             &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_propParams: {
      struct CPMDPropSection body;
      read_CPMDPropSection(&body, sec.propParams);
      if (render_prop_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_linresParams: {
      struct CPMDLinresSection body;
      read_CPMDLinresSection(&body, sec.linresParams);
      if (render_linres_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_pimdParams: {
      struct CPMDPimdSection body;
      read_CPMDPimdSection(&body, sec.pimdParams);
      if (render_pimd_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_pathParams: {
      struct CPMDPathSection body;
      read_CPMDPathSection(&body, sec.pathParams);
      if (render_path_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_tddftParams: {
      struct CPMDTddftSection body;
      read_CPMDTddftSection(&body, sec.tddftParams);
      if (render_tddft_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_respParams: {
      struct CPMDRespSection body;
      read_CPMDRespSection(&body, sec.respParams);
      if (render_resp_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_exteParams: {
      struct CPMDExteSection body;
      read_CPMDExteSection(&body, sec.exteParams);
      if (render_exte_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_vectorsParams: {
      struct CPMDVectorsSection body;
      read_CPMDVectorsSection(&body, sec.vectorsParams);
      if (render_vectors_section(dst, dst_size, &used, &body, &sets) != 0)
        return -1;
      break;
    }
    case CPMDInputSection_set: {
      break;
    }
    case CPMDInputSection_raw:
      note_capn_sections(sec.raw, &has_system, &has_cpmd, &has_dft, &has_atoms);
      if (append_capn_text(dst, dst_size, &used, sec.raw) != 0)
        return -1;
      if (append_text(dst, dst_size, &used, "\n\n") != 0)
        return -1;
      break;
    case CPMDInputSection_atom:
    case CPMDInputSection_basis:
    case CPMDInputSection_clas:
    case CPMDInputSection_eam:
    case CPMDInputSection_exte:
    case CPMDInputSection_hardness:
    case CPMDInputSection_info:
    case CPMDInputSection_linres:
    case CPMDInputSection_molstates:
    case CPMDInputSection_mts:
    case CPMDInputSection_nlcc:
    case CPMDInputSection_path:
    case CPMDInputSection_pimd:
    case CPMDInputSection_potential:
    case CPMDInputSection_prop:
    case CPMDInputSection_ptddft:
    case CPMDInputSection_resp:
    case CPMDInputSection_tddft:
    case CPMDInputSection_vdw:
    case CPMDInputSection_vectors:
    case CPMDInputSection_wavefunction:
      if (render_typed_directive_section(dst, dst_size, &used, &sec, &sets) != 0)
        return -1;
      break;
    default:
      return -1;
    }
  }

  if (!has_cpmd) {
    struct CPMDCpmdSection def;
    memset(&def, 0, sizeof(def));
    def.optimizeWavefunction = 1;
    def.convergenceOrbitals = 1.0e-6;
    if (overrides && overrides->free_energy) {
      def.freeEnergy = 1;
      if (overrides->temperature_electron > 0.0)
        def.temperatureElectron = overrides->temperature_electron;
      arm_default_free_energy_lanczos(&def);
    }
    if (render_cpmd_section(dst, dst_size, &used, &def, task, file_path,
                            spin_polarized, want_vdw_correction, &sets) != 0)
      return -1;
  }
  if (!has_system) {
    struct CPMDSystemSection def;
    const double *box = has_cell ? cell_ang : NULL;
    int nbox = has_cell ? 9 : 0;
    int sym = periodic_symmetry_from_cell(box, nbox);
    int emit_symmetry = 1;
    int force_vectors = 0;
    if (sym == -3)
      return -1;
    if (caller_asked_isolated(&sets) || !has_cell || sym == 0) {
      sym = 0;
    } else if (sym < 0) {
      emit_symmetry = 0;
      force_vectors = 1;
      sym = 0;
    }
    memset(&def, 0, sizeof(def));
    def.symmetry = sym;
    def.angstrom = 1;
    def.cutOffRy = cutoff;
    def.charge = charge;
    def.multiplicity = mult_line;
    if (render_system_section_with_cell(dst, dst_size, &used, &def, cutoff,
                                        charge, box, nbox, cluster_hfx, &sets, emit_symmetry,
                                        force_vectors, &cc) != 0)
      return -1;
  }
  if (!has_dft) {
    struct CPMDDftSection def;
    memset(&def, 0, sizeof(def));
    if (render_dft_section(dst, dst_size, &used, &def, functional, &sets) != 0)
      return -1;
  }
  if (!has_atoms) {
    if (render_atoms_with_geometry(dst, dst_size, &used, &atoms_body, n_atoms,
                                   positions_ang, atomic_numbers, &sets) != 0)
      return -1;
  }
  if (render_remaining_set_sections(dst, dst_size, &used, &sets) != 0)
    return -1;
  if (constant_cutoff_unplaced(&cc))
    return -1;
  return 0;
}

static int force_input_length_factor(capn_text unit, double *factor) {
  if (!factor)
    return -1;
  if (!unit.str || unit.len <= 0 || text_eq_ci(unit, "angstrom") ||
      text_eq_ci(unit, "angstroms") || text_eq_ci(unit, "a") ||
      text_eq_ci(unit, "aa")) {
    *factor = 1.0;
    return 0;
  }
  if (text_eq_ci(unit, "bohr") || text_eq_ci(unit, "au") ||
      text_eq_ci(unit, "a.u.") || text_eq_ci(unit, "atomic")) {
    *factor = CPMDC_BOHR_TO_ANGSTROM;
    return 0;
  }
  if (text_eq_ci(unit, "nm") || text_eq_ci(unit, "nanometer")) {
    *factor = 10.0;
    return 0;
  }
  return -1;
}

static int force_input_energy_factor(capn_text unit, double *factor) {
  if (!factor)
    return -1;
  if (!unit.str || unit.len <= 0 || text_eq_ci(unit, "hartree") ||
      text_eq_ci(unit, "ha") || text_eq_ci(unit, "au") ||
      text_eq_ci(unit, "a.u.")) {
    *factor = 1.0;
    return 0;
  }
  if (text_eq_ci(unit, "ev") || text_eq_ci(unit, "electronvolt")) {
    *factor = 27.211386245988;
    return 0;
  }
  if (text_eq_ci(unit, "ry") || text_eq_ci(unit, "rydberg")) {
    *factor = 2.0;
    return 0;
  }
  if (text_eq_ci(unit, "kj/mol") || text_eq_ci(unit, "kjmol")) {
    *factor = 2625.499639479;
    return 0;
  }
  if (text_eq_ci(unit, "kcal/mol") || text_eq_ci(unit, "kcalmol")) {
    *factor = 627.5094740631;
    return 0;
  }
  return -1;
}

int cpmdc_force_input_root(const void *force_input_capnp,
                           size_t force_input_capnp_size_bytes,
                           struct capn *arena, ForceInput_ptr *force_input) {
  if (!force_input_capnp || force_input_capnp_size_bytes == 0 || !arena ||
      !force_input)
    return -1;
  memset(arena, 0, sizeof(*arena));
  memset(force_input, 0, sizeof(*force_input));
  if (capn_init_mem(arena, (const uint8_t *)force_input_capnp,
                    force_input_capnp_size_bytes, 0) != 0)
    return -1;
  force_input->p = capn_getp(capn_root(arena), 0, 1);
  if (force_input->p.type != CAPN_STRUCT) {
    cpmdc_params_release(arena);
    memset(force_input, 0, sizeof(*force_input));
    return -1;
  }
  return 0;
}

int cpmdc_force_input_atom_count(ForceInput_ptr force_input, size_t *n_atoms,
                                 int *has_cell) {
  if (force_input.p.type == CAPN_NULL || !n_atoms || !has_cell)
    return -1;
  struct ForceInput view;
  read_ForceInput(&view, force_input);
  int n_pos = list64_len(&view.pos);
  int n_z = list32_len(&view.atmnrs);
  int n_box = list64_len(&view.box);
  if (n_pos < 0 || n_z <= 0 || n_box < 0)
    return -1;
  if (n_z > INT_MAX / 3)
    return -1;
  if (n_pos != n_z * 3)
    return -1;
  if (n_box != 0 && n_box != 9)
    return -1;
  *n_atoms = (size_t)n_z;
  *has_cell = n_box == 9 ? 1 : 0;
  return 0;
}

int cpmdc_force_input_copy_geometry(ForceInput_ptr force_input,
                                    double *positions_ang, int *atomic_numbers,
                                    size_t atom_capacity, double *cell_ang,
                                    int *has_cell) {
  if (force_input.p.type == CAPN_NULL || !positions_ang || !atomic_numbers ||
      !cell_ang || !has_cell)
    return -1;
  struct ForceInput view;
  read_ForceInput(&view, force_input);
  size_t n_atoms = 0;
  int local_has_cell = 0;
  if (cpmdc_force_input_atom_count(force_input, &n_atoms, &local_has_cell) != 0)
    return -1;
  if (atom_capacity < n_atoms)
    return -1;
  double length_factor = 1.0;
  if (force_input_length_factor(view.lengthUnit, &length_factor) != 0)
    return -1;
  capn_resolve(&view.pos.p);
  capn_resolve(&view.atmnrs.p);
  capn_resolve(&view.box.p);
  for (size_t i = 0; i < n_atoms; ++i)
    atomic_numbers[i] = (int)(int32_t)capn_get32(view.atmnrs, (int)i);
  if (n_atoms > (size_t)(INT_MAX / 3))
    return -1;
  for (size_t i = 0; i < n_atoms * 3u; ++i)
    positions_ang[i] =
        capn_to_f64(capn_get64(view.pos, (int)i)) * length_factor;
  for (size_t i = 0; i < 9; ++i)
    cell_ang[i] = local_has_cell
                      ? capn_to_f64(capn_get64(view.box, (int)i)) * length_factor
                      : 0.0;
  *has_cell = local_has_cell;
  return 0;
}

int cpmdc_force_input_result_factors(ForceInput_ptr force_input,
                                     double *energy_factor,
                                     double *force_factor) {
  if (force_input.p.type == CAPN_NULL || !energy_factor || !force_factor)
    return -1;
  struct ForceInput view;
  read_ForceInput(&view, force_input);
  double length_factor = 1.0;
  double energy = 1.0;
  if (force_input_length_factor(view.lengthUnit, &length_factor) != 0 ||
      force_input_energy_factor(view.energyUnit, &energy) != 0)
    return -1;
  *energy_factor = energy;
  *force_factor = energy * length_factor / CPMDC_BOHR_TO_ANGSTROM;
  return 0;
}

int cpmdc_force_input_stress_result_factors(ForceInput_ptr force_input,
                                            double *energy_factor,
                                            double *stress_factor) {
  if (force_input.p.type == CAPN_NULL || !energy_factor || !stress_factor)
    return -1;
  struct ForceInput view;
  read_ForceInput(&view, force_input);
  double length_factor = 1.0;
  double energy = 1.0;
  if (force_input_length_factor(view.lengthUnit, &length_factor) != 0 ||
      force_input_energy_factor(view.energyUnit, &energy) != 0)
    return -1;
  /* Ha/Bohr^3 → energyUnit/lengthUnit^3; length_factor maps host length to
   * Angstrom, so Bohr→host scale is length_factor / BOHR_TO_ANG. */
  double length_scale = length_factor / CPMDC_BOHR_TO_ANGSTROM;
  *energy_factor = energy;
  *stress_factor = energy * length_scale * length_scale * length_scale;
  return 0;
}

size_t cpmdc_potential_result_flat_size(size_t force_count) {
  /* The writer emits two natoms*3 Float64 lists (forces, gradient) plus the
   * fixed-size component/charge/multistate/MD/dipole/polarizability/stress
   * lists; the constant budget covers those fixed lists and capnp framing. */
  const size_t overhead = 2048u;
  if (force_count > (SIZE_MAX - overhead) / 16u)
    return 0;
  return overhead + force_count * 16u;
}

/* A Cap'n Proto list pointer has 29 bits for its element count. */
#define CPMDC_CAPN_LIST_MAX ((1u << 29) - 1u)

size_t cpmdc_hessian_result_flat_size(size_t force_count) {
  size_t plain = cpmdc_potential_result_flat_size(force_count);
  if (plain == 0 ||
      (force_count > 0 && force_count > CPMDC_CAPN_LIST_MAX / force_count) ||
      force_count * force_count > (SIZE_MAX - plain) / 8u)
    return 0;
  return plain + force_count * force_count * 8u;
}

static int snapshot_count(size_t n, size_t cap) {
  if (n > cap)
    n = cap;
  return (int)n;
}

int cpmdc_potential_result_write(double energy, const double *forces,
                                 size_t force_count, double stress_factor,
                                 const struct CPMDCEmbedImage *image,
                                 void *potential_result_capnp,
                                 size_t potential_result_capacity_bytes,
                                 size_t *potential_result_size_bytes) {
  return cpmdc_hessian_result_write(
      energy, forces, force_count, stress_factor, NULL, 1.0, image,
      potential_result_capnp, potential_result_capacity_bytes,
      potential_result_size_bytes);
}

int cpmdc_hessian_result_write(double energy, const double *forces,
                               size_t force_count, double stress_factor,
                               const double *hessian, double hessian_factor,
                               const struct CPMDCEmbedImage *image,
                               void *potential_result_capnp,
                               size_t potential_result_capacity_bytes,
                               size_t *potential_result_size_bytes) {
  if (!forces || !potential_result_capnp || !potential_result_size_bytes ||
      force_count > (size_t)INT_MAX)
    return -1;
  size_t required = hessian ? cpmdc_hessian_result_flat_size(force_count)
                            : cpmdc_potential_result_flat_size(force_count);
  *potential_result_size_bytes = required;
  if (required == 0 || potential_result_capacity_bytes < required)
    return -1;

  struct capn arena;
  capn_init_malloc(&arena);
  capn_ptr root = capn_root(&arena);
  if (root.type == CAPN_NULL) {
    capn_free(&arena);
    return -1;
  }
  PotentialResult_ptr result = new_PotentialResult(root.seg);
  capn_list64 force_list = capn_new_list64(root.seg, (int)force_count);
  if (result.p.type == CAPN_NULL ||
      (force_count > 0 && force_list.p.type == CAPN_NULL)) {
    capn_free(&arena);
    return -1;
  }
  for (size_t i = 0; i < force_count; ++i)
    capn_set64(force_list, (int)i, capn_from_f64(forces[i]));
  capn_list64 hessian_list = {CAPN_NULL};
  if (hessian) {
    size_t n = force_count * force_count;
    hessian_list = capn_new_list64(root.seg, (int)n);
    if (hessian_list.p.type == CAPN_NULL) {
      capn_free(&arena);
      return -1;
    }
    for (size_t i = 0; i < n; ++i)
      capn_set64(hessian_list, (int)i,
                 capn_from_f64(hessian[i] * hessian_factor));
  }

  int cvalid = 0;
  double comps[24];
  memset(comps, 0, sizeof(comps));
  int ch_valid = 0;
  double ch[4] = {0, 0, 0, 0};
  if (image && image->energy.valid) {
    cvalid = 1;
    memcpy(comps, &image->energy.etot, sizeof(comps));
  }
  if (image && image->charge.valid) {
    ch_valid = 1;
    memcpy(ch, &image->charge.csumg, sizeof(ch));
  }
  /* Successful eval always exposes charge surface (zeros if unset). */
  if (cvalid && !ch_valid) {
    ch_valid = 1;
    memset(ch, 0, sizeof(ch));
  }

  int ms_valid = 0, ms_count = 0;
  double ms_vals[64];
  memset(ms_vals, 0, sizeof(ms_vals));
  if (image && image->multi.valid) {
    ms_valid = 1;
    ms_count = snapshot_count(image->multi.count, 64);
    if (ms_count > 0)
      memcpy(ms_vals, image->multi.values, (size_t)ms_count * sizeof(double));
  }
  if (cvalid && !ms_valid) {
    ms_valid = 1;
    ms_count = 6;
    ms_vals[0] = comps[0];
  }

  int md_valid = 0, md_count = 0;
  double md_vals[32];
  memset(md_vals, 0, sizeof(md_vals));
  if (image && image->md.valid) {
    md_valid = 1;
    md_count = snapshot_count(image->md.count, 32);
    if (md_count > 0)
      memcpy(md_vals, image->md.values, (size_t)md_count * sizeof(double));
  }
  if (cvalid && !md_valid) {
    md_valid = 1;
    md_count = 12;
    md_vals[0] = comps[0];
    md_vals[1] = comps[1];
    md_vals[2] = comps[2];
    md_vals[3] = comps[3];
    md_vals[4] = comps[4];
    md_vals[5] = comps[8];
    md_vals[11] = 0.0;
  }

  int prop_valid = 0, dip_count = 0, pol_count = 0;
  double dip[3] = {0, 0, 0};
  double pol[9];
  memset(pol, 0, sizeof(pol));
  if (image && image->prop.valid) {
    prop_valid = 1;
    dip_count = snapshot_count(image->prop.dipole_count, 3);
    pol_count = snapshot_count(image->prop.polarizability_count, 9);
    if (dip_count > 0)
      memcpy(dip, image->prop.dipole, (size_t)dip_count * sizeof(double));
    if (pol_count > 0)
      memcpy(pol, image->prop.polarizability, (size_t)pol_count * sizeof(double));
  }

  capn_list64 comp_list = {CAPN_NULL};
  if (cvalid) {
    comp_list = capn_new_list64(root.seg, 24);
    if (comp_list.p.type != CAPN_NULL)
      for (int i = 0; i < 24; ++i)
        capn_set64(comp_list, i, capn_from_f64(comps[i]));
    else
      cvalid = 0;
  }
  capn_list64 ch_list = {CAPN_NULL};
  if (ch_valid) {
    ch_list = capn_new_list64(root.seg, 4);
    if (ch_list.p.type != CAPN_NULL)
      for (int i = 0; i < 4; ++i)
        capn_set64(ch_list, i, capn_from_f64(ch[i]));
    else
      ch_valid = 0;
  }
  capn_list64 ms_list = {CAPN_NULL};
  if (ms_valid && ms_count > 0) {
    ms_list = capn_new_list64(root.seg, ms_count);
    if (ms_list.p.type != CAPN_NULL)
      for (int i = 0; i < ms_count; ++i)
        capn_set64(ms_list, i, capn_from_f64(ms_vals[i]));
    else
      ms_valid = 0;
  }
  capn_list64 md_list = {CAPN_NULL};
  if (md_valid && md_count > 0) {
    md_list = capn_new_list64(root.seg, md_count);
    if (md_list.p.type != CAPN_NULL)
      for (int i = 0; i < md_count; ++i)
        capn_set64(md_list, i, capn_from_f64(md_vals[i]));
    else
      md_valid = 0;
  }
  capn_list64 dip_list = {CAPN_NULL};
  if (prop_valid && dip_count > 0) {
    dip_list = capn_new_list64(root.seg, dip_count);
    if (dip_list.p.type != CAPN_NULL)
      for (int i = 0; i < dip_count; ++i)
        capn_set64(dip_list, i, capn_from_f64(dip[i]));
  }
  capn_list64 pol_list = {CAPN_NULL};
  if (prop_valid && pol_count > 0) {
    pol_list = capn_new_list64(root.seg, pol_count);
    if (pol_list.p.type != CAPN_NULL)
      for (int i = 0; i < pol_count; ++i)
        capn_set64(pol_list, i, capn_from_f64(pol[i]));
  }
  /* The negated forces, so both lists have the units of the ForceInput. The
   * snapshot holds the same gradient in Hartree/Bohr. */
  capn_list64 grad_list = {CAPN_NULL};
  if ((cvalid || prop_valid) && force_count > 0) {
    grad_list = capn_new_list64(root.seg, (int)force_count);
    if (grad_list.p.type != CAPN_NULL)
      for (size_t i = 0; i < force_count; ++i)
        capn_set64(grad_list, (int)i, capn_from_f64(-forces[i]));
  }

  int stress_valid = 0;
  double stress_native[9];
  memset(stress_native, 0, sizeof(stress_native));
  if (image && image->stress.valid) {
    stress_valid = 1;
    memcpy(stress_native, image->stress.values, sizeof(stress_native));
  }
  capn_list64 stress_list = {CAPN_NULL};
  if (stress_valid) {
    stress_list = capn_new_list64(root.seg, 9);
    if (stress_list.p.type != CAPN_NULL) {
      double sf = stress_factor;
      if (sf == 0.0)
        sf = 1.0;
      for (int i = 0; i < 9; ++i)
        capn_set64(stress_list, i, capn_from_f64(stress_native[i] * sf));
    } else {
      stress_valid = 0;
    }
  }

  /* The new struct reads as the schema's defaults, which are not all zero. */
  struct PotentialResult view;
  read_PotentialResult(&view, result);
  view.forcesValid = force_count > 0;
  view.energy = energy;
  view.forces = force_list;
  view.energyComponents = comp_list;
  view.componentsValid = cvalid ? 1 : 0;
  view.chargeIntegrals = ch_list;
  view.chargeValid = ch_valid ? 1 : 0;
  view.multiStateEnergies = ms_list;
  view.multiStateValid = ms_valid ? 1 : 0;
  view.mdTrajectoryRow = md_list;
  view.mdTrajectoryValid = md_valid ? 1 : 0;
  view.dipole = dip_list;
  view.hessian = hessian_list;
  view.polarizability = pol_list;
  view.gradient = grad_list;
  if (stress_valid)
    view.stress = stress_list;
  view.embedMdPropsSkipped = 0;
  write_PotentialResult(&view, result);
  if (capn_setp(capn_root(&arena), 0, result.p) != 0) {
    capn_free(&arena);
    return -1;
  }
  int wrote = capn_write_mem(&arena, (uint8_t *)potential_result_capnp,
                             potential_result_capacity_bytes, 0);
  capn_free(&arena);
  if (wrote < 0 || (size_t)wrote > potential_result_capacity_bytes)
    return -1;
  *potential_result_size_bytes = (size_t)wrote;
  return 0;
}

int cpmdc_params_xlbomd_order(CPMDParams_ptr params, int *order) {
  struct CPMDParams view;
  int nsec;
  int i;
  int found = 0;
  int chosen = -1;
  if (order)
    *order = -1;
  read_CPMDParams(&view, params);
  nsec = struct_list_len(&view.inputSections.p);
  if (nsec < 0)
    return -1;
  for (i = 0; i < nsec; ++i) {
    struct CPMDInputSection sec;
    struct CPMDCpmdSection body;
    int got = -1;
    int kind;
    get_CPMDInputSection(&sec, view.inputSections, i);
    if (sec.which != CPMDInputSection_cpmd)
      continue;
    read_CPMDCpmdSection(&body, sec.cpmd);
    kind = xlbomd_classify(body.extrapolateWfnOptions.str,
                           body.extrapolateWfnOptions.len,
                           body.extrapolateWfnOrder, &got);
    if (kind < 0)
      return -1;
    if (kind == CPMDC_WFN_EXTRAP_XLBOMD) {
      found = 1;
      chosen = got;
    } else {
      found = 0;
      chosen = -1;
    }
  }
  if (order)
    *order = chosen;
  return found ? 1 : 0;
}
