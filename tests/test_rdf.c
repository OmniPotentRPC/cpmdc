#include "cpmdc_rdf.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_failed = 0;

static void fail(const char *message) {
    fprintf(stderr, "rdf: %s\n", message);
    g_failed = 1;
}

static int same(double got, double expect) {
    if (got == expect) {
        return 1;
    }
    fprintf(stderr, "rdf: got %a expect %a\n", got, expect);
    return 0;
}

static int pair_open(void) {
    const double positions[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    const int center[2] = {0, 1};
    double radius[4];
    double gr[4];
    double coordination[4];
    double counts[4];
    if (cpmdc_rdf(2, positions, 2, center, 0, NULL, NULL, 10.0, 2.0, 4, radius, gr,
                  coordination, counts) != 0) {
        fail("open pair");
        return -1;
    }
    if (!same(radius[2], 0x1.4000000000000p+0) || !same(gr[2], 0x1.015412e40fc9dp+0) ||
        !same(coordination[2], 1.0) || !same(counts[2], 2.0) || counts[0] != 0.0 ||
        counts[1] != 0.0 || counts[3] != 0.0 || coordination[1] != 0.0 ||
        coordination[3] != 1.0) {
        fail("open pair values");
    }
    const int one[1] = {0};
    const int other[1] = {1};
    if (cpmdc_rdf(2, positions, 1, one, 1, other, NULL, 10.0, 2.0, 4, radius, gr,
                  coordination, counts) != 0 ||
        !same(gr[2], 0x1.015412e40fc9dp+0) || counts[2] != 1.0 || coordination[2] != 1.0) {
        fail("disjoint pair");
    }
    return g_failed ? -1 : 0;
}

static int edge_and_periodic(void) {
    const double positions[6] = {0.0, 0.0, 0.0, 0.5, 0.0, 0.0};
    const int center[2] = {0, 1};
    double radius[4] = {7.0, 7.0, 7.0, 7.0};
    double gr[4] = {7.0, 7.0, 7.0, 7.0};
    double coordination[4] = {7.0, 7.0, 7.0, 7.0};
    double counts[4] = {7.0, 7.0, 7.0, 7.0};
    if (cpmdc_rdf(2, positions, 2, center, -1, NULL, NULL, 10.0, 2.0, 4, radius, gr,
                  coordination, counts) != 0 ||
        counts[0] != 0.0 || counts[1] != 2.0 || radius[1] != 0x1.8000000000000p-1) {
        fail("bin edge");
    }
    const double far[6] = {0.0, 0.0, 0.0, 2.0, 0.0, 0.0};
    if (cpmdc_rdf(2, far, 2, center, 0, NULL, NULL, 10.0, 2.0, 4, radius, gr, coordination,
                  counts) != 0 ||
        counts[0] != 0.0 || counts[1] != 0.0 || counts[2] != 0.0 || counts[3] != 0.0) {
        fail("cutoff excludes the equal distance");
    }
    const double cell[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
    const double wrapped[6] = {0.0, 0.0, 0.0, 9.5, 0.0, 0.0};
    if (cpmdc_rdf(2, wrapped, 2, center, 0, NULL, cell, NAN, 2.0, 4, radius, gr, coordination,
                  counts) != 0 ||
        !same(gr[1], 0x1.10d64899ce745p+8) || counts[1] != 2.0 || coordination[1] != 1.0) {
        fail("periodic image");
    }
    const double skew[9] = {6.0, 0.0, 0.0, 1.0, 5.0, 0.0, 0.5, 0.25, 4.0};
    const double skewed[6] = {0.0, 0.0, 0.0, 5.5, 0.2, 0.1};
    if (cpmdc_rdf(2, skewed, 2, center, 0, NULL, skew, -1.0, 2.0, 4, radius, gr, coordination,
                  counts) != 0 ||
        !same(gr[1], 0x1.05ec6ea8225b3p+5) || counts[1] != 2.0) {
        fail("triclinic image");
    }
    radius[0] = 7.0;
    if (cpmdc_rdf(2, wrapped, 2, center, 0, NULL, cell, 0.0, 6.0, 4, radius, gr, coordination,
                  counts) != -1 ||
        radius[0] != 7.0) {
        fail("cell too small wrote");
    }
    const double near[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    if (cpmdc_rdf(2, near, 2, center, 0, NULL, cell, NAN, 5.0, 2, radius, gr, coordination,
                  counts) != 0 ||
        radius[0] != 1.25) {
        fail("cutoff equal to half the height");
    }
    return g_failed ? -1 : 0;
}

static int partial_and_hydrogen(void) {
    const double positions[9] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.5, 0.0, 0.0};
    const int center[2] = {0, 1};
    const int other[2] = {1, 2};
    double radius[4];
    double gr[4];
    double coordination[4];
    double counts[4];
    if (cpmdc_rdf(3, positions, 2, center, 2, other, NULL, 8.0, 2.0, 4, radius, gr,
                  coordination, counts) != 0 ||
        counts[2] != 1.0 || counts[3] != 1.0 || !same(gr[2], 0x1.127bcfe232f97p-2) ||
        !same(gr[3], 0x1.19e6f12d8075cp-3) || coordination[2] != 0.5 ||
        coordination[3] != 1.0) {
        fail("partial overlap");
    }
    const double hydrogen[6] = {0.0, 0.0, 0x1.796dd26b723eep-2, 0.0, 0.0, -0x1.796dd26b723eep-2};
    const int both[2] = {0, 1};
    double h_radius[5];
    double h_gr[5];
    double h_coordination[5];
    double h_counts[5];
    if (cpmdc_rdf(2, hydrogen, 2, both, 0, NULL, NULL, 0x1.5e5b749adc8fcp+3, 2.0, 5, h_radius,
                  h_gr, h_coordination, h_counts) != 0 ||
        !same(h_gr[1], 0x1.75666fb43bce1p+2) || !same(h_radius[1], 0x1.3333333333334p-1) ||
        h_counts[1] != 2.0 || h_coordination[1] != 1.0) {
        fail("hydrogen pair");
    }
    return g_failed ? -1 : 0;
}

static int unused_and_null_counts(void) {
    const double positions[9] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, NAN, NAN, NAN};
    const int center[2] = {0, 1};
    double radius[4];
    double gr[4];
    double coordination[4];
    if (cpmdc_rdf(3, positions, 2, center, 0, NULL, NULL, 10.0, 2.0, 4, radius, gr,
                  coordination, NULL) != 0 ||
        !same(gr[2], 0x1.015412e40fc9dp+0) || coordination[2] != 1.0 || radius[2] != 1.25) {
        fail("unused nan or null counts");
    }
    return g_failed ? -1 : 0;
}

static int rejections_write_nothing(void) {
    const double positions[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    const int center[2] = {0, 1};
    double radius[4] = {3.0, 3.0, 3.0, 3.0};
    double gr[4] = {4.0, 4.0, 4.0, 4.0};
    double coordination[4] = {5.0, 5.0, 5.0, 5.0};
    double counts[4] = {6.0, 6.0, 6.0, 6.0};
    const int duplicate[2] = {0, 0};
    const double bad_positions[6] = {NAN, 0.0, 0.0, 1.0, 0.0, 0.0};
    const double saved_radius[4] = {3.0, 3.0, 3.0, 3.0};
    if (cpmdc_rdf(0, positions, 2, center, 0, NULL, NULL, 10.0, 2.0, 4, radius, gr,
                  coordination, counts) != -1) {
        fail("reject n_pos");
    }
    if (cpmdc_rdf(2, NULL, 2, center, 0, NULL, NULL, 10.0, 2.0, 4, radius, gr, coordination,
                  counts) != -1) {
        fail("reject null positions");
    }
    if (cpmdc_rdf(2, positions, 2, duplicate, 0, NULL, NULL, 10.0, 2.0, 4, radius, gr,
                  coordination, counts) != -1) {
        fail("reject duplicate center");
    }
    if (cpmdc_rdf(2, bad_positions, 2, center, 0, NULL, NULL, 10.0, 2.0, 4, radius, gr,
                  coordination, counts) != -1) {
        fail("reject nonfinite positions");
    }
    if (cpmdc_rdf(2, positions, 2, center, 0, NULL, NULL, NAN, 2.0, 4, radius, gr, coordination,
                  counts) != -1) {
        fail("reject nonfinite volume");
    }
    if (cpmdc_rdf(2, positions, 2, center, 0, NULL, NULL, 10.0, 0.0, 4, radius, gr, coordination,
                  counts) != -1) {
        fail("reject zero cutoff");
    }
    if (cpmdc_rdf(2, positions, 2, center, 0, NULL, NULL, 10.0, 2.0, 0, radius, gr, coordination,
                  counts) != -1) {
        fail("reject zero bins");
    }
    if (cpmdc_rdf(2, positions, 2, center, 0, NULL, NULL, 10.0, 2.0, 1048577, radius, gr,
                  coordination, counts) != -1) {
        fail("reject too many bins");
    }
    if (cpmdc_rdf(2, positions, 2, center, 0, NULL, NULL, 10.0, 2.0, 4, radius, radius,
                  coordination, counts) != -1) {
        fail("reject overlapping output");
    }
    if (memcmp(radius, saved_radius, sizeof radius) != 0 || gr[0] != 4.0 || coordination[0] != 5.0 ||
        counts[0] != 6.0) {
        fail("rejection wrote");
    }
    const int alone[1] = {0};
    if (cpmdc_rdf(1, positions, 1, alone, 0, NULL, NULL, 10.0, 2.0, 4, radius, gr, coordination,
                  counts) != 0 ||
        gr[0] != 0.0 || coordination[3] != 0.0 || counts[0] != 0.0) {
        fail("single atom");
    }
    return g_failed ? -1 : 0;
}

static int library_omits(const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) {
        fail("open library");
        return -1;
    }
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        fail("seek library");
        return -1;
    }
    long n = ftell(fp);
    if (n < 0) {
        fclose(fp);
        fail("size library");
        return -1;
    }
    rewind(fp);
    char *buf = malloc((size_t)n + 1u);
    if (!buf || fread(buf, 1, (size_t)n, fp) != (size_t)n) {
        free(buf);
        fclose(fp);
        fail("read library");
        return -1;
    }
    fclose(fp);
    buf[n] = '\0';
    const char *name = "cpmdc_rdf";
    const size_t name_n = strlen(name);
    int found = 0;
    for (long i = 0; i + (long)name_n <= n; ++i) {
        if (memcmp(buf + i, name, name_n) == 0) {
            found = 1;
            break;
        }
    }
    free(buf);
    if (found) {
        fail("libcpmdc exports the histogram");
        return -1;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fail("usage: test_rdf libcpmdc.so");
        return 1;
    }
    pair_open();
    edge_and_periodic();
    partial_and_hydrogen();
    unused_and_null_counts();
    rejections_write_nothing();
    library_omits(argv[1]);
    if (g_failed) {
        return 1;
    }
    printf("rdf ok\n");
    return 0;
}
