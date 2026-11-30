#include "cpmdc_d3.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_failed = 0;

static void fail(const char *message) {
    fprintf(stderr, "d3: %s\n", message);
    g_failed = 1;
}

static int near(double got, double expect) {
    return fabs(got - expect) <= 1e-9;
}

static void expect_span(const double *got, const double *expect, int n, const char *label) {
    for (int i = 0; i < n; ++i) {
        if (!near(got[i], expect[i])) {
            fprintf(stderr, "d3: %s[%d] got %.17g expect %.17g\n", label, i, got[i], expect[i]);
            g_failed = 1;
        }
    }
}

static void negate(double *out, const double *in, int n) {
    for (int i = 0; i < n; ++i) {
        out[i] = -in[i];
    }
}

static int eval_case(const char *label, int n, const double *xyz, const int *z, const double *cell,
                     double cutoff, double width, const cpmdc_d3_bj *damp, double energy,
                     const double *grad, const double *sigma) {
    double got_energy = 7.0;
    double *forces = malloc((size_t)n * 3u * sizeof(double));
    double virial[9];
    if (forces == NULL) {
        fail("alloc");
        return -1;
    }
    for (int i = 0; i < n * 3; ++i) {
        forces[i] = 7.0;
    }
    for (int i = 0; i < 9; ++i) {
        virial[i] = 7.0;
    }
    if (cpmdc_d3_evaluate(n, xyz, z, cell, cutoff, width, damp, &got_energy, forces, virial) != 0) {
        fprintf(stderr, "d3: %s evaluate failed\n", label);
        free(forces);
        g_failed = 1;
        return -1;
    }
    if (!near(got_energy, energy)) {
        fprintf(stderr, "d3: %s energy got %.17g expect %.17g\n", label, got_energy, energy);
        g_failed = 1;
    }
    double expect_force[32];
    double expect_virial[9];
    if (n * 3 > 32) {
        fail("span");
        free(forces);
        return -1;
    }
    negate(expect_force, grad, n * 3);
    negate(expect_virial, sigma, 9);
    expect_span(forces, expect_force, n * 3, label);
    expect_span(virial, expect_virial, 9, label);
    free(forces);
    return g_failed ? -1 : 0;
}

static void coefficients(void) {
    cpmdc_d3_bj pbe;
    cpmdc_d3_bj pbe0;
    memset(&pbe, 0, sizeof(pbe));
    memset(&pbe0, 0, sizeof(pbe0));
    if (cpmdc_d3_bj_pbe(NULL) != -1 || cpmdc_d3_bj_pbe0(NULL) != -1) {
        fail("null coefficient pointer");
    }
    if (cpmdc_d3_bj_pbe(&pbe) != 0 || pbe.s6 != 1.0 || pbe.s8 != 0.7875 || pbe.a1 != 0.4289 ||
        pbe.a2 != 4.4407) {
        fail("pbe coefficients");
    }
    if (cpmdc_d3_bj_pbe0(&pbe0) != 0 || pbe0.s6 != 1.0 || pbe0.s8 != 1.2177 || pbe0.a1 != 0.4145 ||
        pbe0.a2 != 4.8593) {
        fail("pbe0 coefficients");
    }
}

static void geometries(void) {
    cpmdc_d3_bj pbe;
    cpmdc_d3_bj pbe0;
    cpmdc_d3_bj_pbe(&pbe);
    cpmdc_d3_bj_pbe0(&pbe0);
    const double water[] = {
        0.0, 0.0, -0.73578586109551, 1.44183152868459, 0.0, 0.36789293054775, -1.44183152868459, 0.0,
        0.36789293054775,
    };
    const int water_z[] = {8, 1, 1};
    const double water_grad[] = {
        0.0,
        0.0,
        1.5346756160037004e-06,
        9.7492606329923807e-07,
        0.0,
        -7.6733780800185021e-07,
        -9.7492606329923807e-07,
        0.0,
        -7.6733780800185021e-07,
    };
    const double water_sigma[] = {2.8113582724023797e-06, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                   -1.6937889294353399e-06};
    eval_case("water", 3, water, water_z, NULL, 95.0, 0.0, &pbe, -3.5944053924458761e-04, water_grad,
              water_sigma);

    const double cell[] = {12.0, 0.4, 0.0, 0.2, 11.0, 0.3, 0.0, -0.5, 13.0};
    const double cell_xyz[] = {1.0, 2.0, 3.0, 3.2, 2.1, 3.4, 0.5, 4.0, 2.2};
    const double cell_grad[] = {
        2.1201932975597711e-04,  2.1329341600316167e-04,  -3.0908167465469493e-05,
        -2.5809161922297021e-04, -1.3488315087145735e-05, -4.4460647811274565e-05,
        4.6072289466993122e-05,  -1.9980510091601597e-04, 7.5368815276744051e-05,
    };
    const double cell_sigma[] = {
        -4.0157884315060281e-04, 8.0785702984106954e-05,  -1.4116423688674901e-04,
        8.0785702984106954e-05,  -1.4630147516761093e-04, 1.5949689864711621e-04,
        -1.4116423688674901e-04, 1.5949689864711621e-04,  1.9004434845650153e-05,
    };
    eval_case("cell", 3, cell_xyz, water_z, cell, 25.0, 0.0, &pbe, -4.7336105809628424e-04, cell_grad,
              cell_sigma);

    const double hh[] = {0.0, 0.0, 0.0, 7.0, 0.0, 0.0};
    const int hz[] = {1, 1};
    const double switch_grad[] = {-7.0745404217345157e-05, 0.0, 0.0, 7.0745404217345157e-05, 0.0, 0.0};
    const double switch_sigma[] = {4.9521782952141613e-04, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    eval_case("switch", 2, hh, hz, NULL, 8.0, 2.0, &pbe, -2.7757641639804719e-05, switch_grad,
              switch_sigma);

    const double pair[] = {0.0, 0.0, 0.0, 4.0, 0.0, 0.0};
    const double hh_grad[] = {-2.3604723929986723e-05, 0.0, 0.0, 2.3604723929986723e-05, 0.0, 0.0};
    const double hh_sigma[] = {9.4418895719946893e-05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    eval_case("hh", 2, pair, hz, NULL, 50.0, 0.0, &pbe, -1.9917983832575575e-04, hh_grad, hh_sigma);
    const double pbe0_grad[] = {-1.2422317330507615e-05, 0.0, 0.0, 1.2422317330507615e-05, 0.0, 0.0};
    const double pbe0_sigma[] = {4.9689269322030462e-05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    eval_case("pbe0", 2, pair, hz, NULL, 50.0, 0.0, &pbe0, -1.5366811384251181e-04, pbe0_grad,
              pbe0_sigma);

    const double chain[] = {0.0, 0.0, 0.0, 2.1, 0.2, 0.0, 4.3, -0.1, 0.3, 6.4, 0.2, -0.2, 8.0, 0.0, 0.4};
    const int chain_z[] = {1, 6, 7, 8, 1};
    const double chain_grad[] = {
        -5.6857422319660255e-05, 1.1615971014462199e-07,  -8.9956858089844836e-07,
        -8.4357373627594730e-05, 1.3988672097864136e-06,  -2.9480793250002207e-06,
        1.2836041041077692e-05,  -1.0660931730400293e-06, 1.6482833618168051e-06,
        5.6017587672210417e-05,  1.0709448853349527e-06,  -1.9376209034382913e-06,
        7.2361167233966889e-05,  -1.5198786322259590e-06, 4.1369854475201542e-06,
    };
    double chain_sigma[9];
    double chain_energy = 0.0;
    double chain_forces[15];
    if (cpmdc_d3_evaluate(5, chain, chain_z, NULL, 40.0, 0.0, &pbe, &chain_energy, chain_forces,
                          chain_sigma) != 0 ||
        !near(chain_energy, -1.8852623409311262e-03)) {
        fail("hcno energy");
    }
    double chain_expect[15];
    negate(chain_expect, chain_grad, 15);
    expect_span(chain_forces, chain_expect, 15, "hcno");

    const double one_xyz[] = {0.2, 0.3, 0.4};
    const int oxygen[] = {8};
    const double cube[] = {3.5, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 4.5};
    const double one_grad[] = {0.0, 0.0, 0.0};
    const double one_sigma[] = {-2.3822733587099999e-03, 0.0, 0.0, 0.0, 1.9381104552666599e-03, 0.0, 0.0,
                                 0.0, 2.9349316756061622e-03};
    eval_case("periodic-atom", 1, one_xyz, oxygen, cube, 12.0, 0.0, &pbe, -3.3740362696296705e-03,
              one_grad, one_sigma);
}

static void finite_difference(void) {
    cpmdc_d3_bj pbe;
    cpmdc_d3_bj_pbe(&pbe);
    double xyz[] = {0.0, 0.0, -0.73578586109551, 1.44183152868459, 0.0, 0.36789293054775,
                    -1.44183152868459, 0.0, 0.36789293054775};
    const int z[] = {8, 1, 1};
    double energy = 0.0;
    double forces[9];
    double plus = 0.0;
    double minus = 0.0;
    if (cpmdc_d3_evaluate(3, xyz, z, NULL, 95.0, 0.0, &pbe, &energy, forces, NULL) != 0) {
        fail("finite difference base");
        return;
    }
    xyz[2] += 1e-6;
    if (cpmdc_d3_evaluate(3, xyz, z, NULL, 95.0, 0.0, &pbe, &plus, NULL, NULL) != 0) {
        fail("finite difference plus");
        return;
    }
    xyz[2] -= 2e-6;
    if (cpmdc_d3_evaluate(3, xyz, z, NULL, 95.0, 0.0, &pbe, &minus, NULL, NULL) != 0) {
        fail("finite difference minus");
        return;
    }
    const double deriv = (plus - minus) / 2e-6;
    if (!near(forces[2], -deriv)) {
        fprintf(stderr, "d3: finite difference force %.17g deriv %.17g\n", forces[2], -deriv);
        g_failed = 1;
    }
}

static void unchanged(double *energy, double *forces, double *virial, double marker) {
    if (*energy != marker) {
        fail("energy was written");
    }
    for (int i = 0; i < 3; ++i) {
        if (forces[i] != marker || virial[i] != marker) {
            fail("output was written");
        }
    }
}

static void rejections(void) {
    cpmdc_d3_bj pbe;
    cpmdc_d3_bj_pbe(&pbe);
    double xyz[] = {0.0, 0.0, 0.0, 4.0, 0.0, 0.0};
    int z[] = {1, 1};
    double energy = 42.0;
    double forces[6];
    double virial[9];
    for (int i = 0; i < 6; ++i) {
        forces[i] = 42.0;
    }
    for (int i = 0; i < 9; ++i) {
        virial[i] = 42.0;
    }
    if (cpmdc_d3_evaluate(0, xyz, z, NULL, 10.0, 0.0, &pbe, &energy, forces, virial) != -1 ||
        cpmdc_d3_evaluate(2, NULL, z, NULL, 10.0, 0.0, &pbe, &energy, forces, virial) != -1 ||
        cpmdc_d3_evaluate(2, xyz, NULL, NULL, 10.0, 0.0, &pbe, &energy, forces, virial) != -1 ||
        cpmdc_d3_evaluate(2, xyz, z, NULL, 10.0, 0.0, NULL, &energy, forces, virial) != -1 ||
        cpmdc_d3_evaluate(2, xyz, z, NULL, 10.0, 0.0, &pbe, NULL, forces, virial) != -1 ||
        cpmdc_d3_evaluate(2, xyz, z, NULL, 0.0, 0.0, &pbe, &energy, forces, virial) != -1 ||
        cpmdc_d3_evaluate(2, xyz, z, NULL, -1.0, 0.0, &pbe, &energy, forces, virial) != -1 ||
        cpmdc_d3_evaluate(2, xyz, z, NULL, 10.0, -1.0, &pbe, &energy, forces, virial) != -1 ||
        cpmdc_d3_evaluate(2, xyz, z, NULL, NAN, 0.0, &pbe, &energy, forces, virial) != -1) {
        fail("argument rejection");
    }
    unchanged(&energy, forces, virial, 42.0);
    int helium[] = {2, 1};
    if (cpmdc_d3_evaluate(2, xyz, helium, NULL, 10.0, 0.0, &pbe, &energy, forces, virial) != -1) {
        fail("unsupported element");
    }
    unchanged(&energy, forces, virial, 42.0);
    double bad[] = {0.0, NAN, 0.0, 4.0, 0.0, 0.0};
    if (cpmdc_d3_evaluate(2, bad, z, NULL, 10.0, 0.0, &pbe, &energy, forces, virial) != -1) {
        fail("nonfinite position");
    }
    unchanged(&energy, forces, virial, 42.0);
    double flat[9] = {0.0};
    if (cpmdc_d3_evaluate(2, xyz, z, flat, 10.0, 0.0, &pbe, &energy, forces, virial) != -1) {
        fail("flat cell");
    }
    const double tiny[] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    if (cpmdc_d3_evaluate(2, xyz, z, tiny, 1000.0, 0.0, &pbe, &energy, forces, virial) != -1) {
        fail("image cap");
    }
    unchanged(&energy, forces, virial, 42.0);
    if (cpmdc_d3_evaluate(2, xyz, z, NULL, 10.0, 0.0, &pbe, &energy, &energy, virial) != -1) {
        fail("overlap");
    }
    unchanged(&energy, forces, virial, 42.0);
}

static void lone_atom(void) {
    cpmdc_d3_bj pbe;
    cpmdc_d3_bj_pbe(&pbe);
    const double xyz[] = {1.0, 2.0, 3.0};
    const int z[] = {6};
    double energy = 5.0;
    double forces[] = {5.0, 5.0, 5.0};
    double virial[] = {5, 5, 5, 5, 5, 5, 5, 5, 5};
    if (cpmdc_d3_evaluate(1, xyz, z, NULL, 20.0, 0.0, &pbe, &energy, forces, virial) != 0 ||
        energy != 0.0) {
        fail("lone atom energy");
    }
    for (int i = 0; i < 3; ++i) {
        if (forces[i] != 0.0) {
            fail("lone atom force");
        }
    }
    for (int i = 0; i < 9; ++i) {
        if (virial[i] != 0.0) {
            fail("lone atom virial");
        }
    }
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
    const char *name = "cpmdc_d3_evaluate";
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
        fail("libcpmdc exports the dispersion term");
        return -1;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fail("usage: test_d3 libcpmdc.so");
        return 1;
    }
    coefficients();
    geometries();
    finite_difference();
    rejections();
    lone_atom();
    library_omits(argv[1]);
    return g_failed ? 1 : 0;
}
